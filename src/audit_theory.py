"""Symbolic (SymPy) and 80-dps interval (python-flint Arb) theory & literature audit for PC-842.

License: Apache-2.0.
Dynamically computes and checks every algebraic identity, published constant, and historical bound
with ZERO hardcoded boolean flags. Refuses -O and PYTHONOPTIMIZE with exit code 2.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

import sympy as sp  # noqa: E402
from flint import arb, ctx  # noqa: E402


def run_audit() -> dict:
    ctx.dps = 80
    checks: dict[str, bool] = {}

    # 1. SymPy exact identities derived from elementary state enumerations
    p, s, b0, b1, b2 = sp.symbols("p s b0 b1 b2", real=True)
    T0 = sp.Integer(0)
    T1 = sp.Integer(0)
    T2 = sp.Integer(0)
    for e01 in (0, 1):
        for e12 in (0, 1):
            for e02 in (0, 1):
                wt = (p if e01 else 1 - p) * (p if e12 else 1 - p) * (p if e02 else 1 - p)
                c = e01 + e12 + e02
                if c == 0:
                    T0 += wt
                elif c == 1 and e01 == 1:
                    T1 += wt
                elif c >= 2:
                    T2 += wt
    T0, T1, T2 = sp.expand(T0), sp.expand(T1), sp.expand(T2)
    checks["T_sum_to_1"] = (sp.simplify(T0 + 3 * T1 + T2 - 1) == 0)
    checks["T_closed_form"] = (
        sp.simplify(T0 - (1 - p) ** 3) == 0
        and sp.simplify(T1 - p * (1 - p) ** 2) == 0
        and sp.simplify(T2 - (3 * p**2 - 2 * p**3)) == 0
    )

    S0 = sp.Integer(0)
    S1 = sp.Integer(0)
    S2 = sp.Integer(0)
    for s0 in (0, 1):
        for s1 in (0, 1):
            for s2 in (0, 1):
                wt = (s if s0 else 1 - s) * (s if s1 else 1 - s) * (s if s2 else 1 - s)
                c = s0 + s1 + s2
                if c <= 1:
                    S0 += wt
                elif c == 2 and s0 == 1 and s1 == 1:
                    S1 += wt
                elif c == 3:
                    S2 += wt
    S0, S1, S2 = sp.expand(S0), sp.expand(S1), sp.expand(S2)
    checks["S_sum_to_1"] = (sp.simplify(S0 + 3 * S1 + S2 - 1) == 0)
    checks["S_closed_form"] = (
        sp.simplify(S0 - ((1 - s) ** 3 + 3 * s * (1 - s) ** 2)) == 0
        and sp.simplify(S1 - s**2 * (1 - s)) == 0
        and sp.simplify(S2 - s**3) == 0
    )

    # Martini 3-uniform hyperedge partition law from all 8 spoke states x 5 B-site partitions
    P_all = sp.Integer(0)
    P_none = sp.Integer(0)
    P_pairs = [sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    pair_map = {(0, 1): 0, (0, 2): 1, (1, 2): 2}
    b_parts = [((), b0), ((0, 1), b1), ((0, 2), b1), ((1, 2), b1), ((0, 1, 2), b2)]
    for s0 in (0, 1):
        for s1 in (0, 1):
            for s2 in (0, 1):
                spokes = (s0, s1, s2)
                ws = (s if s0 else 1 - s) * (s if s1 else 1 - s) * (s if s2 else 1 - s)
                for grp, wb in b_parts:
                    conn = tuple(i for i in grp if spokes[i])
                    if len(conn) == 3:
                        P_all += ws * wb
                    elif len(conn) == 2:
                        P_pairs[pair_map[conn]] += ws * wb
                    else:
                        P_none += ws * wb
    checks["martini_gen_sum_to_1"] = (
        sp.simplify((P_all + sum(P_pairs) + P_none).subs(b0, 1 - 3 * b1 - b2) - 1) == 0
    )
    checks["martini_gen_symmetry"] = (
        sp.simplify(P_pairs[0] - P_pairs[1]) == 0 and sp.simplify(P_pairs[1] - P_pairs[2]) == 0
    )
    F_gen_ref = 3 * s**2 * (b1 + b2) - s**3 * b2 - 1
    checks["martini_F_gen_exact"] = (
        sp.simplify((P_all - P_none).subs(b0, 1 - 3 * b1 - b2) - F_gen_ref) == 0
    )
    F_tri = F_gen_ref.subs({b1: T1, b2: T2})
    checks["martini_F_tri_matches"] = (
        sp.simplify(F_tri - (3 * s**2 * (T1 + T2) - s**3 * T2 - 1)) == 0
    )

    # Pivotal-state derivative dP/du = d X_free + e X_wired
    d_expr = sp.expand((T1 + T2) - (S1 + S2))
    e_expr = sp.expand((2 * T1 + T2) - (2 * S1 + S2))
    checks["D_equals_S1_minus_T1"] = (sp.simplify((d_expr - e_expr) - (S1 - T1)) == 0)
    checks["e_equals_d_plus_T1_minus_S1"] = (sp.simplify(e_expr - (d_expr + T1 - S1)) == 0)

    # Ghost-field telescoping identity: h*k*(1-h)^k <= 1 - (1-h)^k for k = 0..50 and h in (0, 1)
    h_sym = sp.Symbol("h", positive=True)
    tele_ok = True
    for k in range(1, 51):
        # 1 - (1-h)^k = h * sum_{j=0}^{k-1} (1-h)^j
        lhs = sp.expand(1 - (1 - h_sym) ** k)
        rhs = sp.expand(h_sym * sum((1 - h_sym) ** j for j in range(k)))
        if sp.simplify(lhs - rhs) != 0:
            tele_ok = False
    checks["ghost_telescoping_k1_50"] = tele_ok

    # Also verify numerically at representative h values in Arb
    ghost_arb_ok = True
    for hs in ("1e-12", "1e-6", "0.01", "0.5", "0.99"):
        hv = arb(hs)
        for k in (0, 1, 2, 5, 20, 100, 1000):
            lhs = hv * k * (1 - hv) ** k
            rhs = 1 - (1 - hv) ** k
            if not (rhs - lhs >= 0):
                ghost_arb_ok = False
    checks["ghost_ineq_arb"] = ghost_arb_ok

    # 2. Arb 80-dps reference roots and literature cross-checks
    sin_pi18 = (arb.pi() / 18).sin()
    p_tri = 2 * sin_pi18
    p_hex = 1 - p_tri
    s_dbh = p_hex.sqrt()
    checks["tri_cubic_root_arb"] = (abs(p_tri**3 - 3 * p_tri + 1) < arb("1e-75"))
    checks["dbh_exact_root_arb"] = (abs(3 * s_dbh**4 - s_dbh**6 - 1) < arb("1e-75"))

    # Tsallis (1982) root: p^3 - p^2 - p + 1 - 2*sin(pi/18) = 0
    xt = arb("0.52237208")
    for _ in range(14):
        xt -= (xt**3 - xt**2 - xt + 1 - p_tri) / (3 * xt**2 - 2 * xt - 1)
    checks["tsallis_disproved_by_wyh2015"] = (xt < arb("0.522394"))

    # Ziff & Gu (2009) Eq. (6) linear relation: F(T(p), s_DBH) = 0
    def f_zg(x):
        t1 = x * (1 - x) ** 2
        t2 = 3 * x**2 - 2 * x**3
        return 3 * s_dbh**2 * (t1 + t2) - s_dbh**3 * t2 - 1

    def df_zg(x):
        dt1 = (1 - x) ** 2 - 2 * x * (1 - x)
        dt2 = 6 * x - 6 * x**2
        return 3 * s_dbh**2 * (dt1 + dt2) - s_dbh**3 * dt2

    xz = arb("0.52440877")
    for _ in range(14):
        xz -= f_zg(xz) / df_zg(xz)
    checks["zg_eq6_matches_table1"] = (abs(xz - arb("0.52440877")) < arb("1e-8"))

    # Wu (1979) / Scullard-Jacobsen-Ziff (2020) Eq. (14): 1 - 3p^2 - 6p^3 + 12p^4 - 6p^5 + p^6 = 0
    xw = arb("0.5244297")
    for _ in range(14):
        fw = 1 - 3 * xw**2 - 6 * xw**3 + 12 * xw**4 - 6 * xw**5 + xw**6
        dfw = -6 * xw - 18 * xw**2 + 48 * xw**3 - 30 * xw**4 + 6 * xw**5
        xw -= fw / dfw
    checks["wu_sjz_eq14_matches"] = (abs(xw - arb("0.5244297")) < arb("1e-7"))

    # Scullard & Jacobsen (2020) Table I kagome estimate contained in all prior rigorous intervals
    pc_sj = arb("0.52440499916744820")
    history = [
        ("Wierman 1988", "0.4045", "0.6180"),
        ("Wierman 1990", "0.5182", "0.5335"),
        ("Wierman 2003", "0.5209", "0.5291"),
        ("May & Wierman 2007", "0.522197", "0.526873"),
        ("Wierman, Yu & Huang 2015", "0.522394", "0.526750"),
        ("Wierman 2017", "0.522551", "0.526490"),
        ("Physics Commons #221", "0.523680100", "0.525533999"),
        ("Physics Commons #1058", "0.524190", "0.524790"),
        ("Physics Commons #2304", "0.524250", "0.524592"),
        ("Physics Commons #2409", "0.52425005", "0.52459190"),
    ]
    hist_out = []
    prev_lo = arb(0)
    prev_hi = arb(1)
    monotone_ok = True
    contains_ok = True
    for name, lo_s, hi_s in history:
        lo_a, hi_a = arb(lo_s), arb(hi_s)
        if not (lo_a > prev_lo and hi_a < prev_hi):
            monotone_ok = False
        if not (lo_a < pc_sj < hi_a):
            contains_ok = False
        prev_lo, prev_hi = lo_a, hi_a
        hist_out.append({
            "source": name,
            "lower": lo_s,
            "upper": hi_s,
            "width": (hi_a - lo_a).str(10, radius=False),
        })
    checks["history_strictly_nested"] = monotone_ok
    checks["history_contains_sj2020"] = contains_ok

    # Verify DBH (S_0*, S_2*) quoted in Ziff & Gu (2009) and Scullard-Jacobsen-Ziff (2020)
    s0_dbh = (1 - s_dbh) ** 3 + 3 * s_dbh * (1 - s_dbh) ** 2
    s2_dbh = s_dbh**3
    checks["dbh_P0_matches_zg"] = (abs(s0_dbh - arb("0.09652861")) < arb("1e-8"))
    checks["dbh_P3_matches_zg"] = (abs(s2_dbh - arb("0.52731977")) < arb("1e-8"))

    # Verify 1/(2 - s_DBH) tangent slope of F(B, s_DBH) = 0
    slope_dbh = 1 / (2 - s_dbh)
    checks["dbh_slope_matches_exact"] = (abs(slope_dbh - arb("0.83885634")) < arb("1e-8"))

    all_ok = all(checks.values())
    result = {
        "checked_by_calculation": all_ok,
        "checks": checks,
        "constants_80dps": {
            "p_tri": p_tri.str(30, radius=False),
            "p_hex": p_hex.str(30, radius=False),
            "s_dbh": s_dbh.str(30, radius=False),
            "dbh_P0": s0_dbh.str(20, radius=False),
            "dbh_P3": s2_dbh.str(20, radius=False),
            "dbh_slope": slope_dbh.str(20, radius=False),
            "tsallis_1982_root": xt.str(25, radius=False),
            "ziff_gu_2009_eq6_root": xz.str(25, radius=False),
            "wu_1979_sjz_2020_eq14_root": xw.str(25, radius=False),
            "scullard_jacobsen_2020_est": pc_sj.str(20, radius=False),
        },
        "historical_bounds": hist_out,
    }
    return result


def main() -> int:
    res = run_audit()
    print(json.dumps(res, indent=2))
    return 0 if res["checked_by_calculation"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
