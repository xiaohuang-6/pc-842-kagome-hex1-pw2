"""80-dps python-flint Arb interval verifier & exact endpoint squeezer for PC-842 certificates.

License: Apache-2.0.
Verifies a certificate in rigorous 80-decimal-digit ball arithmetic (python-flint Arb),
checking D > 0, strict sign of F(p, s), and strictly positive lower endpoints of every active
column slack at u = 0 and u = 1. Optionally performs exact Arb bisection on p (with fixed s, y)
to certify the tightest open-neighborhood endpoint guaranteed by the same multipliers.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

from flint import arb, ctx  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kagome_ops as ko  # noqa: E402
import verify_stdlib as vs  # noqa: E402


def verify_arb_exact(cert: dict, dps: int = 80, squeeze: bool = False) -> dict:
    """Exact 80-dps Arb verification using integer-coefficient decomposition of R(u)^T y."""
    ctx.dps = dps
    bound = cert["bound"]
    bsign = 1 if bound == "lower" else -1
    N = int(cert["N"])
    UNIT = int(cert["UNIT"])
    P_int = vs._parse_exact_scaled(str(cert["p"]), N, "p")
    S_int = vs._parse_exact_scaled(str(cert["s"]), N, "s")
    p_arb = arb(P_int) / arb(N)
    s_arb = arb(S_int) / arb(N)

    tpls = [tuple(sorted(tuple(int(c) for c in x) for x in t)) for t in cert["templates"]]
    a_single = ((0, 0, 0),)
    offsets = {}
    tpl_states = {}
    tot_cols = 0
    for t in tpls:
        sts, _ = ko.states_and_syms(t)
        offsets[t] = tot_cols
        tpl_states[t] = sts
        tot_cols += len(sts)
    free_col = offsets[a_single] + tpl_states[a_single].index((0, 1, 2))
    wired_col = offsets[a_single] + [i for i, st in enumerate(tpl_states[a_single]) if len(set(st)) == 2][0]

    # Collect exact integer coefficient vectors per column:
    # c_child[col], c_A0[col][tg], c_B0[col][tg], c_1[col][tg]
    c_child = [0] * tot_cols
    c_A0 = [[0, 0, 0] for _ in range(tot_cols)]
    c_B0 = [[0, 0, 0] for _ in range(tot_cols)]
    c_1 = [[0, 0, 0] for _ in range(tot_cols)]
    active = bytearray(tot_cols)
    active[free_col] = 1
    active[wired_col] = 1

    grouped: dict[tuple[tuple, tuple], list[tuple[tuple[int, ...], int]]] = {}
    for entry in cert["rows"]:
        p_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[0]))
        c_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[1]))
        z = tuple(int(c) for c in entry[2])
        Y = int(entry[3])
        grouped.setdefault((p_t, c_t), []).append((z, Y))

    for (p_t, c_t), zys in grouped.items():
        v_pick = None
        for v in p_t:
            rest = tuple(x for x in p_t if x != v)
            if ko.connected(rest) and ko.canon(rest) == c_t:
                v_pick = v
                break
        if v_pick is None:
            raise ValueError(f"no 1-site deletion {p_t} -> {c_t}")
        pst, psym = ko.states_and_syms(p_t)
        cst, csym = ko.states_and_syms(c_t)
        cidx = {z: i for i, z in enumerate(cst)}
        m = len(psym)
        legs, exits, _, _ = ko.single_deletion_meta(p_t, v_pick, c_t)
        yz = [0] * len(cst)
        coff = offsets[c_t]
        poff = offsets[p_t]
        for z, Y in zys:
            zi = cidx[z]
            yz[zi] = Y
            c_child[coff + zi] += m * Y
            active[coff + zi] = 1
        v_col = sum(v_pick)
        for wi, w in enumerate(pst):
            z_tag: dict[tuple[int, int], int] = {}
            for pm in psym:
                raw = tuple(w[i] for i in pm)
                for gi in range(5):
                    r_a = ko.transfer_one_label(raw, legs, exits, gi)
                    if r_a is not None:
                        z = min(ko.normalize(tuple(r_a[i] for i in q)) for q in csym)
                        zi = cidx[z]
                        tg = ko.TAGS[gi]
                        z_tag[(zi, tg)] = z_tag.get((zi, tg), 0) + 1
            if z_tag:
                active[poff + wi] = 1
                for (zi, tg), cnt in z_tag.items():
                    yv = yz[zi]
                    if yv:
                        cm = cnt * yv
                        if v_col == 0:
                            c_A0[poff + wi][tg] += cm
                        else:
                            c_B0[poff + wi][tg] += cm
                        c_1[poff + wi][tg] += cm

    active_cols = [i for i in range(tot_cols) if active[i]]
    unit_a = arb(UNIT)

    def eval_at(pv: arb, sv: arb) -> tuple[bool, arb, arb, arb, arb]:
        qp = arb(1) - pv
        rs = arb(1) - sv
        T = (qp**3, pv * qp**2, 3 * pv**2 - 2 * pv**3)
        S = (rs**2 * (arb(1) + 2 * sv), sv**2 * rs, sv**3)
        F = 3 * sv**2 * (T[1] + T[2]) - sv**3 * T[2] - arb(1)
        d = (T[1] + T[2]) - (S[1] + S[2])
        e = d + (T[1] - S[1])
        D = S[1] - T[1]
        if not (D > 0):
            return False, F, D, arb(-1), arb(-1)
        if bsign == 1 and not (F < 0):
            return False, F, D, arb(-1), arb(-1)
        if bsign == -1 and not (F > 0):
            return False, F, D, arb(-1), arb(-1)
        qf = -bsign * d / D
        qe = -bsign * e / D
        min0 = None
        min1 = None
        all_ok = True
        for col in active_cols:
            lhs = qf if col == free_col else (qe if col == wired_col else arb(0))
            cc = c_child[col]
            a0 = c_A0[col]
            b0 = c_B0[col]
            c1 = c_1[col]
            ry0 = (
                arb(cc)
                - arb(a0[0]) * S[0] - arb(a0[1]) * S[1] - arb(a0[2]) * S[2]
                - arb(b0[0]) * T[0] - arb(b0[1]) * T[1] - arb(b0[2]) * T[2]
            ) / unit_a
            ry1 = (
                arb(cc)
                - arb(c1[0]) * T[0] - arb(c1[1]) * T[1] - arb(c1[2]) * T[2]
            ) / unit_a
            s0 = lhs - ry0
            s1 = lhs - ry1
            if not (s0 > 0 and s1 > 0):
                all_ok = False
            if min0 is None or s0.lower() < min0.lower():
                min0 = s0
            if min1 is None or s1.lower() < min1.lower():
                min1 = s1
        return all_ok, F, D, min0, min1

    ok, F_a, D_a, m0, m1 = eval_at(p_arb, s_arb)
    out = {
        "ok": ok,
        "dps": dps,
        "bound": bound,
        "p": str(cert["p"]),
        "s": str(cert["s"]),
        "active_cols": len(active_cols),
        "F": F_a.str(20, radius=True),
        "D": D_a.str(20, radius=True),
        "min_slack_u0": m0.str(15, radius=True),
        "min_slack_u1": m1.str(15, radius=True),
        "min_slack_u0_lower": float(m0.lower()),
        "min_slack_u1_lower": float(m1.lower()),
    }
    if squeeze and ok:
        # Fast float64 probe to locate near-tightest p, then certify rigorously in full 80-dps Arb!
        # Step outward along 1e-8 grid up to 5e-6 using only columns with initial slack < 5e-4.
        # Finally verify the selected p_cand on ALL active columns in full 80-dps Arb!
        p_f = float(P_int) / float(N)
        s_f = float(S_int) / float(N)
        def _slack_f(pv: float, cols_sub: list[int]) -> float:
            qp_ = 1.0 - pv; rs_ = 1.0 - s_f
            Tf = (qp_**3, pv * qp_**2, 3*pv**2 - 2*pv**3)
            Sf = (rs_**2 * (1 + 2*s_f), s_f**2 * rs_, s_f**3)
            Ff = 3*s_f**2*(Tf[1]+Tf[2]) - s_f**3*Tf[2] - 1.0
            df_ = (Tf[1]+Tf[2]) - (Sf[1]+Sf[2]); ef_ = df_ + (Tf[1]-Sf[1]); Df = Sf[1]-Tf[1]
            if Df <= 0 or (bsign == 1 and Ff >= 0) or (bsign == -1 and Ff <= 0):
                return -1.0
            qff, qef = -bsign * df_ / Df, -bsign * ef_ / Df
            uf = float(UNIT); ms = 1e300
            for col in cols_sub:
                lhs = qff if col == free_col else (qef if col == wired_col else 0.0)
                cc = c_child[col]; a0 = c_A0[col]; b0 = c_B0[col]; c1 = c_1[col]
                r0 = (cc - a0[0]*Sf[0] - a0[1]*Sf[1] - a0[2]*Sf[2] - b0[0]*Tf[0] - b0[1]*Tf[1] - b0[2]*Tf[2]) / uf
                r1 = (cc - c1[0]*Tf[0] - c1[1]*Tf[1] - c1[2]*Tf[2]) / uf
                s0 = lhs - r0; s1 = lhs - r1
                if s0 < ms: ms = s0
                if s1 < ms: ms = s1
            return ms

        # Bisect using full float64 check (fast: ~0.1s per eval -> <1.5s total)
        lo = p_f if bsign == 1 else p_f - 2e-6
        hi = p_f + 2e-6 if bsign == 1 else p_f
        for _ in range(25):
            mid = 0.5 * (lo + hi)
            if _slack_f(mid, active_cols) > 1e-10:
                if bsign == 1: lo = mid
                else: hi = mid
            else:
                if bsign == 1: hi = mid
                else: lo = mid
        cand_f = lo if bsign == 1 else hi
        q_den = max(100000000, N * 10)
        q_mul = q_den // N
        cand_q = (math.floor(cand_f * q_den) if bsign == 1 else math.ceil(cand_f * q_den))
        for backoff in (0, 1, 2, 5, 10):
            cq = cand_q - backoff if bsign == 1 else cand_q + backoff
            if (bsign == 1 and cq < P_int * q_mul) or (bsign == -1 and cq > P_int * q_mul):
                cq = P_int * q_mul
            p_cand = arb(cq) / arb(q_den)
            ok_c, _, _, m0_c, m1_c = eval_at(p_cand, s_arb)
            if ok_c:
                out["squeezed_p"] = f"{cq / q_den:.8f}"
                out["squeezed_p_num"] = int(cq)
                out["squeezed_p_den"] = int(q_den)
                out["squeezed_min_slack_u0_lower"] = float(m0_c.lower())
                out["squeezed_min_slack_u1_lower"] = float(m1_c.lower())
                break
    return out


def verify_pw_arb(cert: dict, dps: int = 80, squeeze: bool = False) -> dict:
    """80-dps python-flint Arb verifier for piecewise-constant y(u) certificates."""
    ctx.dps = dps
    bound = cert["bound"]
    bsign = 1 if bound == "lower" else -1
    N = int(cert["N"])
    UNIT = int(cert["UNIT"])
    P_int = vs._parse_exact_scaled(str(cert["p"]), N, "p")
    S_int = vs._parse_exact_scaled(str(cert["s"]), N, "s")
    p_arb = arb(P_int) / arb(N)
    s_arb = arb(S_int) / arb(N)

    tpls = [tuple(sorted(tuple(int(c) for c in x) for x in t)) for t in cert["templates"]]
    a_single = ((0, 0, 0),)
    offsets = {}
    tpl_states = {}
    tot_cols = 0
    for t in tpls:
        sts, _ = ko.states_and_syms(t)
        offsets[t] = tot_cols
        tpl_states[t] = sts
        tot_cols += len(sts)
    free_col = offsets[a_single] + tpl_states[a_single].index((0, 1, 2))
    wired_col = offsets[a_single] + [i for i, st in enumerate(tpl_states[a_single]) if len(set(st)) == 2][0]

    segments = cert["segments"]
    M = int(segments[0]["u_den"])
    prev = 0
    for seg in segments:
        if int(seg["u_den"]) != M or int(seg["u0_num"]) != prev or int(seg["u0_num"]) >= int(seg["u1_num"]):
            raise ValueError("invalid segment partition")
        prev = int(seg["u1_num"])
    if prev != M:
        raise ValueError("segments do not reach 1")

    seg_data = []
    for seg in segments:
        c_child = [0] * tot_cols
        c_A = [[0, 0, 0] for _ in range(tot_cols)]
        c_B = [[0, 0, 0] for _ in range(tot_cols)]
        active = bytearray(tot_cols)
        active[free_col] = 1
        active[wired_col] = 1
        grouped: dict[tuple[tuple, tuple], list[tuple[tuple[int, ...], int]]] = {}
        for entry in seg["rows"]:
            p_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[0]))
            c_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[1]))
            grouped.setdefault((p_t, c_t), []).append((tuple(int(c) for c in entry[2]), int(entry[3])))
        for (p_t, c_t), zys in grouped.items():
            v_pick = None
            for v in p_t:
                rest = tuple(x for x in p_t if x != v)
                if ko.connected(rest) and ko.canon(rest) == c_t:
                    v_pick = v
                    break
            if v_pick is None:
                raise ValueError(f"no 1-site deletion {p_t} -> {c_t}")
            pst, psym = ko.states_and_syms(p_t)
            cst, csym = ko.states_and_syms(c_t)
            cidx = {z: i for i, z in enumerate(cst)}
            m = len(psym)
            legs, exits, _, _ = ko.single_deletion_meta(p_t, v_pick, c_t)
            yz = [0] * len(cst)
            coff, poff = offsets[c_t], offsets[p_t]
            for z, Y in zys:
                zi = cidx[z]
                yz[zi] = Y
                c_child[coff + zi] += m * Y
                active[coff + zi] = 1
            v_col = sum(v_pick)
            for wi, w in enumerate(pst):
                z_tag: dict[tuple[int, int], int] = {}
                for pm in psym:
                    raw = tuple(w[i] for i in pm)
                    for gi in range(5):
                        ra = ko.transfer_one_label(raw, legs, exits, gi)
                        if ra is not None:
                            z = min(ko.normalize(tuple(ra[i] for i in q)) for q in csym)
                            z_tag[(cidx[z], ko.TAGS[gi])] = z_tag.get((cidx[z], ko.TAGS[gi]), 0) + 1
                if z_tag:
                    active[poff + wi] = 1
                    for (zi, tg), cnt in z_tag.items():
                        yv = yz[zi]
                        if yv:
                            cm = cnt * yv
                            if v_col == 0:
                                c_A[poff + wi][tg] += cm
                            else:
                                c_B[poff + wi][tg] += cm
        u0 = arb(int(seg["u0_num"])) / arb(M)
        u1 = arb(int(seg["u1_num"])) / arb(M)
        seg_data.append((u0, u1, c_child, c_A, c_B, [i for i in range(tot_cols) if active[i]]))

    unit_a = arb(UNIT)

    def eval_at(pv: arb, sv: arb) -> tuple[bool, arb, arb, arb]:
        qp = arb(1) - pv
        rs = arb(1) - sv
        T = (qp**3, pv * qp**2, 3 * pv**2 - 2 * pv**3)
        S = (rs**2 * (arb(1) + 2 * sv), sv**2 * rs, sv**3)
        F = 3 * sv**2 * (T[1] + T[2]) - sv**3 * T[2] - arb(1)
        d = (T[1] + T[2]) - (S[1] + S[2])
        e = d + (T[1] - S[1])
        D = S[1] - T[1]
        if not (D > 0) or (bsign == 1 and not (F < 0)) or (bsign == -1 and not (F > 0)):
            return False, F, D, arb(-1)
        qf = -bsign * d / D
        qe = -bsign * e / D
        all_ok = True
        gmin = None
        for u0, u1, cc, cA, cB, acols in seg_data:
            LA0 = tuple((1 - u0) * S[g] + u0 * T[g] for g in range(3))
            LA1 = tuple((1 - u1) * S[g] + u1 * T[g] for g in range(3))
            for col in acols:
                lhs = qf if col == free_col else (qe if col == wired_col else arb(0))
                cv = arb(cc[col])
                a = cA[col]
                b_ = cB[col]
                b_dot = arb(b_[0]) * T[0] + arb(b_[1]) * T[1] + arb(b_[2]) * T[2]
                s0 = lhs - (cv - arb(a[0]) * LA0[0] - arb(a[1]) * LA0[1] - arb(a[2]) * LA0[2] - b_dot) / unit_a
                s1 = lhs - (cv - arb(a[0]) * LA1[0] - arb(a[1]) * LA1[1] - arb(a[2]) * LA1[2] - b_dot) / unit_a
                if not (s0 > 0 and s1 > 0):
                    all_ok = False
                ms = s0 if s0.lower() < s1.lower() else s1
                if gmin is None or ms.lower() < gmin.lower():
                    gmin = ms
        return all_ok, F, D, gmin

    ok, F_a, D_a, gmin = eval_at(p_arb, s_arb)
    out = {
        "ok": ok,
        "dps": dps,
        "bound": bound,
        "p": str(cert["p"]),
        "s": str(cert["s"]),
        "segments": len(segments),
        "F": F_a.str(20, radius=True),
        "D": D_a.str(20, radius=True),
        "min_slack": gmin.str(15, radius=True),
        "min_slack_lower": float(gmin.lower()),
    }
    if squeeze and ok:
        import math
        p_f = float(P_int) / float(N)
        s_f = float(S_int) / float(N)
        uf = float(UNIT)
        seg_f = [(float(int(seg["u0_num"])) / float(M), float(int(seg["u1_num"])) / float(M)) for seg in segments]
        def _slack_f(pv: float) -> float:
            qp_ = 1.0 - pv; rs_ = 1.0 - s_f
            Tf = (qp_**3, pv * qp_**2, 3*pv**2 - 2*pv**3)
            Sf = (rs_**2 * (1 + 2*s_f), s_f**2 * rs_, s_f**3)
            Ff = 3*s_f**2*(Tf[1]+Tf[2]) - s_f**3*Tf[2] - 1.0
            df_ = (Tf[1]+Tf[2]) - (Sf[1]+Sf[2]); ef_ = df_ + (Tf[1]-Sf[1]); Df = Sf[1]-Tf[1]
            if Df <= 0 or (bsign == 1 and Ff >= 0) or (bsign == -1 and Ff <= 0):
                return -1.0
            qff, qef = -bsign * df_ / Df, -bsign * ef_ / Df
            ms = 1e300
            for (u0f, u1f), (_, _, cc, cA, cB, acols) in zip(seg_f, seg_data):
                LA0f = ((1 - u0f)*Sf[0] + u0f*Tf[0], (1 - u0f)*Sf[1] + u0f*Tf[1], (1 - u0f)*Sf[2] + u0f*Tf[2])
                LA1f = ((1 - u1f)*Sf[0] + u1f*Tf[0], (1 - u1f)*Sf[1] + u1f*Tf[1], (1 - u1f)*Sf[2] + u1f*Tf[2])
                for col in acols:
                    lhs = qff if col == free_col else (qef if col == wired_col else 0.0)
                    cv = cc[col]; a = cA[col]; b_ = cB[col]
                    b_dot = b_[0]*Tf[0] + b_[1]*Tf[1] + b_[2]*Tf[2]
                    s0 = lhs - (cv - a[0]*LA0f[0] - a[1]*LA0f[1] - a[2]*LA0f[2] - b_dot) / uf
                    s1 = lhs - (cv - a[0]*LA1f[0] - a[1]*LA1f[1] - a[2]*LA1f[2] - b_dot) / uf
                    if s0 < ms: ms = s0
                    if s1 < ms: ms = s1
            return ms

        lo = p_f if bsign == 1 else p_f - 2e-6
        hi = p_f + 2e-6 if bsign == 1 else p_f
        for _ in range(25):
            mid = 0.5 * (lo + hi)
            if _slack_f(mid) > 1e-10:
                if bsign == 1: lo = mid
                else: hi = mid
            else:
                if bsign == 1: hi = mid
                else: lo = mid
        cand_f = lo if bsign == 1 else hi
        q_den = max(100000000, N * 10)
        q_mul = q_den // N
        cand_q = (math.floor(cand_f * q_den) if bsign == 1 else math.ceil(cand_f * q_den))
        for backoff in (0, 1, 2, 5, 10):
            cq = cand_q - backoff if bsign == 1 else cand_q + backoff
            if (bsign == 1 and cq < P_int * q_mul) or (bsign == -1 and cq > P_int * q_mul):
                cq = P_int * q_mul
            p_cand = arb(cq) / arb(q_den)
            ok_c, _, _, gmin_c = eval_at(p_cand, s_arb)
            if ok_c:
                out["squeezed_p"] = f"{cq / q_den:.8f}"
                out["squeezed_p_num"] = int(cq)
                out["squeezed_p_den"] = int(q_den)
                out["squeezed_min_slack_lower"] = float(gmin_c.lower())
                break
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cert", type=Path)
    ap.add_argument("--dps", type=int, default=80)
    ap.add_argument("--squeeze", action="store_true")
    ap.add_argument("--json-out", type=Path, default=None)
    args = ap.parse_args()
    cert = vs.load_certificate(args.cert)
    if "segments" in cert:
        res = verify_pw_arb(cert, dps=args.dps, squeeze=args.squeeze)
    elif cert.get("multi_rows"):
        raise SystemExit("verify_arb currently handles 1-site rows and segments")
    else:
        res = verify_arb_exact(cert, dps=args.dps, squeeze=args.squeeze)
    print(json.dumps(res, indent=2))
    if args.json_out is not None:
        args.json_out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
