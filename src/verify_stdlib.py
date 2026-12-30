"""Zero-dependency Python standard-library exact integer verifier for PC-842 certificates.

License: Apache-2.0.
Checks any certificate JSON / JSON.GZ (supporting 1-site deletions and multi-site S-deletions):
  1. Rebuilds all canonical templates, boundary ports, stabilizer orbits, and active columns.
  2. Recomputes every transition by TWO independent rules (label rewrite AND union-find on ports)
     and fails immediately if they disagree on any transition.
  3. Checks exact integer arithmetic with denominator UNIT * N^3 * D (zero floating point in checks):
       - T_0 + 3*T_1 + T_2 == N^3 and S_0 + 3*S_1 + S_2 == N^3
       - D = S_1 - T_1 > 0
       - F(p, s) < 0 for lower bound (b=+1), F(p, s) > 0 for upper bound (b=-1)
       - Every active column has strictly positive slack at u = 0 and u = 1
         (and hence for all u in [0, 1] by affinity of R(u)).
  4. Rejects duplicate rows, unknown templates/states, non-integer fields, and -O / PYTHONOPTIMIZE.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from pathlib import Path

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kagome_ops as ko  # noqa: E402


def _parse_exact_scaled(val_str: str, N: int, label: str) -> int:
    d = Decimal(val_str) * Decimal(N)
    if d != d.to_integral_value():
        raise ValueError(f"{label}={val_str} is not an exact integer multiple of 1/{N}")
    iv = int(d)
    if iv <= 0 or iv >= N:
        raise ValueError(f"{label}={val_str} out of open interval (0, 1)")
    return iv


def _worker_group(args):
    parent, child, v, rows_zy, l0, l1, N3, verify_dual = args
    pst, psym = ko.states_and_syms(parent)
    cst, csym = ko.states_and_syms(child)
    cidx = {z: i for i, z in enumerate(cst)}
    m = len(psym)
    legs, exits, n_bnd, n_tot = ko.single_deletion_meta(parent, v, child)

    yz = [0] * len(cst)
    child_delta: dict[tuple[tuple[tuple[int, int, int], ...], int], int] = {}
    for z, Y in rows_zy:
        zi = cidx[z]
        yz[zi] = Y
        child_delta[(child, zi)] = child_delta.get((child, zi), 0) + m * Y * N3

    par_delta0: dict[int, int] = {}
    par_delta1: dict[int, int] = {}
    active_p: list[int] = []
    n_trans = 0
    for wi, w in enumerate(pst):
        z_tag: dict[tuple[int, int], int] = {}
        for pm in psym:
            raw = tuple(w[i] for i in pm)
            for gi in range(5):
                r_a = ko.transfer_one_label(raw, legs, exits, gi)
                if verify_dual:
                    r_b = ko.transfer_one_dsu(n_bnd, n_tot, raw, legs, exits, gi)
                    if r_a != r_b:
                        raise RuntimeError(f"dual-rule mismatch on {parent} -{v}->{child} w={w} gi={gi}: {r_a} != {r_b}")
                n_trans += 1
                if r_a is not None:
                    z = min(ko.normalize(tuple(r_a[i] for i in q)) for q in csym)
                    zi = cidx[z]
                    tg = ko.TAGS[gi]
                    z_tag[(zi, tg)] = z_tag.get((zi, tg), 0) + 1
        if z_tag:
            active_p.append(wi)
            acc0 = 0
            acc1 = 0
            for (zi, tg), cnt in z_tag.items():
                yv = yz[zi]
                if yv:
                    cm = cnt * yv
                    acc0 += cm * l0[tg]
                    acc1 += cm * l1[tg]
            if acc0:
                par_delta0[wi] = -acc0
            if acc1:
                par_delta1[wi] = -acc1

    active_c = [cidx[z] for z, _ in rows_zy]
    return parent, child, child_delta, par_delta0, par_delta1, active_p, active_c, n_trans


def _worker_multi_group(args):
    """Exact verification of multi-site S-deletion H -> K = H \\ S by sequential 1-site transfer
    with exact dual-rule checking on every intermediate step."""
    parent, child, s_sites, rows_zy, l0_a, l0_b, l1_law, N3, verify_dual = args
    pst, psym = ko.states_and_syms(parent)
    cst, csym = ko.states_and_syms(child)
    cidx = {z: i for i, z in enumerate(cst)}
    m = len(psym)
    k_del = len(s_sites)
    # Order s_sites so intermediate patch stays connected
    rem = set(s_sites)
    cur = list(parent)
    seq = []
    while rem:
        picked = None
        for v in sorted(rem):
            nxt = [x for x in cur if x != v]
            if ko.connected(nxt):
                picked = v
                break
        if picked is None:
            raise RuntimeError(f"cannot sequentially delete {s_sites} from {parent}")
        seq.append(picked)
        rem.remove(picked)
        cur = [x for x in cur if x != picked]
    cur_t = tuple(sorted(cur))
    al = ko.alignments(cur_t, child)[0]

    # Enforce n_A(S) <= 1 for affine u-endpoint check (u in {0, 1}); higher n_A(S) requires Bernstein basis!
    n_a_del = sum(1 for v in s_sites if sum(v) == 0)
    if n_a_del > 1:
        raise ValueError(
            f"multi_row S-deletion has n_A(S)={n_a_del} > 1 (non-affine in u); "
            "use Bernstein-basis verification instead of u in {0, 1} endpoints"
        )
    # Build exact integer transition matrix for each step on reachable raw states
    # Denominator per step is N^3; over k_del steps it is N^(3*k_del)!
    cur_states: dict[tuple[int, ...], int] = {}
    init_map: dict[int, list[tuple[int, ...]]] = {}
    for wi, w in enumerate(pst):
        lst = []
        for pm in psym:
            rw = ko.normalize(tuple(w[i] for i in pm))
            lst.append(rw)
            cur_states[rw] = 1
        init_map[wi] = lst

    h_cur = parent
    step_data = []
    n_trans = 0
    for v in seq:
        h_nxt = tuple(x for x in h_cur if x != v)
        edges = ko.boundary(h_cur)
        loc = [(v, y) for y in ko.nbrs(v)]
        e_plus = edges + loc
        legs = tuple(e_plus.index(e) for e in loc)
        avail = edges + [e[::-1] for e in loc]
        brest = ko.boundary(h_nxt)
        exits = tuple(avail.index(e) for e in brest)
        n_bnd, n_tot = len(edges), len(avail)
        v_col = sum(v)
        nxt_states: dict[tuple[int, ...], int] = {}
        trans: dict[tuple[int, ...], dict[tuple[int, ...], list[int]]] = {}
        for rw in cur_states:
            d: dict[tuple[int, ...], list[int]] = {}
            for gi in range(5):
                r_a = ko.transfer_one_label(rw, legs, exits, gi)
                if verify_dual:
                    r_b = ko.transfer_one_dsu(n_bnd, n_tot, rw, legs, exits, gi)
                    if r_a != r_b:
                        raise RuntimeError(f"multi-del dual-rule mismatch at {v}: {r_a} != {r_b}")
                n_trans += 1
                if r_a is not None:
                    cnts = d.get(r_a)
                    if cnts is None:
                        cnts = [0, 0, 0]
                        d[r_a] = cnts
                    cnts[ko.TAGS[gi]] += 1
                    nxt_states[r_a] = 1
            if d:
                trans[rw] = d
        step_data.append((v_col, trans))
        h_cur = h_nxt
        cur_states = nxt_states

    # Backward propagation from Y[z] gives exact integer weights with scale N^(3*k_del)!
    # Let f_k(rw) be the exact integer expected sum of Y[z] starting from raw state rw at step k.
    f0: dict[tuple[int, ...], int] = {}
    f1: dict[tuple[int, ...], int] = {}
    yz = [0] * len(cst)
    N_extra = N3 ** (k_del - 1)
    child_delta: dict[tuple[tuple[tuple[int, int, int], ...], int], int] = {}
    for z, Y in rows_zy:
        zi = cidx[z]
        yz[zi] = Y
        child_delta[(child, zi)] = child_delta.get((child, zi), 0) + m * Y * N3 * N_extra

    for rw in cur_states:
        img = tuple(rw[i] for i in al)
        z = min(ko.normalize(tuple(img[i] for i in q)) for q in csym)
        yv = yz[cidx[z]]
        if yv:
            f0[rw] = yv
            f1[rw] = yv

    for v_col, trans in reversed(step_data):
        lw0 = l0_a if v_col == 0 else l0_b
        lw1 = l1_law
        nf0: dict[tuple[int, ...], int] = {}
        nf1: dict[tuple[int, ...], int] = {}
        for rw, d in trans.items():
            s0 = 0
            s1 = 0
            for nxt_rw, cnts in d.items():
                v0 = f0.get(nxt_rw, 0)
                if v0:
                    s0 += v0 * (cnts[0] * lw0[0] + cnts[1] * lw0[1] + cnts[2] * lw0[2])
                v1 = f1.get(nxt_rw, 0)
                if v1:
                    s1 += v1 * (cnts[0] * lw1[0] + cnts[1] * lw1[1] + cnts[2] * lw1[2])
            if s0:
                nf0[rw] = s0
            if s1:
                nf1[rw] = s1
        f0, f1 = nf0, nf1

    # Track columns with at least one reachable nonzero transition into child K (independent of Y!)
    reach = set(cur_states.keys())
    for _, trans in reversed(step_data):
        reach = {rw for rw, d in trans.items() if any(nr in reach for nr in d)}

    par_delta0: dict[int, int] = {}
    par_delta1: dict[int, int] = {}
    active_p: list[int] = []
    for wi, rws in init_map.items():
        if any(rw in reach for rw in rws):
            active_p.append(wi)
        a0 = sum(f0.get(rw, 0) for rw in rws)
        a1 = sum(f1.get(rw, 0) for rw in rws)
        if a0:
            par_delta0[wi] = -a0
        if a1:
            par_delta1[wi] = -a1
    active_c = [cidx[z] for z, _ in rows_zy]
    return parent, child, child_delta, par_delta0, par_delta1, active_p, active_c, n_trans, N_extra


def load_certificate(path: Path) -> dict:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def _worker_group_pw(args):
    """Exact integer worker for piecewise-constant y_k on subinterval [u0/M, u1/M]."""
    parent, child, v, rows_zy, l_a_u0, l_a_u1, l_b, N3, M, verify_dual = args
    pst, psym = ko.states_and_syms(parent)
    cst, csym = ko.states_and_syms(child)
    cidx = {z: i for i, z in enumerate(cst)}
    m = len(psym)
    legs, exits, n_bnd, n_tot = ko.single_deletion_meta(parent, v, child)
    v_col = sum(v)
    lu0 = l_a_u0 if v_col == 0 else l_b
    lu1 = l_a_u1 if v_col == 0 else l_b
    NM = N3 * M

    yz = [0] * len(cst)
    child_delta: dict[int, int] = {}
    for z, Y in rows_zy:
        zi = cidx[z]
        yz[zi] = Y
        child_delta[zi] = child_delta.get(zi, 0) + m * Y * NM

    par_delta0: dict[int, int] = {}
    par_delta1: dict[int, int] = {}
    active_p: list[int] = []
    n_trans = 0
    for wi, w in enumerate(pst):
        z_tag: dict[tuple[int, int], int] = {}
        for pm in psym:
            raw = tuple(w[i] for i in pm)
            for gi in range(5):
                r_a = ko.transfer_one_label(raw, legs, exits, gi)
                if verify_dual:
                    r_b = ko.transfer_one_dsu(n_bnd, n_tot, raw, legs, exits, gi)
                    if r_a != r_b:
                        raise RuntimeError(f"dual-rule mismatch on {parent} -{v}->{child} w={w} gi={gi}")
                n_trans += 1
                if r_a is not None:
                    z = min(ko.normalize(tuple(r_a[i] for i in q)) for q in csym)
                    zi = cidx[z]
                    tg = ko.TAGS[gi]
                    z_tag[(zi, tg)] = z_tag.get((zi, tg), 0) + 1
        if z_tag:
            active_p.append(wi)
            acc0 = 0
            acc1 = 0
            for (zi, tg), cnt in z_tag.items():
                yv = yz[zi]
                if yv:
                    cm = cnt * yv
                    acc0 += cm * lu0[tg]
                    acc1 += cm * lu1[tg]
            if acc0:
                par_delta0[wi] = -acc0
            if acc1:
                par_delta1[wi] = -acc1

    active_c = [cidx[z] for z, _ in rows_zy]
    return parent, child, child_delta, par_delta0, par_delta1, active_p, active_c, n_trans


def verify_pw_certificate(cert: dict, procs: int = 1, verify_dual: bool = True, quiet: bool = False) -> dict:
    """Verify a piecewise-constant y(u) certificate over an exact rational partition of [0, 1].
    Each segment k has {u0_num, u1_num, u_den, rows}; R(u) is affine in u so strict positivity
    at u0_num/u_den and u1_num/u_den certifies strict positivity on all of [u0_k, u1_k], chaining
    directly via Gronwall across [0, 1].
    """
    t0 = time.time()
    bound = cert["bound"]
    if bound not in ("lower", "upper"):
        raise ValueError(f"invalid bound: {bound}")
    bsign = 1 if bound == "lower" else -1
    N = cert["N"]
    UNIT = cert["UNIT"]
    if type(N) is not int or N <= 0 or type(UNIT) is not int or UNIT <= 0:
        raise ValueError("N and UNIT must be positive integers")
    P = _parse_exact_scaled(str(cert["p"]), N, "p")
    S = _parse_exact_scaled(str(cert["s"]), N, "s")
    Q = N - P
    R = N - S
    N3 = N * N * N
    N6 = N3 * N3

    T = (Q * Q * Q, P * Q * Q, 3 * P * P * N - 2 * P * P * P)
    S_law = (R * R * (N + 2 * S), S * S * R, S * S * S)
    if T[0] + 3 * T[1] + T[2] != N3 or S_law[0] + 3 * S_law[1] + S_law[2] != N3:
        raise ValueError("probability law does not sum to N^3")

    F_num = 3 * S * S * N * (T[1] + T[2]) - S * S * S * T[2] - N6
    if (bsign == 1 and F_num >= 0) or (bsign == -1 and F_num <= 0):
        raise ValueError(f"martini phase F has wrong sign for {bound}: F_num={F_num}")

    d_num = (T[1] + T[2]) - (S_law[1] + S_law[2])
    e_num = d_num + (T[1] - S_law[1])
    D_num = S_law[1] - T[1]
    if D_num <= 0:
        raise ValueError(f"D = S_1 - T_1 must be > 0, got {D_num}")

    tpls = [tuple(sorted(tuple(int(c) for c in x) for x in t)) for t in cert["templates"]]
    for t in tpls:
        if len(t) == 0 or any(len(x) != 3 or sum(x) not in (0, 1) for x in t):
            raise ValueError(f"invalid template site in {t}")
        if not ko.connected(t) or ko.canon(t) != t:
            raise ValueError(f"invalid template {t}")
    if len(set(tpls)) != len(tpls):
        raise ValueError("duplicate template")
    a_single = ((0, 0, 0),)
    if a_single not in tpls:
        raise ValueError("A singleton missing")
    tpl_set = set(tpls)

    segments = cert["segments"]
    if not isinstance(segments, list) or len(segments) < 1:
        raise ValueError("segments must be a non-empty list")
    M = segments[0]["u_den"]
    if type(M) is not int or M <= 0:
        raise ValueError("u_den must be a positive integer")
    prev_end = 0
    for idx, seg in enumerate(segments):
        u0n = seg["u0_num"]
        u1n = seg["u1_num"]
        ud = seg["u_den"]
        if type(u0n) is not int or type(u1n) is not int or type(ud) is not int or ud != M:
            raise ValueError(f"segment {idx} has invalid integer endpoints or mismatched u_den")
        if u0n != prev_end or u0n >= u1n or u1n > M:
            raise ValueError(f"segment {idx} [{u0n},{u1n}]/{ud} does not partition [0,1]")
        prev_end = u1n
    if prev_end != M:
        raise ValueError("segments do not reach u = 1")

    offsets: dict[tuple, int] = {}
    tpl_states: dict[tuple, list[tuple[int, ...]]] = {}
    tot_cols = 0
    for t in tpls:
        sts, _ = ko.states_and_syms(t)
        offsets[t] = tot_cols
        tpl_states[t] = sts
        tot_cols += len(sts)
    free_col = offsets[a_single] + tpl_states[a_single].index((0, 1, 2))
    wired_col = offsets[a_single] + [i for i, st in enumerate(tpl_states[a_single]) if len(set(st)) == 2][0]

    NM = N3 * M
    UNM = UNIT * NM
    denom = UNM * D_num
    q_free = -bsign * d_num * UNM
    q_wired = -bsign * e_num * UNM
    l_b = tuple(x * M for x in T)

    seg_reports = []
    global_min_f = None
    global_fail = 0
    n_trans_total = 0

    for s_idx, seg in enumerate(segments):
        u0n, u1n = seg["u0_num"], seg["u1_num"]
        l_a_u0 = tuple((M - u0n) * S_law[g] + u0n * T[g] for g in range(3))
        l_a_u1 = tuple((M - u1n) * S_law[g] + u1n * T[g] for g in range(3))
        rows = seg["rows"]
        seen_rk = set()
        grouped: dict[tuple[tuple, tuple], list[tuple[tuple[int, ...], int]]] = {}
        for entry in rows:
            if len(entry) != 4:
                raise ValueError("row must have 4 fields")
            p_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[0]))
            c_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[1]))
            z = tuple(int(c) for c in entry[2])
            Y = entry[3]
            if type(Y) is not int:
                raise ValueError("multiplier Y must be exact int")
            if p_t not in tpl_set or c_t not in tpl_set:
                raise ValueError("unknown template in segment row")
            rk = (p_t, c_t, z)
            if rk in seen_rk:
                raise ValueError("duplicate row key in segment")
            seen_rk.add(rk)
            grouped.setdefault((p_t, c_t), []).append((z, Y))

        tasks = []
        for (p_t, c_t), zys in grouped.items():
            v_pick = None
            for v in p_t:
                rest = tuple(x for x in p_t if x != v)
                if ko.connected(rest) and ko.canon(rest) == c_t:
                    v_pick = v
                    break
            if v_pick is None:
                raise ValueError(f"no 1-site deletion from {p_t} to {c_t}")
            cset = set(tpl_states[c_t])
            for z, _ in zys:
                if z not in cset:
                    raise ValueError(f"invalid child state {z} for {c_t}")
            tasks.append((p_t, c_t, v_pick, zys, l_a_u0, l_a_u1, l_b, N3, M, verify_dual))

        if procs > 1 and len(tasks) > 1:
            with ProcessPoolExecutor(max_workers=procs) as ex:
                res_list = list(ex.map(_worker_group_pw, tasks))
        else:
            res_list = [_worker_group_pw(tk) for tk in tasks]

        ry0 = [0] * tot_cols
        ry1 = [0] * tot_cols
        active = bytearray(tot_cols)
        active[free_col] = 1
        active[wired_col] = 1
        for p_t, c_t, c_delta, pd0, pd1, ap, ac, nt in res_list:
            n_trans_total += nt
            poff = offsets[p_t]
            coff = offsets[c_t]
            for wi in ap:
                active[poff + wi] = 1
            for zi in ac:
                active[coff + zi] = 1
            for zi, val in c_delta.items():
                ry0[coff + zi] += val
                ry1[coff + zi] += val
            for wi, val in pd0.items():
                ry0[poff + wi] += val
            for wi, val in pd1.items():
                ry1[poff + wi] += val

        min_s = None
        n_active = 0
        n_fail = 0
        for col in range(tot_cols):
            if not active[col]:
                continue
            n_active += 1
            lhs = q_free if col == free_col else (q_wired if col == wired_col else 0)
            s0 = lhs - D_num * ry0[col]
            s1 = lhs - D_num * ry1[col]
            if s0 <= 0 or s1 <= 0:
                n_fail += 1
            ms = s0 if s0 < s1 else s1
            if min_s is None or ms < min_s:
                min_s = ms
        ms_f = float(min_s) / float(denom) if min_s is not None else 0.0
        global_fail += n_fail
        if global_min_f is None or ms_f < global_min_f:
            global_min_f = ms_f
        seg_reports.append({
            "segment": s_idx,
            "u0": f"{u0n}/{M}",
            "u1": f"{u1n}/{M}",
            "rows": len(rows),
            "active_cols": n_active,
            "n_fail": n_fail,
            "min_slack": ms_f,
        })

    ok = (global_fail == 0)
    dt = time.time() - t0
    if not quiet:
        op = ">" if bsign == 1 else "<"
        print(f"PW certificate bound={bound} p={cert['p']} s={cert['s']} segments={len(segments)} templates={len(tpls)} dual_trans={n_trans_total}")
        print(f"F_num={F_num} ({'negative' if F_num < 0 else 'positive'}) D_num={D_num}")
        for sr in seg_reports:
            print(f"  seg {sr['segment']} [{sr['u0']}, {sr['u1']}]: rows={sr['rows']} active={sr['active_cols']} fails={sr['n_fail']} min_slack={sr['min_slack']:.6e}")
        print(f"{'VERIFIED' if ok else 'REJECTED'}: p_c {op} {cert['p']} (min_slack={global_min_f:.6e}, {dt:.2f}s)")
    return {
        "ok": ok,
        "bound": bound,
        "p": str(cert["p"]),
        "s": str(cert["s"]),
        "templates": len(tpls),
        "segments": seg_reports,
        "n_fail": global_fail,
        "F_num": str(F_num),
        "D_num": str(D_num),
        "min_slack": global_min_f,
        "transitions_checked": n_trans_total,
        "elapsed_s": dt,
    }


def verify_certificate(cert: dict, procs: int = 1, verify_dual: bool = True, quiet: bool = False) -> dict:
    if "segments" in cert:
        return verify_pw_certificate(cert, procs=procs, verify_dual=verify_dual, quiet=quiet)
    t0 = time.time()
    bound = cert["bound"]
    if bound not in ("lower", "upper"):
        raise ValueError(f"invalid bound: {bound}")
    bsign = 1 if bound == "lower" else -1
    N = cert["N"]
    UNIT = cert["UNIT"]
    if type(N) is not int or N <= 0 or type(UNIT) is not int or UNIT <= 0:
        raise ValueError("N and UNIT must be positive integers")
    P = _parse_exact_scaled(str(cert["p"]), N, "p")
    S = _parse_exact_scaled(str(cert["s"]), N, "s")
    Q = N - P
    R = N - S
    N3 = N * N * N
    N6 = N3 * N3

    T = (Q * Q * Q, P * Q * Q, 3 * P * P * N - 2 * P * P * P)
    S_law = (R * R * (N + 2 * S), S * S * R, S * S * S)
    if T[0] + 3 * T[1] + T[2] != N3:
        raise ValueError("T law does not sum to N^3")
    if S_law[0] + 3 * S_law[1] + S_law[2] != N3:
        raise ValueError("S law does not sum to N^3")

    F_num = 3 * S * S * N * (T[1] + T[2]) - S * S * S * T[2] - N6
    if (bsign == 1 and F_num >= 0) or (bsign == -1 and F_num <= 0):
        raise ValueError(f"martini phase F has wrong sign for {bound}: F_num={F_num}")

    d_num = (T[1] + T[2]) - (S_law[1] + S_law[2])
    e_num = d_num + (T[1] - S_law[1])
    D_num = S_law[1] - T[1]
    if D_num <= 0:
        raise ValueError(f"D = S_1 - T_1 must be > 0, got {D_num}")

    tpls_raw = cert["templates"]
    tpls = [tuple(sorted(tuple(int(c) for c in x) for x in t)) for t in tpls_raw]
    for t in tpls:
        if len(t) == 0 or any(len(x) != 3 or sum(x) not in (0, 1) for x in t):
            raise ValueError(f"invalid template site in {t}")
        if not ko.connected(t):
            raise ValueError(f"disconnected template {t}")
        if ko.canon(t) != t:
            raise ValueError(f"non-canonical template {t}")
    if len(set(tpls)) != len(tpls):
        raise ValueError("duplicate template")
    a_single = ((0, 0, 0),)
    if a_single not in tpls:
        raise ValueError("A singleton ((0,0,0),) missing from templates")
    tpl_set = set(tpls)

    # Check if optional multi_rows exist (generalized S-deletions)
    multi_rows = cert.get("multi_rows", [])
    rows = cert["rows"]

    # Determine max deletion order k_max so we use a single exact integer scale!
    max_k = 1
    for mr in multi_rows:
        if len(mr) != 5:
            raise ValueError("multi_row must have 5 fields [parent, child, s_sites, z, Y]")
        s_len = len(mr[2])
        if s_len < 1:
            raise ValueError("multi_row s_sites empty")
        if s_len > max_k:
            max_k = s_len
    scale_N = N3 ** max_k

    # Parse and group 1-site rows by (parent, child) using first valid deletion site v
    seen_row_keys = set()
    grouped_1: dict[tuple[tuple, tuple], list[tuple[tuple[int, ...], int]]] = {}
    for entry in rows:
        if len(entry) != 4:
            raise ValueError("row must have 4 fields [parent, child, z, Y]")
        p_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[0]))
        c_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[1]))
        z = tuple(int(c) for c in entry[2])
        Y = entry[3]
        if type(Y) is not int:
            raise ValueError(f"multiplier Y must be exact int, got {type(Y)}")
        if p_t not in tpl_set or c_t not in tpl_set:
            raise ValueError(f"unknown template in row ({p_t}, {c_t})")
        rk = (p_t, c_t, z)
        if rk in seen_row_keys:
            raise ValueError(f"duplicate row key {rk}")
        seen_row_keys.add(rk)
        grouped_1.setdefault((p_t, c_t), []).append((z, Y))

    # Build 1-site tasks (pick first v in parent site order with parent - v connected & equivalent to child)
    tasks_1 = []
    for (p_t, c_t), zys in grouped_1.items():
        v_pick = None
        for v in p_t:
            rest = tuple(x for x in p_t if x != v)
            if ko.connected(rest) and ko.canon(rest) == c_t:
                v_pick = v
                break
        if v_pick is None:
            raise ValueError(f"no 1-site deletion from {p_t} to {c_t}")
        v_col = sum(v_col_c for v_col_c in v_pick)
        l0 = S_law if v_col == 0 else T
        cst, _ = ko.states_and_syms(c_t)
        cset = set(cst)
        for z, _ in zys:
            if z not in cset:
                raise ValueError(f"invalid child state {z} for {c_t}")
        tasks_1.append((p_t, c_t, v_pick, zys, l0, T, N3, verify_dual))

    # Parse and group multi-site S-deletion rows
    seen_mr_keys = set()
    grouped_m: dict[tuple[tuple, tuple, tuple], list[tuple[tuple[int, ...], int]]] = {}
    for entry in multi_rows:
        p_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[0]))
        c_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[1]))
        s_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[2]))
        z = tuple(int(c) for c in entry[3])
        Y = entry[4]
        if type(Y) is not int:
            raise ValueError(f"multi_row Y must be exact int, got {type(Y)}")
        if p_t not in tpl_set or c_t not in tpl_set:
            raise ValueError(f"unknown template in multi_row ({p_t}, {c_t})")
        if not set(s_t).issubset(set(p_t)):
            raise ValueError(f"S_sites not subset of parent in multi_row")
        rest = tuple(x for x in p_t if x not in set(s_t))
        if not ko.connected(rest) or ko.canon(rest) != c_t:
            raise ValueError(f"parent - S is not connected or not equivalent to child")
        rk = (p_t, c_t, s_t, z)
        if rk in seen_mr_keys:
            raise ValueError(f"duplicate multi_row key {rk}")
        seen_mr_keys.add(rk)
        cst, _ = ko.states_and_syms(c_t)
        if z not in set(cst):
            raise ValueError(f"invalid child state {z} for {c_t} in multi_row")
        grouped_m.setdefault((p_t, c_t, s_t), []).append((z, Y))

    tasks_m = [
        (p_t, c_t, s_t, zys, S_law, T, T, N3, verify_dual)
        for (p_t, c_t, s_t), zys in grouped_m.items()
    ]

    # Map every (template, state_idx) -> global column index
    offsets: dict[tuple, int] = {}
    tpl_states: dict[tuple, list[tuple[int, ...]]] = {}
    tot_cols = 0
    for t in tpls:
        sts, _ = ko.states_and_syms(t)
        offsets[t] = tot_cols
        tpl_states[t] = sts
        tot_cols += len(sts)

    ry0 = [0] * tot_cols
    ry1 = [0] * tot_cols
    active = bytearray(tot_cols)
    free_col = offsets[a_single] + tpl_states[a_single].index((0, 1, 2))
    wired_idx = [i for i, st in enumerate(tpl_states[a_single]) if len(set(st)) == 2][0]
    wired_col = offsets[a_single] + wired_idx
    active[free_col] = 1
    active[wired_col] = 1

    n_trans_total = 0
    if procs > 1 and (len(tasks_1) > 1 or len(tasks_m) > 1):
        with ProcessPoolExecutor(max_workers=procs) as ex:
            res1 = list(ex.map(_worker_group, tasks_1))
            resm = list(ex.map(_worker_multi_group, tasks_m)) if tasks_m else []
    else:
        res1 = [_worker_group(tk) for tk in tasks_1]
        resm = [_worker_multi_group(tk) for tk in tasks_m]

    mult_1 = N3 ** (max_k - 1)
    for p_t, c_t, c_delta, pd0, pd1, ap, ac, nt in res1:
        n_trans_total += nt
        poff = offsets[p_t]
        coff = offsets[c_t]
        for wi in ap:
            active[poff + wi] = 1
        for zi in ac:
            active[coff + zi] = 1
        for (_, zi), val in c_delta.items():
            v_sc = val * mult_1
            ry0[coff + zi] += v_sc
            ry1[coff + zi] += v_sc
        for wi, val in pd0.items():
            ry0[poff + wi] += val * mult_1
        for wi, val in pd1.items():
            ry1[poff + wi] += val * mult_1

    for p_t, c_t, c_delta, pd0, pd1, ap, ac, nt, n_ex in resm:
        n_trans_total += nt
        step_mult = scale_N // (N3 * n_ex)
        poff = offsets[p_t]
        coff = offsets[c_t]
        for wi in ap:
            active[poff + wi] = 1
        for zi in ac:
            active[coff + zi] = 1
        for (_, zi), val in c_delta.items():
            v_sc = val * step_mult
            ry0[coff + zi] += v_sc
            ry1[coff + zi] += v_sc
        for wi, val in pd0.items():
            ry0[poff + wi] += val * step_mult
        for wi, val in pd1.items():
            ry1[poff + wi] += val * step_mult

    # Exact integer check on every active column:
    # q_col * (UNIT * scale_N * D_num) - D_num * ry_col > 0
    UN = UNIT * scale_N
    denom = UN * D_num
    q_free = -bsign * d_num * UN
    q_wired = -bsign * e_num * UN

    min_sl0 = None
    min_sl1 = None
    min_c0 = None
    min_c1 = None
    n_active = 0
    n_fail = 0

    col_owner = []
    for t in tpls:
        for st in tpl_states[t]:
            col_owner.append((t, st))

    for col in range(tot_cols):
        if not active[col]:
            continue
        n_active += 1
        lhs = q_free if col == free_col else (q_wired if col == wired_col else 0)
        s0 = lhs - D_num * ry0[col]
        s1 = lhs - D_num * ry1[col]
        if s0 <= 0 or s1 <= 0:
            n_fail += 1
        if min_sl0 is None or s0 < min_sl0:
            min_sl0 = s0
            min_c0 = col_owner[col]
        if min_sl1 is None or s1 < min_sl1:
            min_sl1 = s1
            min_c1 = col_owner[col]

    dt = time.time() - t0
    sl0_f = float(min_sl0) / float(denom) if min_sl0 is not None else 0.0
    sl1_f = float(min_sl1) / float(denom) if min_sl1 is not None else 0.0
    min_f = min(sl0_f, sl1_f)
    ok = (n_fail == 0)

    if not quiet:
        print(
            f"certificate bound={bound} p={cert['p']} s={cert['s']} "
            f"templates={len(tpls)} rows={len(rows)} multi_rows={len(multi_rows)} "
            f"active_cols={n_active}/{tot_cols} transitions_dual_checked={n_trans_total}"
        )
        print(f"F_num={F_num} ({'negative' if F_num < 0 else 'positive'}) D_num={D_num} max_k={max_k}")
        print(f"u=0 min_slack={sl0_f:.6e} col={min_c0}")
        print(f"u=1 min_slack={sl1_f:.6e} col={min_c1}")
        if ok:
            op = ">" if bsign == 1 else "<"
            print(f"VERIFIED: p_c {op} {cert['p']} (exact strict slack on all {n_active} active columns, {dt:.2f}s)")
        else:
            print(f"REJECTED: {n_fail} failing columns (min_slack={min_f:.6e}, {dt:.2f}s)")

    return {
        "ok": ok,
        "bound": bound,
        "p": str(cert["p"]),
        "s": str(cert["s"]),
        "templates": len(tpls),
        "rows": len(rows),
        "multi_rows": len(multi_rows),
        "active_cols": n_active,
        "total_cols": tot_cols,
        "n_fail": n_fail,
        "F_num": str(F_num),
        "D_num": str(D_num),
        "min_slack_u0": sl0_f,
        "min_slack_u1": sl1_f,
        "min_slack": min_f,
        "min_slack_num_u0": str(min_sl0),
        "min_slack_num_u1": str(min_sl1),
        "denom": str(denom),
        "transitions_checked": n_trans_total,
        "elapsed_s": dt,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Exact stdlib verifier for PC-842 certificates")
    ap.add_argument("cert", type=Path)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--no-dual", action="store_true")
    ap.add_argument("--json-out", type=Path, default=None)
    args = ap.parse_args()
    cert = load_certificate(args.cert)
    res = verify_certificate(cert, procs=args.procs, verify_dual=not args.no_dual)
    if args.json_out is not None:
        args.json_out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
