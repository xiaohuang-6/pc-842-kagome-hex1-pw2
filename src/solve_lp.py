"""Standalone matrix builder and C++17 L-BFGS soft-min driver for PC-842 (Apache-2.0).

Rebuilds the overlapping pivotal-state consistency LP for `all6+hex1` (38 templates:
all 36 connected patches of at most 6 sites plus both 7-site hexagon-plus-pendant patches,
476,406 exterior-state columns, 317,726 first-deletion consistency rows) from scratch using
`kagome_ops.py` and drives `lbfgs_softmin.cpp` (compiled with g++ -std=c++17 -O3 -pthread).
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import struct
import subprocess
import sys
import time
from multiprocessing import Pool
from pathlib import Path

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.sparse import coo_matrix, csr_matrix, hstack, vstack  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kagome_ops as ko  # noqa: E402
import make_cert as mc  # noqa: E402


def law_T(p: float) -> np.ndarray:
    return np.array([(1.0 - p) ** 3, p * (1.0 - p) ** 2, 3.0 * p**2 - 2.0 * p**3])


def law_S(s: float) -> np.ndarray:
    return np.array([(1.0 - s) ** 3 + 3.0 * s * (1.0 - s) ** 2, s**2 * (1.0 - s), s**3])


def martini_F(p: float, s: float) -> float:
    t = law_T(p)
    return float(3.0 * s**2 * (t[1] + t[2]) - s**3 * t[2] - 1.0)


def scrit(p: float) -> float:
    return float(brentq(lambda s: martini_F(p, s), 0.5, 1.0, xtol=1e-15))


def _rows_worker(args):
    par, child_of = args
    pst, psym = ko.states_and_syms(par)
    m = len(psym)
    out = []
    seen = set()
    for v in par:
        rest = tuple(x for x in par if x != v)
        if not ko.connected(rest):
            continue
        c = ko.canon(rest)
        if c not in child_of or c in seen:
            continue
        seen.add(c)
        child = child_of[c]
        legs, exits, _, _ = ko.single_deletion_meta(par, v, child)
        cst, csym = ko.states_and_syms(child)
        cidx = {z: i for i, z in enumerate(cst)}
        acc: dict[tuple, int] = {}
        vcol = sum(v)
        for w in pst:
            for pm in psym:
                raw = tuple(w[i] for i in pm)
                for gi in range(5):
                    ra = ko.transfer_one_label(raw, legs, exits, gi)
                    if ra is not None:
                        z = min(ko.normalize(tuple(ra[i] for i in q)) for q in csym)
                        k = (cidx[z], w, vcol, ko.TAGS[gi])
                        acc[k] = acc.get(k, 0) + 1
        byz: dict[int, dict] = {}
        for (zi, pw, col, tag), n in acc.items():
            byz.setdefault(zi, {})[(pw, col, tag)] = n
        for zi, z in enumerate(cst):
            out.append(((child, z), m, byz.get(zi, {})))
    return out


def build_system(blocks: list, procs: int = 16) -> dict:
    t0 = time.time()
    child_of = {ko.canon(bk): bk for bk in blocks}
    cols = [(bk, w) for bk in blocks for w in ko.states_and_syms(bk)[0]]
    col_idx = {c: i for i, c in enumerate(cols)}
    with Pool(procs) as pool:
        res = pool.map(_rows_worker, [(bk, child_of) for bk in blocks], chunksize=1)
    ei, ej, ev = [], [], []
    N = {(c, g): [[], [], []] for c in (0, 1) for g in (0, 1, 2)}
    rr = 0
    rkeys = []
    for par, rows in zip(blocks, res):
        for cz, m, terms in rows:
            rkeys.append((par, cz[0], cz[1]))
            ei.append(rr)
            ej.append(col_idx[cz])
            ev.append(m)
            for (pw, col, tag), n in terms.items():
                L = N[(col, tag)]
                L[0].append(rr)
                L[1].append(col_idx[(par, pw)])
                L[2].append(n)
            rr += 1
    sh = (rr, len(cols))
    M = {"E": coo_matrix((ev, (ei, ej)), shape=sh).tocsr()}
    for k, L in N.items():
        M[k] = coo_matrix((L[2], (L[0], L[1])), shape=sh).tocsr()
    free = col_idx[(blocks[0], (0, 1, 2))]
    wired = [i for i, (bk, w) in enumerate(cols) if bk == blocks[0] and len(set(w)) == 2][0]
    nz = abs(M["E"])
    for k in N:
        nz = nz + abs(M[k])
    live = np.flatnonzero(np.asarray(nz.sum(axis=0)).ravel() > 0)
    live = np.union1d(live, [free, wired])
    for k in M:
        M[k] = M[k][:, live]
    pos = {int(c): i for i, c in enumerate(live)}
    print(f"Built {len(blocks)} templates, {len(live)} live cols, {rr} rows in {time.time()-t0:.1f}s")
    return {"M": M, "free": pos[free], "wired": pos[wired], "nc": len(live), "nr": rr, "rkeys": rkeys, "blocks": blocks}


def _export_bin(path: Path, A_csr: csr_matrix, qq: np.ndarray, y0: np.ndarray) -> None:
    A_csr = A_csr.tocsr()
    with open(path, "wb") as f:
        f.write(struct.pack("<qqq", A_csr.shape[0], A_csr.shape[1], A_csr.nnz))
        f.write(np.asarray(qq, dtype=np.float64).tobytes())
        f.write(np.asarray(A_csr.indptr, dtype=np.int64).tobytes())
        f.write(np.asarray(A_csr.indices, dtype=np.int32).tobytes())
        f.write(np.asarray(A_csr.data, dtype=np.float64).tobytes())
        f.write(np.asarray(y0, dtype=np.float64).tobytes())


def solve_cert(
    set_name: str,
    bound: str,
    p_str: str,
    segments: int,
    seconds: float,
    threads: int,
    solver_bin: Path,
    out_gz: Path,
    betas: str = "1e6,3e6,1e7,3e7,1e8,3e8",
    maxcor: int = 50,
    warm_cert: Path | None = None,
    unit: int = 10**12,
) -> float:
    all6 = ko.templates_upto(6)
    ext = ko.polyhex_extensions()
    if set_name == "all6":
        blks = all6
    elif set_name == "all6+hex1":
        blks = all6 + ext["hex+1"]
    else:
        raise ValueError(f"unknown set_name: {set_name}")
    B = build_system(blks, procs=min(threads, 16))
    bsign = 1 if bound == "lower" else -1
    p = float(p_str)
    sc = scrit(p)
    s = np.floor(sc * 1e6) / 1e6 if bsign == 1 else np.ceil(sc * 1e6) / 1e6
    s_str = f"{s:.6f}"
    lt, ls = law_T(p), law_S(s)
    d = lt[1] + lt[2] - ls[1] - ls[2]
    e = d + lt[1] - ls[1]
    D = d - e
    q = np.zeros(B["nc"])
    q[B["free"]] = -bsign * d / D
    q[B["wired"]] = -bsign * e / D
    M = B["M"]

    def R_at(u: float):
        la = (1.0 - u) * ls + u * lt
        out = M["E"].astype(float)
        for g in range(3):
            out = out - la[g] * M[(0, g)] - lt[g] * M[(1, g)]
        return out

    nc, nr = B["nc"], B["nr"]
    if segments == 1:
        A = vstack([R_at(0.0).T, R_at(1.0).T]).tocsr()
        qq = np.concatenate([q, q])
    else:
        rows_a = []
        for k in range(segments):
            rk0 = R_at(k / segments).T
            rk1 = R_at((k + 1) / segments).T
            rk = vstack([rk0, rk1])
            blist = [rk if j == k else csr_matrix((2 * nc, nr)) for j in range(segments)]
            rows_a.append(hstack(blist))
        A = vstack(rows_a).tocsr()
        qq = np.concatenate([q] * (2 * segments))

    if warm_cert is not None:
        opener = gzip.open if warm_cert.suffix == ".gz" else open
        with opener(warm_cert, "rt", encoding="utf-8") as fh:
            wc = json.load(fh)
        val = {(tuple(map(tuple, a)), tuple(map(tuple, b_)), tuple(z)): Y / wc["UNIT"] for a, b_, z, Y in wc["rows"]}
        yk = np.array([val.get(k, 0.0) for k in B["rkeys"]], dtype=np.float64)
        y0 = np.concatenate([yk] * segments)
    else:
        y0 = np.zeros(segments * nr, dtype=np.float64)

    in_bin = out_gz.with_suffix(".in.bin")
    out_bin = out_gz.with_suffix(".out.bin")
    _export_bin(in_bin, A, qq, y0)
    subprocess.run([str(solver_bin), str(in_bin), str(out_bin), str(threads), str(seconds), betas, str(maxcor)], check=True)
    y_best = np.fromfile(out_bin, dtype=np.float64)
    in_bin.unlink(missing_ok=True)
    out_bin.unlink(missing_ok=True)
    ms = float((qq - A @ y_best).min())
    if segments == 1:
        mc.write_cert(out_gz, set_name, bound, p_str, s_str, 1000000, unit, blks, B["rkeys"], y_best)
    else:
        segs = []
        for k in range(segments):
            rk_rows = []
            for (par, ch, z), val in zip(B["rkeys"], y_best[k * nr : (k + 1) * nr]):
                Y = int(round(float(val) * unit))
                if Y != 0:
                    rk_rows.append([[list(x) for x in par], [list(x) for x in ch], list(z), Y])
            segs.append({"u0_num": k, "u1_num": k + 1, "u_den": segments, "rows": rk_rows})
        with gzip.open(out_gz, "wt", encoding="utf-8") as fh:
            json.dump({"set": set_name, "bound": bound, "p": p_str, "s": s_str, "N": 1000000, "UNIT": int(unit), "templates": [[list(x) for x in t] for t in blks], "segments": segs}, fh, separators=(",", ":"))
    return ms


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="all6+hex1")
    ap.add_argument("--bound", choices=["lower", "upper"], required=True)
    ap.add_argument("--p", required=True)
    ap.add_argument("--segments", type=int, default=1)
    ap.add_argument("--seconds", type=float, default=120.0)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--solver-bin", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--warm-cert", type=Path, default=None)
    args = ap.parse_args()
    ms = solve_cert(args.set, args.bound, args.p, args.segments, args.seconds, args.threads, args.solver_bin, args.out, warm_cert=args.warm_cert)
    print(f"RESULT bound={args.bound} p={args.p} segments={args.segments} true_min_slack={ms:+.6e}")
    return 0 if ms > 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
