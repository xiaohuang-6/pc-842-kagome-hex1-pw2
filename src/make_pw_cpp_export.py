"""Export a single segment [u0_num, u1_num] / u_den of a PC-842 certificate for C++17 BigInt check.

License: Apache-2.0.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from decimal import Decimal
from pathlib import Path

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kagome_ops as ko  # noqa: E402


def export_segment(cert_path: Path, seg_idx: int, out_txt: Path) -> None:
    opener = gzip.open if cert_path.suffix == ".gz" else open
    with opener(cert_path, "rt", encoding="utf-8") as fh:
        cert = json.load(fh)
    N = int(cert["N"])
    UNIT = int(cert["UNIT"])
    P = int(Decimal(str(cert["p"])) * Decimal(N))
    S = int(Decimal(str(cert["s"])) * Decimal(N))
    bsign = 1 if cert["bound"] == "lower" else -1
    if "segments" in cert:
        seg = cert["segments"][seg_idx]
        u0n, u1n, ud = int(seg["u0_num"]), int(seg["u1_num"]), int(seg["u_den"])
        rows = seg["rows"]
    else:
        u0n, u1n, ud = 0, 1, 1
        rows = cert["rows"]
    tpls = [tuple(sorted(tuple(int(c) for c in x) for x in t)) for t in cert["templates"]]
    tidx = {t: i for i, t in enumerate(tpls)}
    with open(out_txt, "w", encoding="utf-8") as out:
        out.write(f"{bsign} {P} {S} {N} {UNIT} {u0n} {u1n} {ud}\n")
        out.write(f"{len(tpls)}\n")
        for t in tpls:
            out.write(f"{len(t)}")
            for x in t:
                out.write(f" {x[0]} {x[1]} {x[2]}")
            out.write("\n")
        out.write(f"{len(rows)}\n")
        vcache = {}
        for entry in rows:
            p_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[0]))
            c_t = tuple(sorted(tuple(int(c) for c in x) for x in entry[1]))
            z = entry[2]
            Y = int(entry[3])
            key = (p_t, c_t)
            if key not in vcache:
                v_pick = None
                for v in p_t:
                    rest = tuple(x for x in p_t if x != v)
                    if ko.connected(rest) and ko.canon(rest) == c_t:
                        v_pick = v
                        break
                if v_pick is None:
                    raise ValueError(f"no 1-site deletion {p_t} -> {c_t}")
                vcache[key] = v_pick
            v = vcache[key]
            out.write(f"{tidx[p_t]} {tidx[c_t]} 1 {v[0]} {v[1]} {v[2]} {len(z)}")
            for zv in z:
                out.write(f" {int(zv)}")
            out.write(f" {Y}\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cert", type=Path)
    ap.add_argument("--seg", type=int, default=0)
    ap.add_argument("out_txt", type=Path)
    a = ap.parse_args()
    export_segment(a.cert, a.seg, a.out_txt)
