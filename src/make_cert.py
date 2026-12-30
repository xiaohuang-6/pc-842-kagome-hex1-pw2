"""Round floating-point multipliers into an exact integer certificate JSON(.gz).

License: Apache-2.0.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from pathlib import Path

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

import numpy as np  # noqa: E402


def write_cert(
    out_path: Path,
    set_name: str,
    bound: str,
    p_str: str,
    s_str: str,
    N: int,
    UNIT: int,
    templates: list,
    row_keys: list,
    y_vec: np.ndarray,
    multi_keys: list | None = None,
    y_multi: np.ndarray | None = None,
) -> None:
    rows_out = []
    for (par, ch, z), val in zip(row_keys, y_vec):
        Y = int(round(float(val) * UNIT))
        if Y != 0:
            rows_out.append([
                [list(x) for x in par],
                [list(x) for x in ch],
                list(z),
                Y,
            ])
    payload = {
        "set": set_name,
        "bound": bound,
        "p": p_str,
        "s": s_str,
        "N": int(N),
        "UNIT": int(UNIT),
        "templates": [[list(x) for x in t] for t in templates],
        "rows": rows_out,
    }
    if multi_keys and y_multi is not None:
        m_out = []
        for (par, ch, s_sites, z), val in zip(multi_keys, y_multi):
            Y = int(round(float(val) * UNIT))
            if Y != 0:
                m_out.append([
                    [list(x) for x in par],
                    [list(x) for x in ch],
                    [list(x) for x in s_sites],
                    list(z),
                    Y,
                ])
        if m_out:
            payload["multi_rows"] = m_out
    opener = gzip.open if out_path.suffix == ".gz" else open
    with opener(out_path, "wt", encoding="utf-8") as fh:
        json.dump(payload, fh, separators=(",", ":"))


def export_for_cpp(cert_path: Path, out_txt: Path) -> None:
    opener = gzip.open if cert_path.suffix == ".gz" else open
    with opener(cert_path, "rt", encoding="utf-8") as fh:
        cert = json.load(fh)
    if cert.get("multi_rows"):
        raise ValueError("export_for_cpp currently supports 1-site rows only")
    from decimal import Decimal
    N = int(cert["N"])
    UNIT = int(cert["UNIT"])
    P = int(Decimal(str(cert["p"])) * Decimal(N))
    S = int(Decimal(str(cert["s"])) * Decimal(N))
    bsign = 1 if cert["bound"] == "lower" else -1
    tpls = [tuple(sorted(tuple(int(c) for c in x) for x in t)) for t in cert["templates"]]
    tidx = {t: i for i, t in enumerate(tpls)}
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import kagome_ops as ko

    with open(out_txt, "w", encoding="utf-8") as out:
        out.write(f"{bsign} {P} {S} {N} {UNIT}\n")
        out.write(f"{len(tpls)}\n")
        for t in tpls:
            out.write(f"{len(t)}")
            for x in t:
                out.write(f" {x[0]} {x[1]} {x[2]}")
            out.write("\n")
        rows = cert["rows"]
        out.write(f"{len(rows)}\n")
        # Cache first valid deletion site v per (p_t, c_t)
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


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_exp = sub.add_parser("export-cpp")
    p_exp.add_argument("cert", type=Path)
    p_exp.add_argument("out_txt", type=Path)
    args = ap.parse_args()
    if args.cmd == "export-cpp":
        export_for_cpp(args.cert, args.out_txt)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
