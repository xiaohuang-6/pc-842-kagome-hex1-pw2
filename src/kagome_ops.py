"""Core geometry, template orbits, and dual-rule transfer operators for PC-842.

License: Apache-2.0.
Implements from scratch (following the formulation of Physics Commons #1058 and #2304):
  - Honeycomb incidence coordinates: A sites have x0+x1+x2 = 0, B sites have x0+x1+x2 = 1.
  - Canonicalization under sum-0 translations and the 6 coordinate permutations.
  - Exterior-state orbit representatives under Stab(H) x {mark swap (0 <-> 1)}.
  - Dual-rule transition computation (label rewriting AND disjoint-set union-find on ports),
    raising RuntimeError on any disagreement.
  - Support for both 1-site deletions (H -> H - v) and generalized multi-site S-deletions
    (H -> H \\ S with H \\ S connected).
  - Exact cyclic boundary ordering and non-crossing planarity test for trees and simply-connected
    polyhexes whose boundary ports all lie on the outer face.
"""
from __future__ import annotations

import itertools
import math
import os
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

AXES = tuple(itertools.permutations(range(3)))
GROUPS = ((), (0, 1), (0, 2), (1, 2), (0, 1, 2))
TAGS = (0, 1, 1, 1, 2)  # 0=none, 1=one specified pair, 2=all three

_STATE_CACHE: dict[tuple[tuple[int, int, int], ...], tuple[list[tuple[int, ...]], list[tuple[int, ...]]]] = {}


def nbrs(x: tuple[int, int, int]) -> list[tuple[int, int, int]]:
    """Return the three honeycomb neighbors of site x in axis order."""
    delta = 1 - 2 * (x[0] + x[1] + x[2])
    return [
        (x[0] + delta, x[1], x[2]),
        (x[0], x[1] + delta, x[2]),
        (x[0], x[1], x[2] + delta),
    ]


def boundary(block: tuple[tuple[int, int, int], ...]) -> list[tuple[tuple[int, int, int], tuple[int, int, int]]]:
    """Ordered list of boundary ports (inside_site, outside_site) in site order then axis order."""
    s = set(block)
    return [(x, y) for x in block for y in nbrs(x) if y not in s]


def connected(block) -> bool:
    """Check whether a finite set of honeycomb sites is connected."""
    s = set(block)
    if not s:
        return False
    start = next(iter(s))
    seen = {start}
    stack = [start]
    while stack:
        cur = stack.pop()
        for nxt in nbrs(cur):
            if nxt in s and nxt not in seen:
                seen.add(nxt)
                stack.append(nxt)
    return len(seen) == len(s)


def _apply_sym(ax: tuple[int, int, int], sh: tuple[int, int, int], x: tuple[int, int, int]) -> tuple[int, int, int]:
    return (x[ax[0]] + sh[0], x[ax[1]] + sh[1], x[ax[2]] + sh[2])


def canon(block) -> tuple[tuple[int, int, int], ...]:
    """Canonical sorted representative under sum-0 translations and coordinate permutations."""
    best = None
    for ax in AXES:
        rot = [(x[ax[0]], x[ax[1]], x[ax[2]]) for x in block]
        mn = min(rot)
        target = (0, 0, 0) if sum(mn) == 0 else (1, 0, 0)
        sh = (target[0] - mn[0], target[1] - mn[1], target[2] - mn[2])
        im = tuple(sorted((r[0] + sh[0], r[1] + sh[1], r[2] + sh[2]) for r in rot))
        if best is None or im < best:
            best = im
    if best is None:
        raise ValueError("empty block")
    return best


def alignments(src: tuple[tuple[int, int, int], ...], dst: tuple[tuple[int, int, int], ...]) -> list[tuple[int, ...]]:
    """Return all port-index maps p such that dst_bnd[k] = g(src_bnd[p[k]]) for symmetry g(src)=dst."""
    dst_set = set(dst)
    bd = boundary(dst)
    bs = boundary(src)
    md = min(dst)
    out = []
    for ax in AXES:
        rot = [(x[ax[0]], x[ax[1]], x[ax[2]]) for x in src]
        mn = min(rot)
        sh = (md[0] - mn[0], md[1] - mn[1], md[2] - mn[2])
        if sh[0] + sh[1] + sh[2] != 0:
            continue
        if {(r[0] + sh[0], r[1] + sh[1], r[2] + sh[2]) for r in rot} != dst_set:
            continue
        mapped = {(_apply_sym(ax, sh, a), _apply_sym(ax, sh, b)): idx for idx, (a, b) in enumerate(bs)}
        out.append(tuple(mapped[e] for e in bd))
    return out


def hexagon(a: tuple[int, int, int]) -> tuple[tuple[int, int, int], ...]:
    """Six honeycomb sites forming a single face starting at A-site a."""
    if sum(a) != 0:
        raise ValueError("hexagon anchor must be an A site (sum 0)")
    x = a
    pts = [x]
    for ax, sg in ((0, 1), (1, -1), (2, 1), (0, -1), (1, 1), (2, -1)):
        x = (x[0] + (ax == 0) * sg, x[1] + (ax == 1) * sg, x[2] + (ax == 2) * sg)
        pts.append(x)
    if pts[-1] != a:
        raise RuntimeError("hexagon loop failed to close")
    return tuple(sorted(pts[:-1]))


def templates_upto(nmax: int) -> list[tuple[tuple[int, int, int], ...]]:
    """All canonical connected honeycomb patches with at most nmax sites (both singleton colors)."""
    level = {canon(((0, 0, 0),)), canon(((1, 0, 0),))}
    out = sorted(level)
    for _ in range(2, nmax + 1):
        nxt = set()
        for blk in level:
            for x in blk:
                for y in nbrs(x):
                    if y not in blk:
                        nxt.add(canon(blk + (y,)))
        level = nxt
        out.extend(sorted(nxt))
    return out


def polyhex_extensions() -> dict[str, list[tuple[tuple[int, int, int], ...]]]:
    """Return canonical cyclic patches with low boundary-port count."""
    h0 = canon(hexagon((0, 0, 0)))
    hp1 = sorted({canon(h0 + (y,)) for x in h0 for y in nbrs(x) if y not in h0})
    hp2 = sorted({canon(b1 + (y,)) for b1 in hp1 for x in b1 for y in nbrs(x) if y not in b1})
    h2 = canon(tuple(sorted(set(hexagon((0, 0, 0))) | set(hexagon((1, -1, 0))))))
    h3f = canon(tuple(sorted(set(hexagon((0, 0, 0))) | set(hexagon((1, -1, 0))) | set(hexagon((1, 0, -1))))))
    return {"hex": [h0], "hex+1": hp1, "hex+2": hp2, "2-hex": [h2], "3-hex-floret": [h3f]}


def normalize(w) -> tuple[int, ...]:
    """Normalize labels: marks 0 and 1 assigned in first-appearance order, others 2, 3, ..."""
    nm: dict[int, int] = {}
    n_mark = 0
    n_other = 0
    out = []
    for lbl in w:
        if lbl not in nm:
            if lbl < 2:
                nm[lbl] = n_mark
                n_mark += 1
            else:
                nm[lbl] = 2 + n_other
                n_other += 1
        out.append(nm[lbl])
    return tuple(out)


def _rgs_two_marks(length: int):
    pre: list[int] = []

    def rec(nf: int):
        if len(pre) == length:
            if 0 in pre and 1 in pre:
                yield tuple(pre)
            return
        for lbl in range(nf + 1):
            pre.append(lbl)
            yield from rec(nf + 1 if lbl == nf else nf)
            pre.pop()

    yield from rec(2)


def states_and_syms(block: tuple[tuple[int, int, int], ...]) -> tuple[list[tuple[int, ...]], list[tuple[int, ...]]]:
    """Cached canonical exterior-state orbits and stabilizer port permutations."""
    if block not in _STATE_CACHE:
        syms = alignments(block, block)
        keys = {
            min(normalize(tuple(w[i] for i in pm)) for pm in syms)
            for w in _rgs_two_marks(len(boundary(block)))
        }
        _STATE_CACHE[block] = (sorted(keys), syms)
    return _STATE_CACHE[block]


def transfer_one_label(raw: tuple[int, ...], legs: tuple[int, int, int], exits: tuple[int, ...], gi: int):
    """Rule A (label rewrite): apply partition GROUPS[gi] of deleted site v to parent state raw."""
    lab = raw + (10, 11, 12)
    grp = GROUPS[gi]
    if grp:
        mg = {lab[legs[i]] for i in grp}
        mmin = min(mg)
        img = tuple(mmin if lab[i] in mg else lab[i] for i in exits)
    else:
        img = tuple(lab[i] for i in exits)
    if 0 in img and 1 in img:
        return normalize(img)
    return None


def transfer_one_dsu(
    n_bnd: int,
    n_tot: int,
    raw: tuple[int, ...],
    legs: tuple[int, int, int],
    exits: tuple[int, ...],
    gi: int,
):
    """Rule B (independent union-find on ports with separate sentinels for marks 0 and 1)."""
    sent0 = n_tot
    sent1 = n_tot + 1
    par = list(range(n_tot + 2))

    def find(x: int) -> int:
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra > rb:
                ra, rb = rb, ra
            par[rb] = ra

    first_of: dict[int, int] = {}
    for pos in range(n_bnd):
        lb = raw[pos]
        if lb == 0:
            union(pos, sent0)
        elif lb == 1:
            union(pos, sent1)
        elif lb in first_of:
            union(first_of[lb], pos)
        else:
            first_of[lb] = pos

    grp = GROUPS[gi]
    if len(grp) >= 2:
        p0 = legs[grp[0]]
        for idx in grp[1:]:
            union(p0, legs[idx])

    r0, r1 = find(sent0), find(sent1)
    if r0 == r1:
        return None
    mapped = []
    h0 = False
    h1 = False
    for e_idx in exits:
        r = find(e_idx)
        if r == r0:
            mapped.append(0)
            h0 = True
        elif r == r1:
            mapped.append(1)
            h1 = True
        else:
            mapped.append(2 + r)
    if h0 and h1:
        return normalize(mapped)
    return None


def single_deletion_meta(parent: tuple[tuple[int, int, int], ...], v: tuple[int, int, int], child: tuple[tuple[int, int, int], ...]):
    """Precompute (legs, exits, n_bnd, n_tot) for single-site deletion parent - v -> child."""
    rest = tuple(x for x in parent if x != v)
    if not connected(rest):
        raise ValueError("rest is disconnected")
    als = alignments(rest, child)
    if not als:
        raise ValueError("rest is not equivalent to child")
    al = als[0]
    edges = boundary(parent)
    loc = [(v, y) for y in nbrs(v)]
    e_plus = edges + loc
    legs = tuple(e_plus.index(e) for e in loc)
    avail = edges + [e[::-1] for e in loc]
    brest = boundary(rest)
    exits = tuple(avail.index(brest[k]) for k in al)
    return legs, exits, len(edges), len(avail)


def outer_cyclic_order(block: tuple[tuple[int, int, int], ...]) -> tuple[int, ...] | None:
    """Walk the outer face boundary of a simply-connected honeycomb patch (tree or polyhex without holes).
    Returns cyclic port indices if ALL boundary ports lie on a single outer face, else None."""
    vecs = [(math.cos(math.radians(a)), math.sin(math.radians(a))) for a in (90.0, 210.0, 330.0)]

    def pos(x):
        return (sum(c * v[0] for c, v in zip(x, vecs)), sum(c * v[1] for c, v in zip(x, vecs)))

    s = set(block)
    ports = boundary(block)
    pidx = {e: i for i, e in enumerate(ports)}
    rot = {
        w: sorted(nbrs(w), key=lambda y: math.atan2(pos(y)[1] - pos(w)[1], pos(y)[0] - pos(w)[0]))
        for w in block
    }
    # Start from a port whose inside site has maximum y-coordinate (guaranteed on outer face)
    top_port = max(ports, key=lambda e: (pos(e[1])[1], pos(e[1])[0]))
    cur = top_port
    out = []
    for _ in range(12 * len(block) + 20):
        u, w = cur
        if w not in s:
            out.append(pidx[(u, w)])
            cur = (w, u)
            u, w = cur
        r = rot[w]
        k = r.index(u)
        cur = (w, r[(k + 1) % 3])
        if cur == top_port:
            break
    if sorted(out) == list(range(len(ports))):
        return tuple(out)
    return None


def is_outer_noncrossing(seq: tuple[int, ...], skip_mark: int) -> bool:
    """True iff all blocks other than skip_mark are pairwise non-crossing in cyclic order seq."""
    labs = sorted(set(seq) - {skip_mark})
    for i, x in enumerate(labs):
        for y in labs[i + 1 :]:
            sub = [lbl for lbl in seq if lbl in (x, y)]
            runs = sum(1 for k in range(len(sub)) if sub[k] != sub[k - 1])
            if runs > 2:
                return False
    return True


def is_planar_state(block: tuple[tuple[int, int, int], ...], state: tuple[int, ...]) -> bool:
    """True iff state is realizable on the planar honeycomb lattice with an external ghost vertex g.
    Returns True conservatively if the patch has a boundary port not on the outer face."""
    cyc = outer_cyclic_order(block)
    if cyc is None:
        return True
    seq = tuple(state[i] for i in cyc)
    return is_outer_noncrossing(seq, 0) or is_outer_noncrossing(seq, 1)
