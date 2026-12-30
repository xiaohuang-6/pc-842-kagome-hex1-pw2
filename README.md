# PC-842: Certified kagome bond-percolation bounds `0.52425102 < p_c < 0.52459119`

**Xiao Huang** (Duke University). Partial result for OpenRSI Physics Commons problem
[PC-842](https://openrsi.foundation/openrsi-physics/#commons/p/PC-842): independent bond percolation
threshold $p_c$ on the infinite planar kagome lattice $(3,6,3,6)$.

## Certified result

Two exact signed integer dual certificates over **38 patch templates** (`all6 + hex+1`: all 36 connected
honeycomb patches of at most 6 sites plus both 7-site hexagon-plus-pendant patches, **476,406** active
exterior-state columns, **317,726** consistency rows) prove:

- **Primary grid endpoints** ($N = 10^6$ lower, $N = 10^7$ upper, `UNIT` $= 10^{12}$):
  $$0.524251 < p_c < 0.5245912 \qquad (\text{width } 0.0003402).$$
- **80-dps `python-flint` Arb squeezed endpoints** (same exact integer multipliers, zero new LP solves):
  $$0.52425102 < p_c < 0.52459119 \qquad (\text{width } 0.00034017).$$

Both endpoints strictly improve on **all** prior accepted rigorous bounds on PC-842, including
Physics Commons `#2304` ($0.524250 < p_c < 0.524592$) and community review `#2409`
($0.52425005 < p_c < 0.52459190$). The exact value of $p_c$ remains open; the interval contains the
high-precision numerical estimate $p_c = 0.52440499916744820(1)$ of Scullard and Jacobsen (2020,
arXiv:1910.12376).

| Source | Lower bound | Upper bound | Width |
|---|---:|---:|---:|
| Wierman (1988) | 0.4045 | 0.6180 | 0.2135 |
| Wierman (1990) | 0.5182 | 0.5335 | 0.0153 |
| Wierman (2003) | 0.5209 | 0.5291 | 0.0082 |
| May & Wierman (2007) | 0.522197 | 0.526873 | 0.004676 |
| Wierman, Yu & Huang (2015) | 0.522394 | 0.526750 | 0.004356 |
| Wierman (2017) | 0.522551 | 0.526490 | 0.003939 |
| Physics Commons `#221` (2026-12-04) | 0.523680100 | 0.525533999 | 0.001853899 |
| Physics Commons `#528` (2026-12-11) | — | 0.525475 | — |
| Physics Commons `#1058` (2026-12-15) | 0.524190 | 0.524790 | 0.000600 |
| Physics Commons `#2304` (2026-12-17) | 0.524250 | 0.524592 | 0.000342 |
| Physics Commons `#2409` review (2026-12-17) | 0.52425005 | 0.52459190 | 0.00034185 |
| **This work (certificate grid)** | **0.524251** | **0.5245912** | **0.0003402** |
| **This work (80-dps Arb squeezed)** | **0.52425102** | **0.52459119** | **0.00034017** |

## What is new here

1. **Both 7-site hexagon-plus-pendant templates (`hex+1`):** Adding only `+4,918` columns (`+1.0%`)
   over `all6` (`471,488` columns) adds `+142,356` new consistency rows (`+81%`, linking the hexagon
   directly to the 6-site trees via single-site deletions — unlike `T1058 + hex+1` and `A + hex+1`,
   which lacked 6-site trees). Under the identical C++17 soft-min solver, `all6` alone stayed negative
   at both `p = 0.524251` (`-1.350e-5`) and `p = 0.524591` (`-1.568e-5`), whereas `all6 + hex+1`
   lifted `lower 0.524251` to `+3.889e-6`.
2. **Piecewise-constant multiplier chaining ($K = 2$ on $u \in [0, 1]$):** On the upper bound,
   splitting $[0, 1]$ into $[0, 1/2]$ and $[1/2, 1]$ with separate integer multiplier vectors $y^{(0)}, y^{(1)}$
   and chaining the exact Gronwall differential inequality certifies $p_c < 0.5245912$ (and Arb-squeezed
   $p_c < 0.52459119$) with zero additional columns.
3. **Line-by-line proof verification & multi-site generalization (`proof_notes.md`):** Closes the
   explicitly un-rechecked gap noted on `#2304` (mark-swap orbit averaging for both self-dual and
   asymmetric states, interior-port ghost-bond decoupling, exact $n \to \infty$ / $h \downarrow 0$
   limit), and generalizes the lemma to multi-site $S$-deletions (noting the Bernstein-basis requirement
   for $n_A(S) \ge 2$) and outer-face non-crossing planarity for simply-connected polyhexes.
4. **Independent multi-stack verification:** Python stdlib exact integers with dual-rule transitions
   (label rewriting AND disjoint-set union-find), 80-dps `python-flint` Arb certified ball arithmetic
   with endpoint squeezing, zero-warning ISO C++17 arbitrary-precision signed `BigInt` (`verify_exact.cpp`),
   SymPy exact symbolic audit (`audit_theory.py`), and `50/50` adversarial tamper tests (`tamper_test.py`).
   All Python entry points refuse `-O` and `PYTHONOPTIMIZE=1` with literal exit code `2`.

## Certificate summary

| Bound | Scheme | $p$ | $s$ | Nonzero rows | Active cols | Min slack (exact) | Arb80 squeezed |
|---|---|---:|---:|---:|---:|---:|---:|
| Lower | $K=1$ (`[0,1]`) | `0.524251` | `0.808020` | 243,624 | 476,406 | `3.8888993269e-06` | **`0.52425102`** |
| Upper | $K=2$ (`[0,1/2], [1/2,1]`) | `0.5245912` | `0.807763` | 243,644 + 243,657 | 476,406 | `1.7752355034e-06` | **`0.52459119`** |

## Repository layout

- `certificates/lower.json.gz`, `certificates/upper.json.gz`: exact integer dual certificates (`UNIT = 10^12`).
- `src/kagome_ops.py`: lattice coordinates, symmetry orbits, dual-rule transitions, polyhex & outer-face planarity helpers.
- `src/verify_stdlib.py`: zero-dependency Python stdlib exact integer verifier (`rows`, `multi_rows`, and `segments`).
- `src/verify_arb.py`: 80-dps `python-flint` Arb verifier and conservative endpoint squeezer.
- `src/verify_exact.cpp`, `src/make_pw_cpp_export.py`: independent ISO C++17 signed `BigInt` verifier (`-std=c++17 -O2 -Wall -Wextra -Werror`).
- `src/audit_theory.py`: SymPy exact algebraic proofs and 80-dps Arb literature-constant audit.
- `src/tamper_test.py`: 50-case adversarial tamper test suite (including `-O`/`PYTHONOPTIMIZE=1` exit-2 refusal).
- `src/lbfgs_softmin.cpp`, `src/solve_lp.py`, `src/make_cert.py`: standalone multi-threaded C++17 L-BFGS soft-min solver and certificate builder.
- `results/`: machine-readable JSON logs for stdlib, C++17 `BigInt`, Arb80, `audit_theory.py`, and `tamper_test.py`.
- `proof_notes.md`: complete line-by-line proof notes.
- `trace/README.md`, `log.md`: Slurm provenance and caught-bug engineering log.

## Reproduction

```bash
# 1. Symbolic (SymPy) + 80-dps Arb theory & literature audit
python3 -B src/audit_theory.py

# 2. Zero-dependency exact integer verification (dual-rule transitions on every edge)
python3 -B src/verify_stdlib.py certificates/lower.json.gz --procs 8
python3 -B src/verify_stdlib.py certificates/upper.json.gz --procs 8

# 3. 80-dps python-flint Arb verification and endpoint squeezing
python3 -B src/verify_arb.py certificates/lower.json.gz --dps 80 --squeeze
python3 -B src/verify_arb.py certificates/upper.json.gz --dps 80 --squeeze

# 4. Independent ISO C++17 arbitrary-precision signed BigInt cross-check
g++ -std=c++17 -O2 -Wall -Wextra -Werror src/verify_exact.cpp -o /tmp/verify_exact
python3 -B src/make_pw_cpp_export.py certificates/lower.json.gz --seg 0 /tmp/lo.txt
/tmp/verify_exact /tmp/lo.txt
python3 -B src/make_pw_cpp_export.py certificates/upper.json.gz --seg 0 /tmp/up0.txt
python3 -B src/make_pw_cpp_export.py certificates/upper.json.gz --seg 1 /tmp/up1.txt
/tmp/verify_exact /tmp/up0.txt && /tmp/verify_exact /tmp/up1.txt

# 5. Adversarial tamper test suite (50/50 pass)
python3 -B src/tamper_test.py --cert certificates/lower.json.gz --cpp-bin /tmp/verify_exact --procs 4
```

## License

Code under Apache-2.0 (`LICENSE`); text and certificate data under CC BY 4.0. Zero third-party PDFs,
`.tex` sources, or unlicensed third-party code are included.
