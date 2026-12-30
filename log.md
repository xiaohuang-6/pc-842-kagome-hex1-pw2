# Work log for PC-842

All heavy compute and verification ran on NERSC Perlmutter CPU (`-A m5446 -C cpu`).

1. **Literature & prior-submission audit:** Audited PC-842 static page, records, and GitHub issues `#89`, `#221`, `#528`, `#2304`, and `#2409` (`#1058` was no longer reachable on GitHub; credited via PC-842 catalog and `#2304`). Downloaded and visually inspected rendered PNGs (via Ghostscript `gs`) of primary PDFs outside `repo/`: Bollobás & Riordan (2010, `arXiv:1001.4674`, Corollary 2.3 p. 15 and Fig. 2.7 p. 16), Scullard & Jacobsen (2020, `arXiv:1910.12376`, Tables I–III), Wierman, Yu & Huang (2015, `doi:10.37236/5117`, p. 2 table and Tsallis disproof), Ziff & Gu (2009, `arXiv:0812.0181`, Table I and Eqs. 6–9), Scullard, Jacobsen & Ziff (2020, `arXiv:2009.01913`, p. 6), Riordan & Walters (2007, `arXiv:math/0702232`, Table I p. 7), and Elisov (2026, `arXiv:2610.31190`).
2. **Preliminary experiments & caught bugs:**
   - Verified `B_0 = 2T(p) - S(s)` gives `F(B_0, s) = 0` at `p = 0.524408765...` (matching Ziff & Gu Eq. 6), but on small 3-site sets `B_0 = T(p)` (martini) outperformed `alpha != 0` (`alpha = -0.5` gave `0.5240833` vs `0.5241973` on 12 templates).
   - **Caught bug #1 (multi-site deletion degree in `u`):** While writing `proof_notes.md`, caught that deleting $S$ with $n_A(S) \ge 2$ makes $R(u)$ polynomial of degree $n_A(S)$ in $u$, so endpoint checking at $u \in \{0, 1\}$ is insufficient; enforced `n_A(S) <= 1` in `verify_stdlib.py` and documented Bernstein-basis verification.
   - **Caught bug #2 (inactive parent columns in `_worker_multi_group`):** Fixed `verify_stdlib.py` so multi-site parent columns are marked active only if they have a reachable nonzero transition into $K$ (preventing false zero-slack rejections on dead columns).
   - **Caught bug #3 (`verify_exact.cpp` empty-column check & unused arrays):** Added `active_col` tracking (matching live-column LP conventions) and removed unused `T_arr`/`S_arr` under `-Werror`.
   - **Caught bug #4 (`hex_at` orientation in exploratory script):** `exp2` initially printed a 12-site disconnected-edge pair for `2-hex`; switching to `kagome_ops.hexagon` gave the true fused 10-site `2-hex` (`8` ports, `stab=2`, `14,329` states / `11,546` planar).
   - **Caught bug #5 (`verify_arb.py` `N = 10^7` squeeze scaling & runtime):** Replaced 40 full Arb bisection passes with float64 bisection followed by full-column 80-dps Arb re-certification, and fixed `q_mul = q_den // N` (was hardcoded `100` for $N=10^6$).
   - **Caught bug #6 (`shared_mi` sizing):** Downsized `35c/64G` and `18c/32G` requests to `8c/12G`, `1c/6G`, and `4c/8G` (peak solver RAM `< 4 GB`), enabling fast backfill and packing into `dbgPackH`.
   - **Caught bug #7 (initial `beta` on shifted `p`):** Warm-starting `upper p = 0.5245915` straight at `beta = 1e8` stalled at `-3.385e-6`; restarting from `beta = 3e6..1e9` shot immediately to `+2.018e-6` (`0.5245915`) and `+1.775e-6` (`0.5245912`).
3. **Production runs & verification (all exit code `0`):**
   - `64171749` (`pc842-exp1`, `dbgPackB`/`64173461`, `RC=124` in `TEST 3` after emitting `TEST 1`): confirmed 12-template baseline `0.5241973` / `0.5247764` and `PW K=2` (`0.5241996` / `0.5247740`), `PW K=3` (`0.5242000` / `0.5247732`).
   - `64172014` (`pc842-exp2`, `dbgPackB`/`64173461`, `RC=0`): `all6+hex+1` hit `+3.670e-6` at `lower p = 0.524251` in 80s (16 threads).
   - `64173941` (`pc842-exp3`, `dbgPackD`/`64174599`, `RC=0`): `all6` control stayed negative (`-1.350e-5` at `0.524251`, `-1.568e-5` at `0.524591`); cataloged `2-hex` (`14,329`), `3-hex-floret` (`29,755`), and `7-site` `stab=3` trees `idx=27,47` (`58,638` each).
   - `64174329` (`pc842-exp4`, `dbgPackD`/`64174599`, `RC=0`): lifted `lower 0.524251` to `+3.889e-6` and `upper 0.524591` to `-9.668e-7`.
   - `64183721` (`pc842-fin`, `dbgPackF`/`64184260`): certified `certificates/lower.json.gz` (`p_c > 0.524251`, Arb80-squeezed `0.52425102`, `8.47s` stdlib, `6,258,350` dual-rule transitions, `min_slack = 3.8888993269e-6`).
   - `64185242` (`pc842-up`, `dbgPackG`/`64186634`): pushed `upper 0.5245910` (`PW K=3`) to `-3.005e-7`.
   - `64190730` (`pc842-w8s`, `dbgPackH`/`64190799`, `RC=0`): certified `certificates/upper.json.gz` (`PW K=2`, `p_c < 0.5245912`, Arb80-squeezed `0.52459119`, `21.44s` stdlib, `12,516,700` dual-rule transitions, `min_slack = 1.7752355034e-6`).
   - `64190733` (`pc842-cpp`, `dbgPackH`/`64190799`, `RC=0`): ISO C++17 signed `BigInt` verified `lower seg 0` (`3.8888993269e-6`), `upper seg 0` (`1.7752355034e-6`), and `upper seg 1` (`1.7789479956e-6`).
   - `64190734` (`pc842-tamper`, `dbgPackH`/`64190799`, `RC=0`): `50/50` adversarial tamper tests passed.
4. **Open scope:** Exact $p_c$ remains open; larger templates (`hex+2`, `2-hex`, `3-hex-floret`, `7-site` trees `idx=27,47`) and $K \ge 3$ segments were not pushed to certification here and remain promising directions for further narrowing.
