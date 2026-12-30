# Trace provenance for PC-842

This directory summarizes the AI-assisted research and verification workflow used to produce
the certified kagome bond-percolation bounds and line-by-line proof notes in this repository.
Raw Slurm job logs, downloaded reference PDFs, and intermediate binary iterates remain outside
the public repository (zero redistributed PDFs, `.tex` sources, or unlicensed third-party code).

Key Slurm runs (NERSC Perlmutter CPU, account `m5446`):
- `64171749` (`pc842-exp1`, packed on `dbgPackB`/`64173461`, `RC=124` after `TEST 1` & `alpha=-0.5`): 12-template baseline reproduction (`0.5241973` / `0.5247764`) and piecewise-constant `y(u)` tests (`PW K=2`: `0.5241996` / `0.5247740`; `PW K=3`: `0.5242000` / `0.5247732`).
- `64172014` (`pc842-exp2`, packed on `dbgPackB`/`64173461`, `RC=0`): exact state counts for `all6` (`471,488`, tree-planar `383,843`), `hex+1` (`2,459` x 2), `hex+2` (`6` shapes); C++17 `lbfgs_softmin` on `all6+hex+1` reached `+3.669796e-06` at `lower p = 0.524251` in `80s` (16 threads).
- `64173941` (`pc842-exp3`, packed on `dbgPackD`/`64174599`, `RC=0`): exact counts for true `2-hex` (`10` sites, `8` ports, `14,329` states / `11,546` planar), `3-hex-floret` (`13` sites, `9` ports, `29,755` states / `20,104` planar), `7-site` `stab=3` trees `idx=27,47` (`58,638` states / `39,624` planar each); `all6` control stayed negative at `0.524251` (`-1.350e-05`) and `0.524591` (`-1.568e-05`).
- `64174329` (`pc842-exp4`, packed on `dbgPackD`/`64174599`, `RC=0`): `all6+hex+1` continuation lifted `lower 0.524251` to `+3.888900e-06` and `upper 0.524591` to `-9.667720e-07`.
- `64183721` (`pc842-fin`, packed on `dbgPackF`/`64184260`): generated and verified `certificates/lower.json.gz` (`p_c > 0.524251`, Arb80-squeezed `0.52425102`, `8.47s`, `6,258,350` dual-rule transitions).
- `64185242` (`pc842-up`, packed on `dbgPackG`/`64186634`): pushed `upper 0.5245910` (`PW K=3`) to `-3.005065e-07`.
- `64190730` (`pc842-w8s`, packed on `dbgPackH`/`64190799`, `RC=0`): generated and verified `certificates/upper.json.gz` (`PW K=2`, `p_c < 0.5245912`, Arb80-squeezed `0.52459119`, `21.44s`, `12,516,700` dual-rule transitions).
- `64190733` (`pc842-cpp`, packed on `dbgPackH`/`64190799`, `RC=0`): independent ISO C++17 signed `BigInt` verification of `lower seg 0` and `upper seg 0, 1`.
- `64190734` (`pc842-tamper`, packed on `dbgPackH`/`64190799`, `RC=0`): `50/50` adversarial tamper tests passed.
