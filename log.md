# Work Log — PC-6647

1. **Duplicate check & problem inspection (`2026-12-25`):**
   - Verified no existing open, closed, or accepted `PC-6647` submission on `OpenRSI-Foundation/physics-commons`.
   - Inspected `problem.json`, `README.md`, `solve.cpp` (SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`, byte-identical to shared `fam00` solver audited in `PC-10640` `#7319`, `PC-7947` `#7332`, `PC-12231` `#7333`, `PC-11217` `#7342`, `PC-6740` `#7347`), and all four archived shards (`512` runs, `16` `(case, n)` groups).
   - Verified all cited literature directly via arXiv abstract pages and DOI links (`2201.07757`, `2010.00699`, `2504.07136`, `astro-ph/0312046`, `astro-ph/0702291`, `1706.07139`, `1612.07604`, `1612.07266`, `2210.10736`).

2. **Forensic audit of the 512-run archive:**
   - Confirmed `512/512` completed (`failed = 0`, `not_reached = 0`, `max_div = 1.426e-15`, `max|budget_error| = 3.290e-3`, `max_rel = 1.578e-3`).
   - Found all four weak-seed cases (`c0–c3`) remain non-stationary in `t = 25–35` (`+3.6σ` to `+20.1σ`), explaining `c0`'s apparent `Eb_bin/dOhm = 1.0459` interval-lag ratio (`0.995 × exp(γΔt)γΔt/(exp(γΔt)−1) = 1.0474`).
   - Segregated all `16` groups by `k_max/k_ηb`: `1` resolved (`c4_n96`: `1.292`), `1` marginal (`c0_n96`: `1.187`), `14` under-resolved (`0.336–0.967`). Identified spurious `ε_u/ε_b` jump (`1.114 -> 1.561` at `n = 96`, `2.272` at `n = 72`) caused by resistive-cutoff choking (`dOhm/dt` jumps `+26.49%` from `n = 72 -> 96` in `c7`).
   - Computed exact `N_shell(k)` and `⟨k^2⟩/k^2` for `round(|k|)` binning, normalized `M_corr(k)`, and ran exact 3×3 quadratic curvature fits showing `SSE_q/SSE_l = 0.003–0.049` across all strong-seed `c4–c7, n = 96` windows (refuting power-law plateaus).

3. **Solver fix & differential verification (`data/solve_fixed.cpp.gz`):**
   - Adapted the verified 3rd-order Williamson RK3 dissipative-integral architecture from `PC-11217` to full 3D incompressible viscoresistive MHD, adding exact unbinned Parseval viscous/Ohmic/drag dissipations, real-space `ν⟨|ω|^2⟩` and `η⟨|J|^2⟩` cross-checks, post-step simultaneous `Tu_k`/`TL_k`/`Tb_k` transfers, strict `<` low-`k` cutoff alignment, and Schekochihin et al. (2004) folded-sheet geometry and current-sheet intermittency diagnostics.
   - Passed built-in `selftest`: ideal MHD `O(dt^3)` ratio `7.988970`, deterministic `Pm = 2` FE ratio `1.998395` vs. RK3 ratio `7.999428` (`2,240.73×` gain at `dt = 0.005`, `traj_dE = 0`), forced `n = 24` gain `40.35×` (`dEk = dEb = 0`).
   - Verified parity vs. original `solve.cpp` at `n = 24` (`46.44×` gain, `max|dEk| = 3.93e-10`) and archived `n = 72` shards (`c4–c7, t = 2.50`: `dEk <= 4.30e-10`, gains `10.87×–47.81×`).
   - Ran deterministic (`Pm = 8, n = 48`) and forced (`Pm = 1, 8, n = 48, T = 8.0`) `dt`-halving checks, discovering the `−O(dt^3)` intrinsic RK3 wave/advection damping residual (`7.5822×` at `Pm = 1`, `7.8031×` at `Pm = 8`; `5.14×–5.29×` larger at under-resolved `Pm = 8`) that partially cancels the `+O(dt)` forward-Euler over-integration bias in `solve.cpp`.

4. **DNS-resolved `n = 96` and matched `n = 72` geometry runs:**
   - Initial 32-run `n = 96` (`T = 20`) debug batch hit the 28-minute wall limit before flushing; patched per-run incremental JSON flushing into `solve_fixed.cpp`, cancelled the queued retry when user-queue slots were occupied, and executed targeted 8-run local batches (`OMP_NUM_THREADS=8`): `local_n72.json.gz` (`7m0s`) and `resolved_n96.json.gz` (`16m06s`).
   - Verified all 16 fixed runs achieve `max_parseval_u = 0.0`, `max_parseval_b = 0.0`, `max_vec_id = 8.593e-16`, `max_nl_err = 1.326e-15`, `max_div_u = 7.159e-16`, `max_div_b = 1.594e-16`, `max_herm = 1.144e-16`.
   - Documented complete fold-geometry trend reversal between DNS-resolved `r96_pm1–pm8` (`k_{B×J}/k_∥ = 3.768 -> 5.358`, `kurt_J = 3.493 -> 3.894`) and under-resolved `orig72_c5–c7` (`3.339 -> 2.422`, `2.655 -> 2.095`), plus universal diffusive roll-off collapse across `r96_pm1–pm8`.

5. **Packaging & deterministic verification:**
   - Generated `summary.json` and `data/manifest.json` (`16` files).
   - Built pure Python 3 stdlib `verify.py` + `verify.sh` (`PYTHONDONTWRITEBYTECODE=1 python3 -B`).
   - Confirmed byte-identical `check_output.txt` across 2 consecutive runs, `8/8` fail-closed tamper tests passed, `PYC_COUNT=0`, and zero sensitive-token/path leaks across plain and decompressed `.gz` files.
