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

4. **Single-realization `n = 96` and matched `n = 72` geometry runs (relabeled pre-saturation in Rev. 1):**
   - Initial 32-run `n = 96` (`T = 20`) debug batch hit the 28-minute wall limit before flushing; patched per-run incremental JSON flushing into `solve_fixed.cpp`, cancelled the queued retry when user-queue slots were occupied, and executed targeted 8-run local batches (`OMP_NUM_THREADS=8`): `local_n72.json.gz` (`7m0s`) and `resolved_n96.json.gz` (`16m06s`).
   - Verified all 16 fixed runs achieve `max_parseval_u = 0.0`, `max_parseval_b = 0.0`, `max_vec_id = 8.593e-16`, `max_nl_err = 1.326e-15`, `max_div_u = 7.159e-16`, `max_div_b = 1.594e-16`, `max_herm = 1.144e-16`.
   - Documented fold-geometry contrast between `r96_pm1–pm8` (`k_{B×J}/k_∥ = 3.768 -> 5.358`, `kurt_J = 3.493 -> 3.894`) and fixed-`ν = 0.008` `orig72_c5–c7` (`3.339 -> 2.422`, `2.655 -> 2.095`), plus diffusive roll-off collapse across `r96_pm1–pm8`.

5. **Packaging & deterministic verification:**
   - Generated `summary.json` and `data/manifest.json` (`16` files).
   - Built pure Python 3 stdlib `verify.py` + `verify.sh` (`PYTHONDONTWRITEBYTECODE=1 python3 -B`).
   - Confirmed byte-identical `check_output.txt` across 2 consecutive runs, `8/8` fail-closed tamper tests passed, `PYC_COUNT=0`, and zero sensitive-token/path leaks across plain and decompressed `.gz` files.

6. **Revision 1 (`2026-12-25`, addressing reviewer comment `8068216493` on `#7391`):**
   - **Pre-saturation labeling & per-sample tabulation:** Relabeled `r96_pm1–pm8` throughout as **pre-saturation / non-steady** (`ΔE_b` from `t = 8 -> 12`: `−10.57%` [`Pm = 1`], `+21.59%` [`Pm = 2`], `+21.54%` [`Pm = 4`], `+16.07%` [`Pm = 8`]; also noted `r96_pm2_r0` at `t = 8` has `k_max/k_ηb = 1.172 < 1.20`). Added full per-sample tables (`t = 2..12` for `E_k, E_b, E_b/E_k`; `t = 8, 10, 12` for all resolution, Reynolds/Lundquist, geometry, kurtosis, and `>3 J_rms` diagnostics) to `proof.md` Sec. 5.2 and `summary.json`.
   - **Matched `n = 72` runs & narrowed inversion claim:** Added `r72_pm1_r0`, `r72_pm2_r0`, `r72_pm4_r0` (`local_n72.json.gz`) and `r72_pm8_32`, `r72_pm4_r1`, `r72_pm8_r0` (`resolved_n96.json.gz` / `local_n72.json.gz`) to `proof.md` Sec. 5.1. Because the four matched `k_max/k_ηb = 0.906–0.923` runs still show rising fold aspect ratios (`3.342 -> 3.786 -> 4.138 -> 4.418`), narrowed the inversion statement strictly to the fixed-`ν = 0.008`, higher-`Rm_f` (`102.7–369.9`), severely under-resolved (`k_max/k_ηb = 0.690–0.331`) `orig72_c5_r0–c7_r0` series.
   - **Reframed `n = 96` as single-realization, non-grid-converged estimates:** Updated repo/issue framing, added common-time `t = 10, 12` comparison (`+13.75%` to `+24.07%` higher at `n = 96` vs matched `n = 72`), documented `Pm = 4 -> 8` step (`+0.173` at `t = 10, 12`; `+0.238` at `t = 8, 10, 12`) vs `n = 72` `Pm = 4` copy scatter (`+0.179` over `t = 10, 12, 14`, `+0.299` at `t = 12`, `+0.300` at `t = 14`), and explicitly flagged non-monotonic `>3 J_rms` (`8.18%, 8.77%, 8.60%, 10.41%`), `>4 J_rms`, `>5 J_rms`, and `kurt_B`. Also updated the viscous/Ohmic shell-undercount sentence in `proof.md` Sec. 4 to exact `r96_pm1–pm8` `t = 8–12` values (`3.1%–7.8%` viscous, `0.55%–0.62%` Ohmic).
   - **Verifier & manifest updates:** Added `r96_timeseries_and_convergence` to `summary.json` (raw `data/` files untouched; `data/manifest.json` unchanged), extended `verify.py` with `check_revision_1` and two tamper tests (`T9_r96_eb_change`, `T10_common_t10_12_ratio` -> `10/10`), regenerated `check_output.txt` (byte-identical ×2), and rebuilt `manifest.json`.
