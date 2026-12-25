# PC-6647: Magnetic Energy Spectrum Below the Tearing Scale of a Saturated Fluctuation Dynamo — Audit, RK3 Fix, and Pre-Saturation n=96 Folded-Sheet Estimates

**Submission type:** Partial / negative-control result (strictly scoped) for `PC-6647` (*Magnetic energy spectrum below the tearing scale of a saturated fluctuation dynamo*).

**Shared `fam00` lineage disclosure:** The original `data/solve.cpp.gz` (uncompressed SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is **byte-identical** to the shared `fam00` 3D pseudospectral turbulence solver audited in [`PC-10640` (#7319)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319), [`PC-7947` (#7332)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332), [`PC-12231` (#7333)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7333), [`PC-11217` (#7342)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7342), and [`PC-6740` (#7347)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7347). `data/solve_fixed.cpp.gz` reuses and adapts the verified 3rd-order Williamson RK3 dissipative-integral architecture from `PC-11217` to full 3D viscoresistive MHD with new folded-sheet geometry and current-sheet diagnostics.

## Scope Notice

This package does **not** solve the posed asymptotic tearing-mediated dynamo spectrum problem (`−19/9` vs. `−11/5` vs. intermediate aligned cascade). At `n <= 96`, `Re_f = 10.5–57.8`, `Rm_f = 53.6–369.9`, and measured folded-sheet Lundquist numbers `S_fold = 26.4–170.3` sit roughly two orders of magnitude below the nonlinear tearing regime (`Rm >= 10^4`, `Re >= 10^3`; [Galishnikova, Kunz & Schekochihin 2022](https://arxiv.org/abs/2201.07757)).

## Key Findings

1. **Solver audit, RK3 budget fix, and error-cancellation discovery (`data/solve_fixed.cpp.gz`):**
   - Core MHD discretization is exact (`herm_max <= 1.144e-16`, `div_u_max <= 7.159e-16`, `div_b_max <= 1.594e-16`, `|nl_energy_err| <= 1.326e-15`, `Parseval |eps_k − eps_x|/eps_k = 0.0`, `|B×J|^2+(B·J)^2 = B^2 J^2` to `<= 8.593e-16`).
   - Upgrading `vis`, `res`, and `fric` from forward Euler to matching 3rd-order Williamson RK3 achieves exact `O(dt^3)` convergence (`7.989×` ideal MHD, `7.999×` deterministic `Pm = 2` with `2,240.73×` gain at `dt = 0.005`, `7.986×` deterministic `Pm = 8` with `946.64×` gain at `dt = 0.003`), `46.44×` gain at forced `n = 24`, and `10.87×–47.81×` at `n = 72, t = 2.50`, leaving trajectories bit-identical.
   - **Fortuitous cancellation in `solve.cpp`:** Forced `dt`-halving (`n = 48, T = 8.0`) confirms an intrinsic `−O(dt^3)` Williamson RK3 wave/advection damping residual (`7.5822×` at `Pm = 1`, `7.8031×` at `Pm = 8`) that is `5.14×–5.29×` larger at under-resolved `Pm = 8`. At late time (`T = 14–35`), it partially cancels the `+O(dt)` forward-Euler dissipation overestimate, explaining why `c7_n96` shows mean `budget_error = +4.039e-6` vs. `+2.404e-3` in `c4_n96`.
   - **Binning & sign findings:** `round(|k|)` shell binning undercounts exact Parseval viscous dissipation by `2.2%–7.8%` (`0.92208` in `r96_pm8_r0`), and non-stationary `c0_n96` shows an apparent `Eb_bin/dOhm = 1.0459` interval-lag ratio matching `0.995 × exp(γΔt)γΔt/(exp(γΔt)−1) = 1.0474`. `Pi_below_forcing = −trueLow` measures nonlinear energy flux *leaving* `k < k_f − 0.6 = 1.9`.

2. **512-run archive audit (`orig_results_0..3.json.gz`, 16 `(case, n)` groups):**
   - `512/512` succeeded (`failed = 0`, `not_reached = 0`, `max_div = 1.426e-15`, `max|budget_error| = 3.290e-3`).
   - All four weak-seed cases (`c0–c3`) remain non-stationary in `t = 25–35` (`γ_late = +3.6σ` to `+20.1σ`).
   - By `k_max/k_ηb`: **`1` resolved** (`c4_n96`: `1.292`), **`1` marginal** (`c0_n96`: `1.187`), **`14` under-resolved** (`0.336–0.967`), with `11.2%–42.4%` of Ohmic dissipation in truncated corner modes `k > k_max` at `Pm = 2–8`. In `c7_n96`, `k^2 E_b(k)` peaks at `k = 31 = k_max`, and `ε_u/ε_b` rises from `Pm = 4` to `Pm = 8` on both grids (`1.114 -> 1.561` at `n = 96`, `1.432 -> 2.272` at `n = 72`; `dOhm/dt` jumps `+26.49%` from `n = 72 -> 96`). The `Pm = 8` value depends strongly on resolution and is not converged, and there is no resolved run at `ν = 0.008, Pm = 8`, so the cause of the rise is not established: Galishnikova, Kunz & Schekochihin ([arXiv:2201.07757](https://arxiv.org/abs/2201.07757), Sec. III.5) report `ε_K/ε_M` approximately proportional to `Pm^(1/3)` for `Pm <= 10` at low and moderate resolutions (separate from the large-`Rm` increase they attribute to tearing), so part of the rise may be physical.
   - After removing the `round(|k|)` lattice sawtooth (`N_shell/(4πk^2) = 0.8665–1.4324`), every window in `c4–c7, n = 96` exhibits overwhelming negative log-log curvature (`SSE_q/SSE_l = 0.003–0.049`) with zero power-law plateau.

3. **Pre-saturation, single-realization `n = 96` folded-sheet estimates (`r96_pm1–pm8`, mean `k_max/k_ηb = 1.209–1.256`; not grid-converged):**
   - **Pre-saturation caveat:** In `resolved_n96.json.gz` (`t ∈ [8, 12]`), magnetic energy `E_b` is **not** statistically steady: between `t = 8` and `t = 12`, `E_b` rises **`+21.59%` (`Pm = 2`)**, **`+21.54%` (`Pm = 4`)**, and **`+16.07%` (`Pm = 8`)**, and drops **`−10.57%` (`Pm = 1`)**; moreover, `r96_pm2_r0` is marginally below `1.20` at `t = 8` (`k_max/k_ηb = 1.172`, `tail_k2b = 0.0739`; mean `1.209`). Per-sample values at every sampled time (`t = 2..12`) are tabulated in `proof.md` Sec. 5 and `summary.json`.
   - At matched `k_ηb = 24.7–25.6`, all four `Pm = 1, 2, 4, 8` spectra collapse onto a single strongly curved diffusive roll-off (`k = [10,20]` slope `−2.46` to `−2.57`, `SSE_q/SSE_l = 0.014–0.020`).
   - **Single-realization, non-grid-converged geometry:** Over `t = 8–12`, `k_{B×J}/k_∥` gives `3.77 -> 4.53 -> 5.12 -> 5.36`, `k_J/k_∥` gives `6.61 -> 7.77 -> 8.66 -> 9.15`, `kurt_J` gives `3.49 -> 3.60 -> 3.62 -> 3.89`, and the `>3 J_rms` Ohmic fraction is **non-monotonic** in `Pm` (`8.18%, 8.77%, 8.60%, 10.41%`). Averaged over common times `t = 10` and `12`, `k_{B×J}/k_∥` is **`+13.8%` to `+24.1%` higher** at `n = 96` than in matched `n = 72` runs (`r72_pm1_r0`, `r72_pm2_r0`, `r72_pm4_r0`, `r72_pm8_32`), and the `Pm = 4 -> 8` step (`+0.173` at `t = 10, 12`; `+0.238` at `t = 8, 10, 12`) lies within the `n = 72` `Pm = 4` copy scatter (`r72_pm4_r1 − r72_pm4_r0 = +0.179` mean over `t = 10, 12, 14`, `+0.299` at `t = 12`, `+0.300` at `t = 14`).
   - **Narrowed inversion statement:** The matched `n = 72` runs (`k_max/k_ηb = 0.906–0.923`, already `< 1`) **still show a rising** fold-aspect ratio (`3.34 -> 3.79 -> 4.14 -> 4.42`). The inverted trend (`k_{B×J}/k_∥ = 3.34 -> 2.86 -> 2.42`, `kurt_J = 2.65 -> 2.10`, `>3 J_rms = 3.55% -> 0.97%`) is observed **only** in the fixed-`ν = 0.008` `orig72_c5–c7` series, which simultaneously differs in viscosity, `Rm_f`, and severity of under-resolution (`k_max/k_ηb = 0.690 -> 0.331`).

## Repository Layout

- `verify.py` / `verify.sh`: pure Python 3 stdlib verifier (`PYTHONDONTWRITEBYTECODE=1 python3 -B`), checking manifests, selftests, parity, `dt`-scaling, all 512 original runs, all 16 fixed runs, pre-saturation/convergence Revision-1 checks, `summary.json`, and `10/10` fail-closed tamper tests.
- `check_output.txt`: deterministic output of `./verify.sh` (byte-identical across two consecutive runs).
- `summary.json`: machine-readable tables for all original, parity, `dt`, resolved, and shell-artifact results.
- `proof.md`: full derivation, forensic audit, physics results, and verified literature review.
- `log.md`: chronological audit, fix, verification, and publication log.
- `manifest.json`: SHA-256 checksums and byte sizes of all tracked files (excluding `manifest.json`).
- `data/`: `solve.cpp.gz`, `solve_fixed.cpp.gz`, `orig_results_0..3.json.gz`, `orig_quick_n24.json.gz`, `diff_fe_n24_c4.json.gz`, `diff_rk3_n24_c4.json.gz`, `parity_n72.json.gz`, `dt_n48.json.gz`, `rk3_damp_n48.json.gz`, `why_rk3_forced.json.gz`, `local_n72.json.gz`, `resolved_n96.json.gz`, `selftest_output.txt`, `manifest.json`.

## Reproducing Verification

```bash
./verify.sh
```

Requires only Python 3 standard library. To recompile `data/solve_fixed.cpp.gz`:

```bash
gzip -dc data/solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp solve_fixed.cpp -lfftw3 -lm -o solve_fixed
./solve_fixed selftest
```
