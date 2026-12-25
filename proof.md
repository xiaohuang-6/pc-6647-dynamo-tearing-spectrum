# PC-6647: Magnetic Energy Spectrum Below the Tearing Scale of a Saturated Fluctuation Dynamo — Forensic Audit, RK3/Wave-Damping Fix, and Pre-Saturation n=96 Folded-Sheet Estimates

## 1. Executive Verdict and Scope

This submission provides a **strictly scoped partial / negative-control result** for `PC-6647` (*Magnetic energy spectrum below the tearing scale of a saturated fluctuation dynamo*). It does **not** resolve the posed asymptotic tearing-mediated spectral exponent problem (`−19/9` for sinusoidal folds vs. `−11/5` for Harris-like folds vs. an intermediate aligned cascade). Instead, it establishes four rigorously verified results:

1. **Solver audit, RK3 dissipative-integral fix, and fortuitous error-cancellation discovery (`data/solve_fixed.cpp.gz`):**
   - The original `solve.cpp` (SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is **byte-identical** to the shared `fam00` 3D pseudospectral turbulence solver audited in [`PC-10640` (#7319)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319), [`PC-7947` (#7332)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332), [`PC-12231` (#7333)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7333), [`PC-11217` (#7342)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7342), and [`PC-6740` (#7347)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7347).
   - Core incompressible MHD discretization (solenoidal projection, componentwise `2/3` dealiasing, exact `kz = 0` Hermitian symmetry, conservative quadratic stress/induction fluxes, adaptive 3-stage Williamson RK3, exact stochastic Itô work) is exact.
   - Upgrading cumulative dissipation/drag integrals (`vis`, `res`, `fric`) from 1st-order forward Euler to matching 3rd-order Williamson RK3 (reusing the verified accumulator pattern from `PC-11217`) slashes budget error by **`559.77×–2,240.73×`** in deterministic `n = 24` MHD (`946.64×` at `n = 48, Pm = 8, dt = 0.003`), **`46.44×`** in forced `n = 24` MHD, and **`10.87×–47.81×`** at `n = 72, t = 2.50` while leaving trajectories bit-identical.
   - **PC-6647-specific budget-error sign-reversal discovery:** At late time (`T = 14–35`), `solve.cpp`'s `budget_error` flips from `+2.40e-3` to `+3.09e-3` (`Pm = 1`) down to `+4.04e-6` (`c7, n = 96`) and `-1.44e-3` (`c3, n = 72`). Controlled `dt`-halving proves this is **fortuitous cancellation** between (i) positive `+O(dt)` forward-Euler over-integration of dissipation right after the end-of-step stochastic kick and (ii) negative `-O(dt^3)` intrinsic Williamson RK3 numerical wave/advection damping (`7.5822×` at `Pm = 1`, `7.8031×` at `Pm = 8` on `dt -> dt/2`), which grows **`5.14×–5.29×`** larger at under-resolved `Pm = 8` than at `Pm = 1`.

2. **Forensic audit of the 512-run original ensemble (`data/orig_results_0..3.json.gz`):**
   - All `512/512` runs completed (`failed = 0`, `reached_target = true`, `max_div = 1.426e-15`, `max|budget_error| = 3.290e-3`, `max_rel = 1.578e-3`).
   - **Stationarity:** All four weak-seed cases (`c0–c3`, `seedB = 0.012`) are **still growing** in `t = 25..35` (`gamma_late = +0.08188 ± 0.00407` [`+20.1σ`], `+0.05416 ± 0.00362` [`+15.0σ`], `+0.01778 ± 0.00219` [`+8.1σ`], and `+0.00650 ± 0.00181` [`+3.6σ`] at `n = 96`). Only strong-seed `c4–c7` (`seedB = 0.15`) are quasi-stationary (`|z| <= 2.1σ`).
   - **Resolution (`k_max = floor((n−1)/3)` vs. `k_eta_b = (eps_nu/nu^3)^(1/4) Pm^(1/2)`):** Across the 16 `(case, n)` groups, only **`1`** is DNS-resolved (`c4_n96`: `k_max/k_eta_b = 1.292`), **`1`** is marginal (`c0_n96`: `1.187`), and **`14`** are under-resolved (`0.336–0.967`), with `11.2%–42.4%` of Ohmic dissipation sitting in truncated cube-corner modes `k > k_max` at `Pm = 2–8`. In `c7` (`Pm = 8`), `k^2 Eb(k)` peaks at `k = 31 = k_max` with zero resistive roll-off.
   - **Resolution-dependent `eps_u/eps_b` rise at `Pm = 8` (cause not established):** `eps_u/eps_b` falls `2.110 -> 1.165 -> 1.114` (`Pm = 1 -> 2 -> 4`, `n = 96`) and then rises to **`1.561`** at `Pm = 8, n = 96` (and from `1.432` to **`2.272`** at `n = 72`; `dOhm/dt` jumps **`+26.49%`** from `n = 72 -> 96` in `c7`). The `Pm = 8` value depends strongly on resolution and is not converged, yet the rise from `Pm = 4` to `Pm = 8` appears on both grids (`1.40×` at `n = 96`, `1.59×` at `n = 72`) and there is no resolved control run at `ν = 0.008, Pm = 8`, so its cause is **not established** (it is not claimed here as purely resistive-cutoff truncation). In particular, Galishnikova, Kunz & Schekochihin (2022, [`arXiv:2201.07757`](https://arxiv.org/abs/2201.07757), Sec. III.5) report `ε_K/ε_M` approximately proportional to `Pm^(1/3)` for `Pm <= 10` at low and moderate resolutions (an empirical scaling separate from the increase from `Rm ≈ 10^4` to `4×10^4` that they attribute to tearing; for `Pm = 4 -> 8`, `2^(1/3) ≈ 1.26`), so part of the rise may be physical.

3. **Quantitative refutation of apparent `−19/9` / `−11/5` power-law fits (curvature + shell-artifact audit):**
   - `solve.cpp`'s `round(|k|)` binning produces both a lattice shell-count sawtooth (`N_shell(k)/(4πk^2) = 0.8665–1.4324`, e.g., `1.1219` at `k = 9` vs. `0.9273` at `k = 15`) and a systematic `<k^2>/k^2 > 1` dissipation undercount (`1.6667` at `k = 1`, `1.2581` at `k = 2`, `1.0430` at `k = 5`), causing `2ν Σ k^2 Eu_k` to undercount exact Parseval viscous dissipation by **`2.2%–7.8%`** (`eps_nu_bin/eps_nu_k = 0.92208` in `r96_pm8_r0`). Meanwhile, in non-stationary `c0_n96`, comparing end-of-interval `Eb_bin` to interval-average `d(ohmic)/dt` produces an apparent ratio `1.0459` explained quantitatively by the exponential-growth lag factor `e^{γΔt} γΔt / (e^{γΔt}−1) = 1.0527` (`0.995 × 1.0527 = 1.0474`).
   - After normalizing `M_corr(k) = Eb_k / (N_shell(k)/(4πk^2))`, every strong-seed `c4–c7` window (`k = [6,12]` through `[15,28]`) shows overwhelming concave-down log-log curvature: adding one quadratic term `c2 (ln k)^2` reduces residual sum of squares by **`95.1%–99.7%`** (`SSE_q/SSE_l = 0.003–0.049`). Apparent slopes near `−2.05` (`c4`, `k=[8,16]`) or `−2.07` (`c5`, `k=[10,20]`) are mere tangent points sweeping continuously from `~−1.2` to `~−2.9` across a factor of 2 in `k`.

4. **Pre-saturation, single-realization `n = 96` runs (`Pm = 1, 2, 4, 8`, matched mean `k_ηb = 24.7–25.6`, mean `k_max/k_ηb = 1.21–1.26`; not grid-converged) and series-specific geometry inversion:**
   - **Pre-saturation caveat:** In `resolved_n96.json.gz` (`t ∈ [8, 12]`), all four `r96` runs are **pre-saturation / non-steady** — magnetic energy `E_b` rises **`+21.59%` (`Pm = 2`)**, **`+21.54%` (`Pm = 4`)**, and **`+16.07%` (`Pm = 8`)**, and falls **`−10.57%` (`Pm = 1`)** between `t = 8` and `t = 12` (and `r96_pm2_r0` is marginally below `1.20` at `t = 8`: `k_max/k_ηb = 1.172`, `tail_k2b = 0.0739`). Section 5 tabulates every sampled time explicitly.
   - **Single-realization, non-grid-converged geometry estimates:** Measuring the Schekochihin et al. (2004) triad (`k_parallel`, `k_BdotJ`, `k_BxJ`, `k_B_grad`) and current-sheet intermittency gives the following contrasts — explicitly without claiming grid convergence or a saturated benchmark:
     - **Pre-saturation `r96_pm1 -> pm8` (`t ∈ [8, 12]` mean, mean `k_max/k_ηb = 1.209–1.256`, `tail_k2b = 5.8%–6.6%`):** Fold aspect ratio `k_BxJ/k_parallel` is **`3.77, 4.53, 5.12, 5.36`**, sheet aspect ratio `k_B_grad/k_parallel` is **`6.61, 7.77, 8.66, 9.15`**, `kurt_J` is **`3.49, 3.60, 3.62, 3.89`**, and the Ohmic fraction above `3 J_rms` is **non-monotonic** (**`8.18%, 8.77%, 8.60%, 10.41%`**, concentrated in `0.63%–0.79%` of box volume). At common times `t = 10` and `12`, `k_BxJ/k_parallel` is **`13.8%–24.1%` higher** at `n = 96` than in matched `n = 72` runs, and the `Pm = 4 -> 8` step lies within the `n = 72` `Pm = 4` copy scatter (Sec. 5).
     - **Matched `k_ηb ≈ 25` `n = 72` series (`r72_pm1_r0, r72_pm2_r0, r72_pm4_r0, r72_pm8_32`, `k_max/k_ηb = 0.906–0.923`):** Despite already having `k_max/k_ηb < 1`, this series **still rises** with `Pm` (`k_BxJ/k_parallel = 3.34 -> 3.79 -> 4.14 -> 4.42`, `k_B_grad/k_parallel = 5.86 -> 6.64 -> 7.26 -> 7.66`, `kurt_J = 2.83 -> 2.93 -> 3.11 -> 3.20`, `>3 J_rms = 4.51% -> 6.44%`).
     - **Fixed-`ν = 0.008` severely under-resolved `orig72_c5_r0 -> c7_r0` series (`k_max/k_ηb = 0.690 -> 0.331`):** Only in this specific series — which also differs in viscosity (`ν = 0.008` fixed), `Rm_f` (`102.7 -> 369.9`), and much severer under-resolution — do the diagnostics decline (`k_BxJ/k_parallel = 3.34 -> 2.86 -> 2.42`, `k_B_grad/k_parallel = 6.07 -> 5.26 -> 4.44`, `kurt_J = 2.65 -> 2.34 -> 2.10`, `>3 J_rms = 3.55% -> 2.03% -> 0.97%`).
   - All four pre-saturation `n = 96` spectra collapse onto a **strongly curved diffusive roll-off** (`k=[10,20]` linear slope `−2.46` to `−2.57`, `SSE_q/SSE_l = 0.014–0.020`; `k=[12,24]` `−3.09` to `−3.20`, `SSE_q/SSE_l = 0.011–0.016`).
   - Measured folded-sheet Lundquist numbers are `S_fold = b_rms/(η k_parallel) = 26.4–91.0` (`r96_pm1–pm8`) and `62.5–170.3` (`orig72_c5–c7`), with forcing-scale `Re_f = 10.5–57.8`, `Rm_f = 53.6–369.9`, and even the generous box-circumference upper bound `S_box = 2π b_rms/η <= 3741.3`. All runs sit roughly **`2` orders of magnitude below** the nonlinear tearing regime `Rm >= 10^4, Re >= 10^3` identified by Galishnikova, Kunz & Schekochihin (2022) and the classical fast-tearing Lundquist threshold `S_c ~ 10^4`.

---

## 2. Governing Equations, Discretization, and Solver Audit

The `solve.cpp` solver integrates periodic incompressible 3D viscoresistive MHD on `[0, 2π]^3` (horizontal box factor `box = 1`, aspect `h = 1`, so wavenumbers `k ∈ Z^3 \ {0}`):

$$\partial_t \mathbf{u} = \mathcal{P}\bigl[-\nabla\cdot(\mathbf{u}\mathbf{u} - \mathbf{b}\mathbf{b})\bigr] - (\nu k^2 + d(k))\mathbf{u} + \mathbf{f}_{\text{kick}}, \qquad \partial_t \mathbf{b} = \nabla\times(\mathbf{u}\times\mathbf{b}) - \eta k^2 \mathbf{b},$$

with solenoidal projection $\mathcal{P}$, componentwise `2/3` dealiasing (`max(|k_x|, |k_y|, |k_z|) <= k_max = floor((n−1)/3)`: `23` for `n = 72`, `31` for `n = 96`; corner modes extend to `√3 k_max ≈ 39.8` and `53.7`), forcing band `| |k| − k_f | <= 0.55` (`k_f = 2.5`), low-`k` drag `d = 0.2` for `k^2 < 0.25 k_f^2 = 1.5625` (i.e., `k^2 = 1` only), stochastic energy injection rate `ε = 0.25`, `ν = 0.008`, `η = ν / 2^{case mod 4}` (`Pm = 1, 2, 4, 8`), and initial magnetic seed `b_0 = 0.012` (`cases 0–3`, `E_b(0) = 7.2×10^{-5}`) or `0.15` (`cases 4–7`, `E_b(0) = 1.125×10^{-2}`).

### 2.1 Shared `fam00` Defects Fixed in `data/solve_fixed.cpp.gz`

1. **1st-order forward-Euler cumulative dissipation integrals (`vis`, `res`, `fric`):** `solve.cpp` evaluated dissipation only at `stage == 0` while advancing `(u, b)` with 3-stage Williamson RK3 (`A = {0, −5/9, −153/128}`, `B = {1/3, 15/16, 8/15}`). `solve_fixed.cpp.gz` replaces them with matching 3rd-order RK3 accumulators (`bvis`, `bres`, `bfric`) updated at every stage.
2. **Exact unbinned Parseval dissipations & real-space identities:** `solve_fixed.cpp.gz` separately records exact spectral `eps_nu_k = 2ν Σ w_l k_l^2 (|u_l|^2/2)`, `eps_eta_k = 2η Σ w_l k_l^2 (|b_l|^2/2)`, `eps_drag_k`, real-space `eps_nu_x = ν⟨|ω|^2⟩`, `eps_eta_x = η⟨|J|^2⟩`, and same-instant `round(|k|)`-binned `eps_nu_bin`, `eps_eta_bin`. Across all 16 fixed runs, `max|eps_nu_k − eps_nu_x|/eps_nu_k = 0.0` and `max|eps_eta_k − eps_eta_x|/eps_eta_k = 0.0` (to JSON 12-digit precision).
3. **Flux sign convention & cutoff predicate alignment:** `Pi_below_forcing = −trueLow` reports net nonlinear energy flux *leaving* `k < k_f − 0.6 = 1.9` (negative values `−0.0012` to `−0.0040` in `PC-6647` reflect weak upscale backscatter balancing low-`k` drag and viscous loss). `solve.cpp` used `<` in `step()` and `<=` in `diagnostic()` (no integer `k^2` equals `3.61`, so benign here); `solve_fixed.cpp.gz` aligns both to `<` and outputs simultaneous post-step `Tu_k`, `TL_k`, and `Tb_k` satisfying `|Σ(Tu_k + TL_k + Tb_k)| <= 1.326×10^{-15}`.
4. **New `PC-6647` folded-sheet geometry & intermittency diagnostics:** Real-space Schekochihin et al. (2004) triad `k_parallel = √(⟨|(B·∇)B|^2⟩/⟨B^4⟩)`, `k_BdotJ = √(⟨(B·J)^2⟩/⟨B^4⟩)`, `k_BxJ = √(⟨|B×J|^2⟩/⟨B^4⟩)` (pointwise vector identity `|B×J|^2 + (B·J)^2 = |B|^2|J|^2` verified to `<= 8.593×10^{-16}`), `k_B_grad = √(⟨|J|^2⟩/⟨B^2⟩)`, `kurt(ω)`, `kurt(B)`, `kurt(J)`, `J_max/J_rms`, Ohmic/volume fractions above `{2,3,4,5} J_rms`, exact unbinned `tail_k2b_gt_kmax`, `shell_count`, and magnetic/cross helicity.

### 2.2 Differential, Selftest, Parity, and `dt`-Convergence Verification

| Test | Key Result | Interpretation |
|---|---|---|
| `ideal_mhd_n24_T0.4` (`ν=η=d=ε=0`) | `dE(0.01) = −5.824e-8`, `dE(0.005) = −7.290e-9`, ratio **`7.988970`**; `dHc = 1.132e-9`, `dHm = 7.231e-10`; `herm_max = 7.758e-18`, `nl_err = −8.999e-18` | Exact `O(dt^3)` RK3 ideal-MHD conservation |
| `det_mhd_n24_Pm2_T0.8` (`ε=0`) | FE ratio `1.998395`; RK3 ratio **`7.999428`**; gain **`559.77×`** (`dt=0.01`), **`2,240.73×`** (`dt=0.005`); `traj_dE = 0` | Exact `O(dt^3)` vs `O(dt)` fix, bit-identical trajectory |
| `forced_mhd_n24_Pm2_T0.45` | `FE = −6.046e-5`, `RK3 = −1.498e-6`, gain **`40.35×`**, `dEk = dEb = 0` | Verified forced RK3 improvement |
| `orig_quick_n24` parity (`c4`) | `max|dEk| = 3.93e-10`, `max|dEb| = 4.36e-11`, `FE = orig = −6.903e-5`, `RK3 = −1.487e-6` (**`46.44×`**); `bin_u = 0.91599`, `bin_b = 0.95462` | Matches original to 9-digit JSON print precision |
| `parity_n72` (`c4–c7`, `t = 2.50`) | `dEk <= 4.30e-10`, `dEb <= 2.88e-10`, `FE == arch`; gains `47.81× (c4)`, `26.75× (c5)`, `16.01× (c6)`, `10.87× (c7)` | Exact parity across all four `Pm` |
| `rk3_damp_n48` (`Pm=8`, `ε=0`, `T=3.0`) | FE ratios `2.0254, 2.0062`; RK3 ratios **`7.9838, 7.9856`**; gain **`946.64×`** (`dt=0.003`); `|RK3_Pm8/RK3_Pm1| = 2.805×` | Exact `O(dt^3)` scaling grows with `Pm` |
| `why_rk3_forced` (`n=48`, `ε=0.25`, `T=8.0`) | `Pm=1`: `−1.350e-4 -> −1.781e-5` (**`7.5822×`**); `Pm=8`: `−7.139e-4 -> −9.149e-5` (**`7.8031×`**); `|Pm8/Pm1| = 5.287× / 5.137×` | Proves RK3 residual is intrinsic `O(dt^3)` wave/advection damping |
| `orig72_c7` (`n=72`, `T=14.0`) | `FE = −9.177e-4` vs `RK3 = −1.616e-3` (`|dEb| = 0.0`); `orig72_c4`: `FE = +4.874e-4` vs `RK3 = −3.167e-4` | Direct proof of `+O(dt)` vs `−O(dt^3)` cancellation |

In `why_rk3_forced`, `FE` shifts from negative during early kinetic growth (`t = 2..4`) toward positive once `Ek` saturates and the end-of-step kick `perturb(0, ε dt)` repeatedly places `stage = 0` above the step-averaged energy. In `c7` (`Pm = 8`), the larger negative `−O(dt^3)` RK3 Alfvén/advection damping (`−1.616e-3` at `T = 14`) offsets that positive Euler bias (`+6.99e-4`), making `solve.cpp`'s `c7_n96` mean `budget_error(T = 35) = +4.039e-6` look spuriously `600×` smaller than `c4_n96` (`+2.404e-3`).

---

## 3. Forensic Audit of the 512-Run Original Ensemble (`t = 25–35`, 32 Realizations/Group)

Global invariants across all `512` runs (`14,336` samples): `failed = 0`, `not_reached = 0`, `max_div = 1.426e-15`, `max|budget_error| = 3.290e-3`, `max(|budget_error|/input) = 1.578e-3`, `max_budget_id_err = 1.420e-8`, `max_Eu_k_sum_err = 2.751e-8`, `max_Eb_k_sum_err = 1.251e-8`, `max_Tb_k_sum_err = 1.254e-8`.

| Group | `Pm` | Seed | `Ek` | `Eb` | `Eb/Ek` | `γ_late` (`z`) | `ε_u/ε_b` | `Re_f` | `Rm_f` | `S_f` | `S_box` | `k_ηu` | `k_ηb` | `k_max/k_ηb` | Class | `tail_k2b` | `berr(T=35)` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `c0_n72` | 1 | weak | 0.6644 | 0.00669 | 0.0101 | +0.0900 (`+15.2σ`) | 18.36 | 57.6 | 57.6 | 5.8 | 90.8 | 26.08 | 26.08 | 0.882 | under | 0.1903 | `+3.09e-3` |
| `c0_n96` | 1 | weak | 0.6692 | 0.00669 | 0.0100 | +0.0819 (`+20.1σ`) | 17.86 | 57.8 | 57.8 | 5.8 | 90.9 | 26.12 | 26.12 | 1.187 | marg | 0.0752 | `+2.56e-3` |
| `c1_n72` | 2 | weak | 0.5438 | 0.07331 | 0.1354 | +0.0475 (`+17.7σ`) | 1.848 | 52.1 | 104.3 | 38.3 | 601.5 | 23.77 | 33.61 | 0.684 | under | 0.2708 | `+2.32e-3` |
| `c1_n96` | 2 | weak | 0.5475 | 0.07041 | 0.1291 | +0.0542 (`+15.0σ`) | 1.769 | 52.3 | 104.6 | 37.5 | 589.5 | 23.69 | 33.51 | 0.925 | under | 0.1412 | `+2.10e-3` |
| `c2_n72` | 4 | weak | 0.4570 | 0.13271 | 0.2908 | +0.0165 (`+7.3σ`) | 1.526 | 47.8 | 191.2 | 103.0 | 1618.5 | 23.34 | 46.68 | 0.493 | under | 0.3521 | `+7.14e-4` |
| `c2_n96` | 4 | weak | 0.4455 | 0.13234 | 0.2976 | +0.0178 (`+8.1σ`) | 1.209 | 47.2 | 188.8 | 102.9 | 1616.3 | 22.83 | 45.65 | 0.679 | under | 0.2271 | `+1.14e-3` |
| `c3_n72` | 8 | weak | 0.4244 | 0.16387 | 0.3866 | +0.0083 (`+5.2σ`) | 2.329 | 46.1 | 368.5 | 229.0 | 3597.0 | 24.24 | 68.55 | 0.336 | under | 0.4239 | `-1.44e-3` |
| `c3_n96` | 8 | weak | 0.3992 | 0.16845 | 0.4226 | +0.0065 (`+3.6σ`) | 1.592 | 44.7 | 357.4 | 232.2 | 3646.9 | 23.44 | 66.30 | 0.468 | under | 0.3153 | `-3.21e-4` |
| `c4_n72` | 1 | strong | 0.5831 | 0.04884 | 0.0841 | +0.0073 (`+1.9σ`) | 2.386 | 54.0 | 54.0 | 15.6 | 245.4 | 24.25 | 24.25 | 0.949 | under | 0.1396 | `+2.93e-3` |
| `c4_n96` | 1 | strong | 0.5737 | 0.05353 | 0.0939 | +0.0054 (`+1.5σ`) | 2.110 | 53.6 | 53.6 | 16.4 | 257.0 | 24.00 | 24.00 | 1.292 | **res** | 0.0448 | `+2.40e-3` |
| `c5_n72` | 2 | strong | 0.4873 | 0.10541 | 0.2175 | +0.0013 (`+0.6σ`) | 1.298 | 49.4 | 98.7 | 45.9 | 721.2 | 22.93 | 32.43 | 0.709 | under | 0.2336 | `+2.00e-3` |
| `c5_n96` | 2 | strong | 0.4791 | 0.10677 | 0.2239 | +0.0047 (`+2.1σ`) | 1.165 | 48.9 | 97.9 | 46.2 | 725.9 | 22.66 | 32.05 | 0.967 | under | 0.1116 | `+1.90e-3` |
| `c6_n72` | 4 | strong | 0.4354 | 0.14633 | 0.3368 | -0.0011 (`-0.5σ`) | 1.432 | 46.7 | 186.6 | 108.2 | 1699.5 | 23.22 | 46.45 | 0.495 | under | 0.3365 | `+6.87e-4` |
| `c6_n96` | 4 | strong | 0.4192 | 0.14728 | 0.3521 | +0.0003 (`+0.1σ`) | 1.114 | 45.8 | 183.1 | 108.5 | 1705.1 | 22.54 | 45.09 | 0.688 | under | 0.2110 | `+1.06e-3` |
| `c7_n72` | 8 | strong | 0.4057 | 0.17727 | 0.4387 | +0.0014 (`+1.0σ`) | 2.272 | 45.0 | 360.3 | 238.2 | 3741.3 | 24.18 | 68.39 | 0.336 | under | 0.4087 | `-7.16e-4` |
| `c7_n96` | 8 | strong | 0.3834 | 0.17625 | 0.4603 | -0.0033 (`-2.1σ`) | 1.561 | 43.8 | 350.3 | 237.5 | 3730.4 | 23.35 | 66.03 | 0.469 | under | 0.3049 | `+4.04e-6` |

Definitions: `u_rms = √(2 Ek)`, `b_rms = √(2 Eb)`, `Re_f = u_rms/(ν k_f)`, `Rm_f = u_rms/(η k_f)`, `S_f = b_rms/(η k_f)`, `S_box = 2π b_rms/η`, `k_ηu = (ε_ν/ν^3)^{1/4}`, `k_ηb = k_ηu Pm^{1/2}`. Even using the total-dissipation cutoff `k_η,tot = ((ε_ν+ε_η)/η^3)^{1/4}` gives `k_max/k_η,tot = 0.247` at `c7_n96` (`k_η,tot = 125.68`). Mode-by-mode stationary induction balance `T_b(k) / (2η k^2 E_b(k))` lies in `[0.967, 1.023]` for `k = 10, 15, 20, 25, 30` across all `c4–c7, n = 96`, confirming that spectral shape is governed by local balance of stretching/transfer and Ohmic diffusion.

Grid-agreement (`n = 72 -> 96`) shifts confirm severe resistive truncation at high `Pm`: `dOhm/dt` jumps **`+8.49%` (`c4`)**, **`+6.37%` (`c5`)**, **`+14.13%` (`c6`)**, and **`+26.49%` (`c7`)**; `M_corr(23)` piles up by **`+27.1%` (`c4`)**, **`+35.2%` (`c5`)**, **`+39.0%` (`c6`)**, and **`+39.1%` (`c7`)**. In `c4` (`Pm = 1`), near-threshold sensitivity shifts `M_corr` by up to `12.3%` even for `k <= 15`.

---

## 4. Shell-Binning Artifacts and Power-Law Curvature Refutation

For `n = 96` (`k_max = 31`), `round(|k|)` assigns discrete integer lattice-point counts `N_shell(k)` with substantial geometric irregularity (`N_shell/(4πk^2) = 1.4324, 1.2335, 0.8665, 1.1141, 1.1219, 0.9273` at `k = 1, 2, 3, 5, 9, 15`) and systematic mean-squared-wavenumber bias (`⟨k^2⟩/k^2 = 1.6667, 1.2581, 1.0952, 1.0430` at `k = 1, 2, 3, 5`). That accounts quantitatively for the `3.1%–7.8%` mean undercount of exact Parseval viscous dissipation by `2ν Σ k^2 E_u(k)` in `r96_pm1–pm8` (`eps_nu_bin/eps_nu_k = 0.92208` in `r96_pm8_r0`, `0.94154` in `r96_pm4_r0`, `0.95966` in `r96_pm2_r0`, `0.96942` in `r96_pm1_r0`; `2.8%–8.4%` across individual snapshots), while `2η Σ k^2 E_b(k)` undercounts exact Ohmic dissipation by only `0.55%–0.62%` (mean across `t = 8–12`; `0.47%–0.68%` per snapshot) because `k^2 E_b` peaks at higher `k`.

Normalizing by `N_shell(k)/(4πk^2)` removes the sawtooth completely. Exact 3×3 ordinary-least-squares quadratic fits `ln M_corr(k) = c_0 + c_1 u + c_2 u^2` (`u = ln k − ⟨ln k⟩`) refute any power-law plateau in every window (`k = [6,12]` to `[15,28]`) of `c4–c7, n = 96`:

| Case | Window | Linear slope | `c_2` | Local slope (`lo -> hi`) | Max lin resid | `SSE_q / SSE_l` | Max `72 vs 96` |
|---|---|---:|---:|---:|---:|---:|---:|
| `c4` (`Pm=1`) | `[8,16]` | `−2.050` | `−1.189` | `−1.21 -> −2.86` | 8.7% | **0.019** | 8.7% |
| `c5` (`Pm=2`) | `[10,20]` | `−2.071` | `−1.276` | `−1.17 -> −2.94` | 10.3% | **0.006** | 6.6% |
| `c6` (`Pm=4`) | `[12,24]` | `−1.895` | `−0.935` | `−1.23 -> −2.53` | 7.6% | **0.006** | 39.0% |
| `c7` (`Pm=8`) | `[15,28]` | `−1.648` | `−0.480` | `−1.34 -> −1.94` | 3.7% | **0.036** | 39.1% |

---

## 5. Pre-Saturation `n = 96` Estimates (`Pm = 1–8`), Matched `n = 72` Runs, and Folded-Sheet Geometry

All runs in this section (`data/local_n72.json.gz` and `data/resolved_n96.json.gz`, run with `solve_fixed.cpp.gz` and `seedB = 0.15`) are **single-realization, short-time runs** (`t ∈ [8, 12]` at `n = 96`; `t ∈ [10, 14]` at `n = 72`). In particular, the four `n = 96` runs (`r96_pm1–pm8`) are **pre-saturation / non-steady estimates that are not shown to be grid-converged**, rather than a saturated or converged DNS benchmark: between `t = 8` and `t = 12`, magnetic energy `E_b` rises by **`+21.59%` (`Pm = 2`)**, **`+21.54%` (`Pm = 4`)**, and **`+16.07%` (`Pm = 8`)**, and drops by **`−10.57%` (`Pm = 1`)**. Moreover, `r96_pm2_r0` is marginally below `1.20` at `t = 8` (`k_max/k_ηb = 1.172`, `tail_k2b = 0.0739`; 3-sample mean `1.209`).

### 5.1 Run-Averaged Summary (Including Matched `n = 72` Runs and Fixed-`ν` `orig72` Series)

| Run | Source file | `n` | `Pm` | `ν` | `η` | `k_max/k_ηb` | `tail_k2b` | `Re_f` | `Rm_f` | `S_fold` | `k_∥` | `k_{B×J}` | `k_{B×J}/k_∥` | `k_J/k_∥` | `kurt_J` | `kurt_B` | `>3 J_rms` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `r96_pm1_r0` *(pre-sat, 1 real.)* | `resolved_n96` | 96 | 1 | 0.008 | 0.0080 | 1.256 | 0.0581 | 56.1 | 56.1 | 26.4 | 1.509 | 5.686 | 3.768 | 6.610 | 3.493 | 3.836 | 8.18% |
| `r96_pm2_r0` *(pre-sat, 1 real.)* | `resolved_n96` | 96 | 2 | 0.012 | 0.0060 | 1.209 | 0.0656 | 34.5 | 69.1 | 48.5 | 1.321 | 5.984 | 4.530 | 7.774 | 3.599 | 3.555 | 8.77% |
| `r96_pm4_r0` *(pre-sat, 1 real.)* | `resolved_n96` | 96 | 4 | 0.020 | 0.0050 | 1.226 | 0.0628 | 19.4 | 77.8 | 62.0 | 1.202 | 6.153 | 5.120 | 8.661 | 3.625 | 3.830 | 8.60% |
| `r96_pm8_r0` *(pre-sat, 1 real.)* | `resolved_n96` | 96 | 8 | 0.032 | 0.0040 | 1.246 | 0.0582 | 10.5 | 84.0 | 91.0 | 1.132 | 6.066 | 5.358 | 9.145 | 3.894 | 3.991 | 10.41% |
| `r72_pm1_r0` *(matched `k_ηb`)* | `local_n72` | 72 | 1 | 0.008 | 0.0080 | 0.923 | 0.1722 | 55.7 | 55.7 | 22.8 | 1.731 | 5.786 | 3.342 | 5.864 | 2.833 | 3.426 | 4.51% |
| `r72_pm2_r0` *(matched `k_ηb`)* | `local_n72` | 72 | 2 | 0.012 | 0.0060 | 0.906 | 0.1735 | 34.2 | 68.4 | 43.3 | 1.529 | 5.789 | 3.786 | 6.638 | 2.935 | 3.394 | 5.30% |
| `r72_pm4_r0` *(matched `k_ηb`)* | `local_n72` | 72 | 4 | 0.020 | 0.0050 | 0.920 | 0.1653 | 18.9 | 75.5 | 59.6 | 1.371 | 5.671 | 4.138 | 7.258 | 3.110 | 3.541 | 6.23% |
| `r72_pm8_32` *(matched `k_ηb`)* | `resolved_n96` | 72 | 8 | 0.032 | 0.0040 | 0.920 | 0.1744 | 10.4 | 83.1 | 75.3 | 1.361 | 6.013 | 4.418 | 7.662 | 3.202 | 3.707 | 6.44% |
| `r72_pm4_r1` *(2nd copy)* | `resolved_n96` | 72 | 4 | 0.020 | 0.0050 | 0.973 | 0.1525 | 17.1 | 68.3 | 54.8 | 1.316 | 5.682 | 4.316 | 7.526 | 3.338 | 3.913 | 7.37% |
| `r72_pm8_r0` *(`ν=0.028`)* | `local_n72` | 72 | 8 | 0.028 | 0.0035 | 0.842 | 0.2087 | 12.0 | 96.2 | 85.8 | 1.466 | 6.152 | 4.196 | 7.358 | 3.005 | 3.646 | 5.51% |
| `r72_pm16_r0` | `resolved_n96` | 72 | 16 | 0.040 | 0.0025 | 0.777 | 0.2224 | 7.5 | 120.1 | 125.0 | 1.546 | 6.449 | 4.171 | 7.291 | 2.917 | 3.412 | 5.03% |
| `orig72_c5_r0` *(fixed `ν`)* | `local_n72` | 72 | 2 | 0.008 | 0.0040 | 0.690 | 0.2674 | 51.3 | 102.7 | 62.5 | 1.908 | 6.371 | 3.339 | 6.069 | 2.655 | 3.171 | 3.55% |
| `orig72_c6_r0` *(fixed `ν`)* | `local_n72` | 72 | 4 | 0.008 | 0.0020 | 0.486 | 0.3727 | 46.9 | 187.7 | 108.8 | 2.554 | 7.311 | 2.863 | 5.262 | 2.339 | 2.834 | 2.03% |
| `orig72_c7_r0` *(fixed `ν`)* | `local_n72` | 72 | 8 | 0.008 | 0.0010 | 0.331 | 0.4528 | 46.2 | 369.9 | 170.3 | 3.429 | 8.303 | 2.422 | 4.437 | 2.095 | 2.613 | 0.97% |

*(Note: `r72_pm1_r0`, `r72_pm2_r0`, and `r72_pm4_r0` reside in `data/local_n72.json.gz`, while `r72_pm8_32`, `r72_pm4_r1`, and `r72_pm16_r0` reside in `data/resolved_n96.json.gz`. The two FE-control runs `orig72_c4_fe` [`local_n72.json.gz`] and `orig72_c7_fe` [`resolved_n96.json.gz`] have trajectories bit-identical to `r72_pm1_r0` and `orig72_c7_r0`, respectively, differing only in forward-Euler vs. RK3 dissipation accumulators.)*

### 5.2 Per-Sampled-Time Values for Pre-Saturation `r96_pm1–pm8` (`data/resolved_n96.json.gz`)

Magnetic energy `E_b` (and kinetic energy `E_k`, `E_b/E_k`) at every sampled time `t = 2, 4, 6, 8, 10, 12`:

| Run | `t = 2` (`E_k`, `E_b`, `E_b/E_k`) | `t = 4` | `t = 6` | `t = 8` | `t = 10` | `t = 12` | `ΔE_b (8→12)` | `ΔE_b (10→12)` |
|---|---|---|---|---|---|---|---|---|
| `r96_pm1_r0` | `0.6203, 0.03660, 0.0590` | `0.5822, 0.04061, 0.0698` | `0.6312, 0.04710, 0.0746` | `0.6670, 0.05375, 0.0806` | `0.6317, 0.05090, 0.0806` | `0.5930, 0.04807, 0.0811` | **`−10.57%`** | `−5.56%` |
| `r96_pm2_r0` | `0.5480, 0.04224, 0.0771` | `0.5136, 0.05203, 0.1013` | `0.5618, 0.05783, 0.1029` | `0.5945, 0.06602, 0.1110` | `0.5361, 0.07559, 0.1410` | `0.4821, 0.08027, 0.1665` | **`+21.59%`** | `+6.19%` |
| `r96_pm4_r0` | `0.4660, 0.04367, 0.0937` | `0.4117, 0.05906, 0.1435` | `0.4691, 0.06136, 0.1308` | `0.4942, 0.06425, 0.1300` | `0.4723, 0.06614, 0.1400` | `0.4513, 0.07810, 0.1731` | **`+21.54%`** | `+18.08%` |
| `r96_pm8_r0` | `0.3806, 0.04442, 0.1167` | `0.3290, 0.06675, 0.2029` | `0.3540, 0.07305, 0.2064` | `0.3733, 0.08075, 0.2163` | `0.3504, 0.08055, 0.2299` | `0.3340, 0.09373, 0.2806` | **`+16.07%`** | `+16.37%` |

Geometry and resolution diagnostics at each sampled geometry time `t = 8, 10, 12` (pre-saturation, single realization):

| Run | `t` | `E_b` | `E_k` | `k_ηb` | `k_max/k_ηb` | `tail_k2b` | `Re_f` | `Rm_f` | `S_fold` | `k_∥` | `k_{B×J}` | `k_{B×J}/k_∥` | `k_J/k_∥` | `kurt_J` | `kurt_B` | `>3 J_rms` | `vol>3` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `r96_pm1_r0` | 8 | 0.053747 | 0.666986 | 25.01 | 1.239 | 0.0606 | 57.7 | 57.7 | 27.3 | 1.501 | 5.801 | 3.864 | 6.793 | 3.826 | 4.342 | 10.29% | 0.769% |
| `r96_pm1_r0` | 10 | 0.050898 | 0.631715 | 24.78 | 1.251 | 0.0624 | 56.2 | 56.2 | 25.6 | 1.559 | 5.691 | 3.651 | 6.411 | 3.485 | 3.660 | 8.12% | 0.633% |
| `r96_pm1_r0` | 12 | 0.048068 | 0.592980 | 24.23 | 1.279 | 0.0512 | 54.5 | 54.5 | 26.4 | 1.467 | 5.566 | 3.794 | 6.636 | 3.169 | 3.505 | 6.12% | 0.492% |
| `r96_pm2_r0` | 8 | 0.066020 | 0.594541 | 26.44 | **1.172** | 0.0739 | 36.3 | 72.7 | 44.3 | 1.367 | 6.085 | 4.453 | 7.663 | 3.403 | 3.660 | 7.62% | 0.587% |
| `r96_pm2_r0` | 10 | 0.075593 | 0.536141 | 25.51 | 1.215 | 0.0630 | 34.5 | 69.0 | 48.8 | 1.328 | 6.062 | 4.566 | 7.701 | 3.718 | 3.517 | 9.14% | 0.683% |
| `r96_pm2_r0` | 12 | 0.080272 | 0.482101 | 24.88 | 1.246 | 0.0599 | 32.7 | 65.5 | 52.6 | 1.269 | 5.805 | 4.577 | 7.972 | 3.676 | 3.487 | 9.55% | 0.723% |
| `r96_pm4_r0` | 8 | 0.064254 | 0.494161 | 25.68 | 1.207 | 0.0654 | 19.9 | 79.5 | 59.4 | 1.207 | 6.419 | 5.320 | 8.826 | 3.777 | 3.984 | 9.93% | 0.760% |
| `r96_pm4_r0` | 10 | 0.066140 | 0.472274 | 25.19 | 1.231 | 0.0638 | 19.4 | 77.8 | 60.2 | 1.209 | 6.142 | 5.081 | 8.581 | 3.642 | 3.657 | 8.02% | 0.606% |
| `r96_pm4_r0` | 12 | 0.078096 | 0.451258 | 24.93 | 1.243 | 0.0591 | 19.0 | 76.0 | 66.4 | 1.190 | 5.898 | 4.958 | 8.575 | 3.455 | 3.850 | 7.84% | 0.628% |
| `r96_pm8_r0` | 8 | 0.080753 | 0.373291 | 25.21 | 1.230 | 0.0593 | 10.8 | 86.4 | 90.1 | 1.115 | 6.350 | 5.696 | 9.548 | 4.141 | 4.375 | 11.82% | 0.866% |
| `r96_pm8_r0` | 10 | 0.080548 | 0.350408 | 24.77 | 1.251 | 0.0609 | 10.5 | 83.7 | 86.2 | 1.163 | 5.941 | 5.106 | 8.886 | 3.861 | 3.878 | 9.84% | 0.740% |
| `r96_pm8_r0` | 12 | 0.093731 | 0.334019 | 24.62 | 1.259 | 0.0543 | 10.2 | 81.7 | 96.8 | 1.118 | 5.906 | 5.283 | 9.014 | 3.680 | 3.720 | 9.56% | 0.768% |

*(For reference, the matched `n = 72` runs also drift over `t = 8 -> 12` / `t = 10 -> 14`: `r72_pm1_r0` `−9.82% / −13.09%`, `r72_pm2_r0` `+4.95% / −2.64%`, `r72_pm4_r0` `+24.18% / +15.51%`, `r72_pm4_r1` `+5.14% / +4.62%`, `r72_pm8_32` `+9.92% / +11.30%`; exact `E_b` histories are stored in `summary.json` under `r96_timeseries_and_convergence.matched_n72_Eb_timeseries`.)*

### 5.3 Grid Sensitivity, Copy Scatter, Non-Monotonicity, and Narrowed Inversion Scope

1. **Grid sensitivity at common times `t = 10, 12` (not shown to be grid-converged):**

| `Pm` | `n = 96` vs matched `n = 72` | `k_{B×J}/k_∥` (`n = 96`) | `k_{B×J}/k_∥` (`n = 72`) | `Δ` (`n = 96` vs `72`) | `Δ(k_J/k_∥)` | `Δkurt_J` | `>3 J_rms` (`96` vs `72`) |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `r96_pm1_r0` vs `r72_pm1_r0` | 3.720 | 3.270 | **`+13.75%`** | `+13.59%` | `+16.34%` | `7.12%` vs `4.65%` |
| 2 | `r96_pm2_r0` vs `r72_pm2_r0` | 4.571 | 3.684 | **`+24.07%`** | `+20.42%` | `+28.85%` | `9.34%` vs `4.84%` |
| 4 | `r96_pm4_r0` vs `r72_pm4_r0` | 5.020 | 4.115 | **`+21.98%`** | `+19.65%` | `+11.94%` | `7.93%` vs `6.65%` |
| 4 | `r96_pm4_r0` vs `r72_pm4_r1` | 5.020 | 4.233 | **`+18.60%`** | `+15.77%` | `+8.39%` | `7.93%` vs `6.90%` |
| 8 | `r96_pm8_r0` vs `r72_pm8_32` | 5.193 | 4.299 | **`+20.78%`** | `+19.60%` | `+24.58%` | `9.70%` vs `5.48%` |

   Because the fold aspect ratio rises by **`+13.8%` to `+24.1%`** from `n = 72` to `n = 96` (and `kurt_J` rises `+11.9%` to `+28.9%` vs `r0`) with no finer grid (`n >= 128`), the `n = 96` geometry values cannot be treated as grid-converged.

2. **`Pm = 4 -> 8` step vs. realization scatter:** At `n = 72, Pm = 4`, the two realizations differ by `r72_pm4_r1 − r72_pm4_r0 = +0.179` (`+4.32%`) in `k_{B×J}/k_∥` over `t = 10, 12, 14` (`+0.117` over `t = 10, 12`; snapshot differences `−0.062, +0.299, +0.300` at `t = 10, 12, 14`), `+0.229` (`+7.35%`) in `kurt_J`, and `+1.14` percentage points in `>3 J_rms`. By comparison, the `n = 96` step from `Pm = 4` to `Pm = 8` is **`+0.173`** (`+3.45%`) averaged over `t = 10, 12` and **`+0.238`** (`+4.64%`) averaged over `t = 8, 10, 12` (with snapshot steps `+0.375, +0.025, +0.326` at `t = 8, 10, 12`) — within the copy scatter and therefore not statistically separated with a single realization.

3. **Non-monotonic high-current tails in `r96_pm1–pm8`:** Averaged over `t = 8, 10, 12`, Ohmic dissipation fractions above `{2, 3, 4, 5} J_rms` are: `>2 J_rms`: `27.41%, 28.35%, 29.14%, 31.31%` (rising); **`>3 J_rms`: `8.18%, 8.77%, 8.60%, 10.41%` (non-monotonic: dips at `Pm = 4`)**; `>4 J_rms`: `2.21%, 2.62%, 2.32%, 3.01%` (non-monotonic); `>5 J_rms`: `0.58%, 0.65%, 0.60%, 0.78%` (non-monotonic). Likewise `kurt_B` (`3.836, 3.555, 3.830, 3.991`) is non-monotonic.

4. **Narrowed inversion statement:** The matched `n = 72` runs (`r72_pm1_r0`, `r72_pm2_r0`, `r72_pm4_r0`, `r72_pm8_32`) already lie below `k_max/k_ηb = 1` (`0.906–0.923`, `tail_k2b = 0.165–0.174`), yet **still show a rising fold-aspect ratio (`3.342 -> 3.786 -> 4.138 -> 4.418`)**, rising `k_J/k_∥` (`5.864 -> 7.662`), rising `kurt_J` (`2.833 -> 3.202`), and rising `>3 J_rms` (`4.51% -> 6.44%`). By contrast, the inverted series (`orig72_c5_r0 -> c6_r0 -> c7_r0`: `3.339 -> 2.863 -> 2.422`, `kurt_J = 2.655 -> 2.095`, `>3 J_rms = 3.55% -> 0.97%`) simultaneously differs in viscosity (`ν = 0.008` fixed vs. `0.008–0.032`), magnetic Reynolds number (`Rm_f = 102.7–369.9` vs. `55.7–83.1`), and severity of under-resolution (`k_max/k_ηb = 0.690–0.331` vs. `0.906–0.923`). Accordingly, we claim the trend inversion **only for that specific fixed-`ν = 0.008`, higher-`Rm`, severely under-resolved `orig72_c5–c7` series**, not as a generic consequence of `k_max/k_ηb < 1`.

In the `r96_pm1–pm8` runs, the normalized spectra collapse onto a single strongly curved diffusive roll-off across `Pm = 1–8`: linear slopes at `k = [6,12]` are `−1.246, −1.202, −1.171, −1.147`; at `k = [8,16]` `−1.973, −1.917, −1.834, −1.851`; at `k = [10,20]` `−2.574, −2.468, −2.460, −2.474` (`SSE_q/SSE_l = 0.014–0.020`); and at `k = [12,24]` `−3.196, −3.093, −3.114, −3.135` (`SSE_q/SSE_l = 0.011–0.016`). Qualitatively consistent with Schekochihin et al. (2004), raising `Pm` at fixed `k_ηb` elongates magnetic folds (`k_∥` decreases from `1.509` to `1.132` while `k_{B×J}` stays near `5.7–6.2`), though the quantitative `n = 96` values remain pre-saturation, single-realization, non-grid-converged estimates, and `S_fold = 26.4–91.0` remains far too low for tearing disruption (`S_c ~ 10^4`).

---

## 6. Relation to Literature (Verified References)

All citations below were opened and verified directly via arXiv / journal DOI pages:

1. Galishnikova, A. K., Kunz, M. W., & Schekochihin, A. A. (2022), *Tearing instability and current-sheet disruption in the turbulent dynamo*, Phys. Rev. X **12**, 041027 — [`arXiv:2201.07757`](https://arxiv.org/abs/2201.07757), [`doi:10.1103/PhysRevX.12.041027`](https://doi.org/10.1103/PhysRevX.12.041027). Reports nonlinear fold tearing instability for `Rm >= 10^4` and `Re >= 10^3` with sub-tearing steepening and a tearing-attributed rise in `ε_K/ε_M` from `Rm ≈ 10^4` to `4×10^4`; Sec. III.5 separately reports `ε_K/ε_M` approximately proportional to `Pm^(1/3)` for `Pm <= 10` at low and moderate resolutions (citing Brandenburg 2014 and McKay, Berera & Ho 2019).
2. Schekochihin, A. A. (2022), *MHD Turbulence: A Biased Review*, J. Plasma Phys. **88**(5), 155880501 — [`arXiv:2010.00699`](https://arxiv.org/abs/2010.00699), [`doi:10.1017/S0022377822000721`](https://doi.org/10.1017/S0022377822000721). Restates the sub-tearing saturated dynamo spectral exponent as open.
3. Beattie, J. R., Federrath, C., Klessen, R. S., Cielo, S., & Bhattacharjee, A. (2025), *The spectrum of magnetized turbulence in the interstellar medium*, Nature Astronomy **9**, 1195–1205 — [`arXiv:2504.07136`](https://arxiv.org/abs/2504.07136), [`doi:10.1038/s41550-025-02551-5`](https://doi.org/10.1038/s41550-025-02551-5). Reports `M(k) ∝ k^{-n}` with `n = 1.798 ± 0.001 ≈ 9/5` in a `10,080^3` compressible ISM dynamo simulation (distinct supersonic regime).
4. Schekochihin, A. A., Cowley, S. C., Taylor, S. F., Maron, J. L., & McWilliams, J. C. (2004), *Simulations of small-scale turbulent dynamo*, Astrophys. J. **612**, 276–307 — [`arXiv:astro-ph/0312046`](https://arxiv.org/abs/astro-ph/0312046), [`doi:10.1086/422547`](https://doi.org/10.1086/422547). Establishes folded-field geometry and the `(k_∥, k_{B·J}, k_{B×J})` anisotropy diagnostics.
5. Iskakov, A. B., Schekochihin, A. A., Cowley, S. C., McWilliams, J. C., & Proctor, M. R. E. (2007), *Numerical demonstration of fluctuation dynamo at low magnetic Prandtl numbers*, Phys. Rev. Lett. **98**, 208501 — [`arXiv:astro-ph/0702291`](https://arxiv.org/abs/astro-ph/0702291), [`doi:10.1103/PhysRevLett.98.208501`](https://doi.org/10.1103/PhysRevLett.98.208501). Context for near-threshold `Pm = 1` dynamo behavior.
6. Boldyrev, S., & Loureiro, N. F. (2017), *Magnetohydrodynamic turbulence mediated by reconnection*, Astrophys. J. **844**, 125 — [`arXiv:1706.07139`](https://arxiv.org/abs/1706.07139), [`doi:10.3847/1538-4357/aa7d02`](https://doi.org/10.3847/1538-4357/aa7d02). Tearing-mediated Alfvénic cascade framework.
7. Mallet, A., Schekochihin, A. A., & Chandran, B. D. G. (2017), *Disruption of sheetlike structures in Alfvénic turbulence by magnetic reconnection*, Mon. Not. R. Astron. Soc. **468**, 4862–4871 — [`arXiv:1612.07604`](https://arxiv.org/abs/1612.07604), [`doi:10.1093/mnras/stx670`](https://doi.org/10.1093/mnras/stx670). Disruption scale `λ_D` and secondary reconnection framework.
8. Loureiro, N. F., & Boldyrev, S. (2017), *Role of magnetic reconnection in MHD turbulence*, Phys. Rev. Lett. **118**, 245101 — [`arXiv:1612.07266`](https://arxiv.org/abs/1612.07266), [`doi:10.1103/PhysRevLett.118.245101`](https://doi.org/10.1103/PhysRevLett.118.245101). Reconnection onset scale `λ ~ L S_L^{-4/7}` in aligned MHD turbulence.
9. Dong, C., Wang, L., Huang, Y.-M., Comisso, L., Sandstrom, T. A., & Bhattacharjee, A. (2022), *Reconnection-driven energy cascade in magnetohydrodynamic turbulence*, Science Advances **8**, eabn7627 — [`arXiv:2210.10736`](https://arxiv.org/abs/2210.10736), [`doi:10.1126/sciadv.abn7627`](https://doi.org/10.1126/sciadv.abn7627). High-Lundquist reconnection-mediated cascade context.

---

## 7. Open Work and Limitations

- **Far below tearing regime:** Reaching `Rm >= 10^4`, `Re >= 10^3`, `S_fold >> 10^4`, and `λ_* >> ℓ_η` requires `O(10^3–10^4)^3` DNS beyond this benchmark suite.
- **No analytic exponent derivation:** Distinguishing `−19/9`, `−11/5`, and intermediate aligned cascades requires asymptotic sub-tearing scale separation not present at `n <= 96`.
- **Pre-saturation, single-realization, non-grid-converged `r96` estimates:** The four `r96_pm1–pm8` runs are short single-realization runs (`t ∈ [8, 12]`, `seedB = 0.15`) in which `E_b` is still changing (`+21.59%, +21.54%, +16.07%` at `Pm = 2, 4, 8`, `−10.57%` at `Pm = 1` from `t = 8 -> 12`), fold aspect ratio rises `+13.8%–24.1%` over matched `n = 72` runs at common times `t = 10, 12`, the `Pm = 4 -> 8` step lies within `n = 72` copy scatter, and `>3 J_rms` Ohmic fraction is non-monotonic (`8.77%` at `Pm = 2` vs `8.60%` at `Pm = 4`). Extending to longer `T`, multiple realizations, and finer grids (`n >= 128`) is required before treating these geometry figures as converged steady-state values.
- **Series-specific inversion:** Because the matched `n = 72` runs (`k_max/k_ηb = 0.906–0.923`) still show a rising fold aspect ratio with `Pm`, the declining trend in `orig72_c5_r0–c7_r0` (`k_max/k_ηb = 0.690–0.331`, fixed `ν = 0.008`, `Rm_f = 102.7–369.9`) does not isolate under-resolution alone; controlled grid-refinement studies at fixed `ν = 0.008` and `Pm = 2–8` would be needed to disentangle viscosity, `Rm`, and truncation severity.
- **Unresolved `Pm = 8` dissipation ratio:** The `ε_u/ε_b` rise from `Pm = 4` to `Pm = 8` (`1.114 -> 1.561` at `n = 96`, `1.432 -> 2.272` at `n = 72`) occurs on both grids while remaining unconverged (`dOhm/dt` jumps `+26.49%` from `n = 72 -> 96` in `c7`). A resolved control run at `ν = 0.008, Pm = 8` would be required to separate numerical under-resolution from any physical `Pm` dependence (such as the approximate `Pm^(1/3)` scaling reported for `Pm <= 10` at low and moderate resolutions in Galishnikova et al. 2022, `arXiv:2201.07757`, Sec. III.5).
