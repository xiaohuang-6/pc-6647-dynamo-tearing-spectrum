# PC-6647: Magnetic Energy Spectrum Below the Tearing Scale of a Saturated Fluctuation Dynamo — Forensic Audit, RK3/Wave-Damping Fix, and DNS-Resolved Folded-Sheet Scaling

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
   - **Spurious `eps_u/eps_b` jump:** `eps_u/eps_b` falls `2.110 -> 1.165 -> 1.114` (`Pm = 1 -> 2 -> 4`, `n = 96`) and then jumps up to **`1.561`** at `Pm = 8, n = 96` (and **`2.272`** at `n = 72`). This mimics the tearing-induced rise in `eps_u/eps_b` discussed by Galishnikova, Kunz & Schekochihin (2022), yet here is a **pure resistive-cutoff choking artifact** (`dOhm/dt` jumps **`+26.49%`** from `n = 72 -> 96` in `c7`).

3. **Quantitative refutation of apparent `−19/9` / `−11/5` power-law fits (curvature + shell-artifact audit):**
   - `solve.cpp`'s `round(|k|)` binning produces both a lattice shell-count sawtooth (`N_shell(k)/(4πk^2) = 0.8665–1.4324`, e.g., `1.1219` at `k = 9` vs. `0.9273` at `k = 15`) and a systematic `<k^2>/k^2 > 1` dissipation undercount (`1.6667` at `k = 1`, `1.2581` at `k = 2`, `1.0430` at `k = 5`), causing `2ν Σ k^2 Eu_k` to undercount exact Parseval viscous dissipation by **`2.2%–7.8%`** (`eps_nu_bin/eps_nu_k = 0.92208` in `r96_pm8_r0`). Meanwhile, in non-stationary `c0_n96`, comparing end-of-interval `Eb_bin` to interval-average `d(ohmic)/dt` produces an apparent ratio `1.0459` explained quantitatively by the exponential-growth lag factor `e^{γΔt} γΔt / (e^{γΔt}−1) = 1.0527` (`0.995 × 1.0527 = 1.0474`).
   - After normalizing `M_corr(k) = Eb_k / (N_shell(k)/(4πk^2))`, every strong-seed `c4–c7` window (`k = [6,12]` through `[15,28]`) shows overwhelming concave-down log-log curvature: adding one quadratic term `c2 (ln k)^2` reduces residual sum of squares by **`95.1%–99.7%`** (`SSE_q/SSE_l = 0.003–0.049`). Apparent slopes near `−2.05` (`c4`, `k=[8,16]`) or `−2.07` (`c5`, `k=[10,20]`) are mere tangent points sweeping continuously from `~−1.2` to `~−2.9` across a factor of 2 in `k`.

4. **New DNS-resolved `n = 96` suite (`Pm = 1, 2, 4, 8`, matched `k_eta_b = 24.7–25.6`, `k_max/k_eta_b = 1.21–1.26`) and folded-sheet geometry reversal:**
   - Directly measuring the Schekochihin et al. (2004) field-geometry triad (`k_parallel`, `k_BdotJ`, `k_BxJ`, `k_B_grad`) and current-sheet intermittency reveals a **complete trend inversion** caused by under-resolution:
     - **DNS-resolved `r96_pm1 -> pm8` (`k_max/k_eta_b = 1.209–1.256`, `tail_k2b = 5.8%–6.6%`):** Fold aspect ratio `k_BxJ/k_parallel` rises monotonically **`3.77 -> 4.53 -> 5.12 -> 5.36`**, sheet aspect ratio `k_B_grad/k_parallel` rises **`6.61 -> 7.77 -> 8.66 -> 9.15`**, `kurt_J` rises **`3.49 -> 3.60 -> 3.62 -> 3.89`**, and Ohmic dissipation above `3 J_rms` rises **`8.18% -> 10.41%`** (concentrated in only `0.63%–0.79%` of the box volume).
     - **Under-resolved `PC-6647` `orig72_c5 -> c7` (`k_max/k_eta_b = 0.690 -> 0.331`):** `k_BxJ/k_parallel` **collapses** **`3.34 -> 2.86 -> 2.42`**, `k_B_grad/k_parallel` **collapses** **`6.07 -> 5.26 -> 4.44`**, `kurt_J` **collapses** **`2.65 -> 2.34 -> 2.10`**, and `>3 J_rms` Ohmic fraction **collapses** **`3.55% -> 2.03% -> 0.97%`** (`10.7×` below resolved `Pm = 8`).
   - All four DNS-resolved `n = 96` spectra collapse onto a **universal strongly curved diffusive roll-off** (`k=[10,20]` linear slope `−2.46` to `−2.57`, `SSE_q/SSE_l = 0.014–0.020`; `k=[12,24]` `−3.09` to `−3.20`, `SSE_q/SSE_l = 0.011–0.016`).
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

For `n = 96` (`k_max = 31`), `round(|k|)` assigns discrete integer lattice-point counts `N_shell(k)` with substantial geometric irregularity (`N_shell/(4πk^2) = 1.4324, 1.2335, 0.8665, 1.1141, 1.1219, 0.9273` at `k = 1, 2, 3, 5, 9, 15`) and systematic mean-squared-wavenumber bias (`⟨k^2⟩/k^2 = 1.6667, 1.2581, 1.0952, 1.0430` at `k = 1, 2, 3, 5`). That accounts quantitatively for the `2.2%–7.8%` undercount of exact Parseval viscous dissipation by `2ν Σ k^2 E_u(k)` (`eps_nu_bin/eps_nu_k = 0.92208` in `r96_pm8_r0`, `0.94154` in `r96_pm4_r0`, `0.95966` in `r96_pm2_r0`, `0.96942` in `r96_pm1_r0`), while `2η Σ k^2 E_b(k)` undercounts exact Ohmic dissipation by only `0.3%–0.6%` at saturation because `k^2 E_b` peaks at higher `k`.

Normalizing by `N_shell(k)/(4πk^2)` removes the sawtooth completely. Exact 3×3 ordinary-least-squares quadratic fits `ln M_corr(k) = c_0 + c_1 u + c_2 u^2` (`u = ln k − ⟨ln k⟩`) refute any power-law plateau in every window (`k = [6,12]` to `[15,28]`) of `c4–c7, n = 96`:

| Case | Window | Linear slope | `c_2` | Local slope (`lo -> hi`) | Max lin resid | `SSE_q / SSE_l` | Max `72 vs 96` |
|---|---|---:|---:|---:|---:|---:|---:|
| `c4` (`Pm=1`) | `[8,16]` | `−2.050` | `−1.189` | `−1.21 -> −2.86` | 8.7% | **0.019** | 8.7% |
| `c5` (`Pm=2`) | `[10,20]` | `−2.071` | `−1.276` | `−1.17 -> −2.94` | 10.3% | **0.006** | 6.6% |
| `c6` (`Pm=4`) | `[12,24]` | `−1.895` | `−0.935` | `−1.23 -> −2.53` | 7.6% | **0.006** | 39.0% |
| `c7` (`Pm=8`) | `[15,28]` | `−1.648` | `−0.480` | `−1.34 -> −1.94` | 3.7% | **0.036** | 39.1% |

---

## 5. DNS-Resolved `n = 96` Scaling (`Pm = 1–8`) and Folded-Sheet Geometry

Using `solve_fixed.cpp.gz` at matched resistive cutoff `k_ηb = 24.68–25.64` (`n = 96`, `k_max = 31`, `k_max/k_ηb = 1.209–1.256`, `tail_k2b = 5.8%–6.6%`, `t ∈ [8, 12]`, `seedB = 0.15`), alongside matched `n = 72` controls (`local_n72.json.gz`, `t ∈ [10, 14]`), exposes both the physical high-`Pm` folded-sheet trend and its total inversion under truncation:

| Run | `n` | `Pm` | `ν` | `η` | `k_max/k_ηb` | `tail_k2b` | `Re_f` | `Rm_f` | `S_fold` | `k_∥` | `k_{B×J}` | `k_{B×J}/k_∥` | `k_J/k_∥` | `kurt_J` | `kurt_B` | `>3 J_rms` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `r96_pm1_r0` | 96 | 1 | 0.008 | 0.0080 | **1.256** | 0.0581 | 56.1 | 56.1 | 26.4 | 1.509 | 5.686 | **3.768** | **6.610** | **3.493** | 3.836 | **8.18%** |
| `r96_pm2_r0` | 96 | 2 | 0.012 | 0.0060 | **1.209** | 0.0656 | 34.5 | 69.1 | 48.5 | 1.321 | 5.984 | **4.530** | **7.774** | **3.599** | 3.555 | **8.77%** |
| `r96_pm4_r0` | 96 | 4 | 0.020 | 0.0050 | **1.226** | 0.0628 | 19.4 | 77.8 | 62.0 | 1.202 | 6.153 | **5.120** | **8.661** | **3.625** | 3.830 | **8.60%** |
| `r96_pm8_r0` | 96 | 8 | 0.032 | 0.0040 | **1.246** | 0.0582 | 10.5 | 84.0 | 91.0 | 1.132 | 6.066 | **5.358** | **9.145** | **3.894** | 3.991 | **10.41%** |
| `r72_pm16_r0` | 72 | 16 | 0.040 | 0.0025 | 0.777 | 0.2224 | 7.5 | 120.1 | 125.0 | 1.546 | 6.449 | 4.171 | 7.291 | 2.917 | 3.412 | 5.03% |
| `orig72_c5_r0` | 72 | 2 | 0.008 | 0.0040 | 0.690 | 0.2674 | 51.3 | 102.7 | 62.5 | 1.908 | 6.371 | **3.339** | **6.069** | **2.655** | 3.171 | **3.55%** |
| `orig72_c6_r0` | 72 | 4 | 0.008 | 0.0020 | 0.486 | 0.3727 | 46.9 | 187.7 | 108.8 | 2.554 | 7.311 | **2.863** | **5.262** | **2.339** | 2.834 | **2.03%** |
| `orig72_c7_r0` | 72 | 8 | 0.008 | 0.0010 | 0.331 | 0.4528 | 46.2 | 369.9 | 170.3 | 3.429 | 8.303 | **2.422** | **4.437** | **2.095** | 2.613 | **0.97%** |

In the DNS-resolved `r96_pm1–pm8` runs, the normalized spectra collapse onto a single strongly curved diffusive roll-off across `Pm = 1–8`: linear slopes at `k = [6,12]` are `−1.246, −1.202, −1.171, −1.147`; at `k = [8,16]` `−1.973, −1.917, −1.834, −1.851`; at `k = [10,20]` `−2.574, −2.468, −2.460, −2.474` (`SSE_q/SSE_l = 0.014–0.020`); and at `k = [12,24]` `−3.196, −3.093, −3.114, −3.135` (`SSE_q/SSE_l = 0.011–0.016`). Consistent with Schekochihin et al. (2004), raising `Pm` at fixed `k_ηb` elongates magnetic folds (`k_∥` decreases from `1.509` to `1.132` while `k_{B×J}` stays near `5.7–6.2`), increasing aspect ratios and current-sheet intermittency monotonically (`>3 J_rms` accounts for `10.41%` of Ohmic dissipation inside just `0.79%` of the volume at `Pm = 8`). Yet `S_fold = 26.4–91.0` remains far too low for tearing disruption (`S_c ~ 10^4`).

---

## 6. Relation to Literature (Verified References)

All citations below were opened and verified directly via arXiv / journal DOI pages:

1. Galishnikova, A. K., Kunz, M. W., & Schekochihin, A. A. (2022), *Tearing instability and current-sheet disruption in the turbulent dynamo*, Phys. Rev. X **12**, 041027 — [`arXiv:2201.07757`](https://arxiv.org/abs/2201.07757), [`doi:10.1103/PhysRevX.12.041027`](https://doi.org/10.1103/PhysRevX.12.041027). Reports nonlinear fold tearing instability for `Rm >= 10^4` and `Re >= 10^3` with tearing-induced rise in `ε_u/ε_b` and sub-tearing steepening.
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
- **Single-realization `r96` runs:** The four DNS-resolved `r96_pm1–pm8` runs are single-realization controls (`t ∈ [8, 12]`, `seedB = 0.15`), sufficient to expose the dramatic aspect-ratio and curvature behavior against the 32-realization `orig_results` ensemble, though multi-realization error bars at `n >= 128` and later `T` would tighten quantitative estimates of `k_{B×J}/k_∥` and `kurt_J`.
