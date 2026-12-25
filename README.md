# PC-6740: Anisotropic Velocity-Gradient Statistics in Stably Stratified Periodic Turbulence — DNS Benchmark, RK3 Budget/Wave-Damping Audit, and Tensor Topology

**Submission type:** Partial result (strictly scoped) for [`PC-6740`](https://github.com/OpenRSI-Foundation/physics-commons) (`PC-006740`: *Anisotropic corrections to dissipative velocity-gradient statistics in sheared and stratified turbulence*).

**Shared solver lineage:** The original `data/solve.cpp.gz` (uncompressed SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is byte-identical to the shared `fam00` 3D pseudospectral turbulence solver audited in [`PC-10640` (#7319)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319) (commit `84ff985d1ee66e6ed7b61bf9b13cdf2bd0f12f61`) and [`PC-7947` (#7332)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332) (commit `0fc60086de359cfe5b46fae2538d9ab23bb92941`).

## Scope notice (what is and is not addressed)

The `PC-6740` benchmark suite evolves periodic incompressible Boussinesq turbulence with stable stratification $N \in \{0, 0.5, 2, 6\}$, $\mathrm{Pr} = 1$, and **no imposed mean shear and no walls**. Accordingly, this submission provides a verified partial result for open part **(ii)** in the **stably stratified, shear-free periodic regime** only (low-to-moderate $\mathrm{Re}_\lambda = 18.5\text{--}45.4$). **Revision 1 update:** Open part **(iii)** claims ($\gamma_N^2 = 1/\mathrm{Re}_b$ scaling and $\mathrm{Re}_b \approx 5\text{--}10$ breakdown threshold) are **withdrawn**; $N = 6$ runs are **not steady** over $t \in [9.5, 19.0]$ and are reported as drifting-window diagnostics; and positive $S_{3,LZ}, S_{5,LZ}, S_{7,LZ}$ are restricted strictly to `case 3` (`N = 6, nu = 0.009, n = 72, 96`). Does not address sheared ramp–cliff odd-moment derivations (part (i)), wall turbulence, or asymptotic high-$\mathrm{Re}_\lambda$ scaling.

## What this package establishes

1. **Forensic solver audit, RK3 dissipation-integral fix, and new gravity-wave damping finding (`data/solve_fixed.cpp.gz`):**
   - Core Boussinesq discretization (componentwise $2/3$ dealiasing, solenoidal projection, exact $k_z = 0$ Hermitian symmetry, conservative quadratic flux, adaptive Williamson RK3, exact discrete Itô stochastic forcing work, $\mathrm{Pr}=1$ buoyancy diffusivity and low-$k$ drag) is exact: `max_herm = 0.0`, `max_div <= 1.29e-15` (original 512 runs) and `<= 6.97e-16` (`n = 64` fixed runs), `parseval_grad_err <= 2.38e-14`, `parseval_w_err <= 4.77e-14`.
   - Ideal-Euler and inviscid stratified ($N=2$) energy-drift ratios on $\Delta t \to \Delta t/2$ are **`7.9634x`** and **`7.9998x`** (exact $O(\Delta t^3)$ target `8.0000x`).
   - Exact parity vs. published `n = 72` shards (`cases 0, 2, 3`, `t <= 2.04`): `max|dEk| = 0.0`, `max|dEp| = 0.0`, `max_rel_dG = 0.0`.
   - Upgrading cumulative dissipation/drag integrals (`vis_u, vis_b, fric_u, fric_b`) and buoyancy exchange work (`buoy_work`) from 1st-order forward Euler to matching 3rd-order Williamson RK3 leaves trajectories bit-identical while cutting `max|budget_error|` at `n = 72` (`t <= 2.04`) by **`136.83x`** (`N=0`), **`56.60x`** (`N=2`), and **`4.38x`** (`N=6`).
   - **New `PC-6740`-specific finding:** At strong stratification (`N = 6`), the intrinsic Williamson RK3 amplitude damping of internal gravity waves, $|R(i N \Delta t)|^2 = 1 - \tfrac{1}{12}(N\Delta t)^4 + \tfrac{1}{36}(N\Delta t)^6$, drains kinetic and potential energy equally (`bErr_k ≈ bErr_p`, 50/50 split) at rate $O(N^4 \Delta t^3)$. Verified directly at `n = 48, N = 6, T = 4.0`: halving $\Delta t$ from `0.008 -> 0.004` reduces RK3 `|budget_error|` by **`8.22x`** (`-6.047e-5 -> -7.353e-6`, exact $O(\Delta t^3)$) with `bErr_k = -3.681e-6, bErr_p = -3.672e-6`, pushing the RK3/Euler gain from `2.06x` (`dt=0.0167`) to `5.15x` (`dt=0.008`) to **`13.42x`** (`dt=0.004`).
   - **Sign & binning notes:** `Pi_below_forcing = -trueLow` measures nonlinear energy flux *leaving* $k < k_f - 0.6 = 1.9$ (negative = net inverse transfer balancing low-$k$ drag and viscous loss). Shell-binned `Eu_k` groups modes by `round(|k|)` (mixing $k^2=1$ dragged and $k^2=2$ undragged modes in bin `1` and shifting $\sum 2\nu k^2 E_u(k)$ by `2–6%` relative to exact unbinned $\varepsilon_\nu = \nu \sum_{i,j} \langle(\partial_j u_i)^2\rangle$). `solve_fixed.cpp.gz` reports exact unbinned `eps_nu`, `eps_p`, `eps_drag_u`, `eps_drag_b`, and `buoy_flux`.

2. **Resolution segregation across all 512 original runs (`16` `(case, n)` groups, `14,336` samples, averaging window `t in [9.5, 19.0]`, 15 samples/run — quasi-stationary for `N <= 2`, drifting upward at `N = 6`):**
   - All 512/512 runs succeeded (`failed = 0`, `reached_target = true`, `max_budget_id_err = 1.236e-8`, `max_eu_sum_rel_err = 2.539e-8`, `max|M1| = 8.345e-15`, `max|budget_error| = 3.046e-3`, `max_rel = 1.550e-3`).
   - With `k_max = floor((n-1)/3)` (`23` at `n=72`, `31` at `n=96`) and `k_eta = (eps_nu / nu^3)^{1/4}`: **`0` strictly resolved** (`k_max/k_eta >= 1.5`), **`7` moderately resolved** (`1.0 <= k_max/k_eta < 1.5`: `case 0` at `n=96`, `cases 1–3` at `n=72, 96`), and **`9` under-resolved** (`case 0` at `n=72` with `0.95`, and all `nu = 0.004` `cases 4–7` with `0.52–0.78` and `tail_k2Eu` up to `0.495`).
   - Grid-convergence drift (`n = 72 -> 96`) demonstrates severe under-resolution bias in `nu = 0.004`: in `case 7` (`N=6`), `dH/dz:dH/dH` jumps **`+17.4%`** (`6.531 -> 7.666`), `S3_LH` shifts **`-14.8%`**, `F4_wx` jumps **`+26.5%`**, `F6_LH` **`+44.3%`**, and `F8_LH` **`+94.1%`** (vs. `-0.3%`, `-0.4%`, `+4.3%`, `+5.2%`, `+22.6%` in moderately resolved `case 3`). Note that even at `k_max/k_eta = 1.40`, 8th-order moments in `case 3` are not yet grid-converged.

3. **Stratified gradient anisotropy, `N = 6` drifting-window time series, `n = 64` vs. `n = 96` odd moments, and withdrawal of part (iii) scaling (`orig n = 96, nu = 0.009`, 32 paired reps each):**
   - **Descriptive `n = 96, nu = 0.009` averages over `t in [9.5, 19.0]`** ($\gamma_N \equiv N(\nu/\langle\varepsilon_\nu\rangle)^{1/2} = \mathrm{Re}_b^{-1/2}$ descriptive only):
     - `N = 0.0` (`Re_b = inf`, null, quasi-stationary): `dH/dz:dH/dH = 1.0029 ± 0.0035`, `longZ/H = 1.0019 ± 0.0028`, `S3_LH = -0.5038 ± 0.0027`, `S3_LZ = -0.5056 ± 0.0039`, `F4_LH = 4.1137 ± 0.0114`, `F4_uz = 5.228 ± 0.020`.
     - `N = 0.5` (`Re_b = 86.8`, quasi-stationary): `dH/dz:dH/dH = 1.0686 ± 0.0047`, `S3_LH = -0.5264`, `S3_LZ = -0.4458`.
     - `N = 2.0` (`Re_b = 4.6`, $k_O = 6.95$, quasi-stationary): `dH/dz:dH/dH = 1.9585 ± 0.0183`, `longZ/H = 1.2500 ± 0.0038`, `S3_LH = -0.6541`, `S3_LZ = -0.0939`.
     - `N = 6.0` (`Re_b = 0.54`, $k_O = 35.15 > k_\eta$, **drifting window — NOT steady**): **`5.2910 ± 0.1166`** is a **drifting-window average** over `t = 9.5–19.0`. Time-resolved `dH/dz:dH/dH` climbs from **`4.8535 ± 0.1308`** (`t = 9.5–11.5`) $\to$ `5.2024 ± 0.1166` (`12.0–14.0`) $\to$ `5.4627 ± 0.1299` (`14.25–17.0`) $\to$ **`5.7417 ± 0.1773`** (`17.5–19.0`); paired late-minus-early half (`last 7 − first 8`) = **`+0.5568 ± 0.1024`** (`+0.56 ± 0.10`). (`case 3, n = 72` also drifts `+0.4321 ± 0.0901`, `case 17, n = 64` drifts `+0.3346 ± 0.0131`, whereas `N <= 2` at `n = 96` are within `±0.01` of zero drift.)
   - **Side-by-side `N = 6` vertical odd moments (sign inversion restricted strictly to `case 3`):**
     - `n = 64, nu = 0.020` (`case 13`, 4 reps, strictly resolved `1.710`, `Re_lambda = 21.1, Re_b = 0.25`): `S3_LZ = -0.0175 ± 0.0135`, `S5_LZ = -0.118 ± 0.231`, `S7_LZ = -1.84 ± 4.80` (no positive sign).
     - `n = 64, nu = 0.012` (`case 17`, 2 reps, moderate `1.183`, `Re_lambda = 33.8, Re_b = 0.40`, drifting): `S3_LZ = -0.0133 ± 0.0004` (2-run SEM fragile), `S5_LZ = -0.054 ± 0.148`, `S7_LZ = +2.78 ± 5.29` (no positive `S3_LZ`/`S5_LZ`).
     - `n = 72, nu = 0.009` (`case 3`, 32 reps, moderate `1.040`, `Re_lambda = 45.2, Re_b = 0.54`, drifting): `S3_LZ = +0.0191 ± 0.0031`, `S5_LZ = +0.510 ± 0.056`, `S7_LZ = +14.43 ± 1.81`.
     - `n = 96, nu = 0.009` (`case 3`, 32 reps, moderate `1.401`, `Re_lambda = 45.4, Re_b = 0.54`, drifting): `S3_LZ = +0.0135 ± 0.0044`, `S5_LZ = +0.531 ± 0.100`, `S7_LZ = +19.52 ± 4.42` (drifting upward over `9.5–19.0`).
     - `Re_lambda`, `Re_b`, ensemble size (`2–4` vs. `32`), and drift are confounded; the positive sign-inversion claim is restricted strictly to `case 3 (N = 6, nu = 0.009, n = 72, 96, drifting window)`.
   - **Withdrawal of part (iii) scaling & breakdown threshold:** Both `gamma_N^2 = 1/Re_b` scaling and the `Re_b ≈ 5–10` breakdown threshold are **withdrawn**. At fixed `N = 0.5`, `dH/dz:dH/dH - 1` is **`0.073`** (`0.0728 ± 0.0217`, `Re_b = 39.2`), **`0.059`** (`0.0593 ± 0.0068`, `Re_b = 61.5`), and **`0.069`** (`0.0686 ± 0.0047`, `Re_b = 86.8`) — flat across a `2.2×` rise in `Re_b`, NOT falling as `1/Re_b` (`(ratio-1)/gamma_N^2 = 2.85, 3.65, 5.96`). Moreover, **no group with `k_max/k_eta >= 1.0` lies between `Re_b = 4.60` and `39.17`**.
   - Reflection-odd pair-averaged transverse velocity gradients (`S3_uy, S3_uz, S3_wx`) remain within statistical noise of zero (`|S3| <= 0.014`).

4. **Strictly resolved (`k_max/k_eta = 1.596–1.739`) & moderately resolved (`1.104–1.202`) `n = 64` `solve_fixed` ensemble (`24` runs): full `Q–R` invariants, alignments, and buoyancy-gradient skewness:**
   - Exact Betchov homogeneity identities hold to machine precision across all 24 runs: `max|Q/Qw| = 4.37e-16`, `max|R/Qw^{3/2}| = 2.84e-16`, `max|Rs + Rw| = 0.0`.
   - **Mechanism for `longZ/H > 1`:** Incompressibility gives $\langle w_z^2\rangle/\langle u_x^2\rangle = 2 + 2\rho(u_x, v_y)$; strong stratification weakens horizontal anti-correlation from $\rho = -0.494$ (`N=0`) to `-0.397` (`N=2`, `nu=0.012`) and `-0.389` (`N=6`), matching `longZ/H = 1.013 -> 1.206 -> 1.223` quantitatively.
   - **Pancake-shear tensor topology:** As `N` rises from `0 -> 6` (`nu=0.012`), `ensZ/H` drops `1.003 -> 0.447` (after a weak-stratification bump `1.042` at `N=0.5`), `omega_z_cos2` tilts `0.332 -> 0.245`, strain principal axes march toward the pure vertical-shear limit `[0.5, 0.0, 0.5]` (`align_strain_z: [0.334, 0.333, 0.333] -> [0.390, 0.221, 0.389]`), Lund–Rogers strain state `s*` drops `+0.374 -> +0.255`, `Rs/Qw^{3/2}` drops `+0.294 -> +0.195`, and `Q–R` mass shifts out of unstable-node/saddle/saddle (`0.230 -> 0.175`) into unstable-focus/compressing (`0.298 -> 0.345`).
   - **Buoyancy-gradient asymmetry:** Allowed by Boussinesq symmetry ($\partial_z b \to +\partial_z b$), $\partial_z(b/N)$ shows strong positive skewness peaking at weak stratification: `S3_z = +1.261 ± 0.023` (`N=0.5, nu=0.020`), `+0.748 ± 0.059` (`N=2`), `+0.396 ± 0.025` (`N=6`).

## Repository layout

- `verify.py` / `verify.sh`: pure Python 3 stdlib verification suite (SHA-256 manifest, 512-run audit, `O(dt^3)` selftests, `n=72` parity, `n=48` RK3 & wave-damping tests, `n=64` invariants & trends, Revision-1 drifting-window / `n=64` odd-moment / `N=0.5` & `Re_b`-gap checks, `summary.json` cross-checks, and 10 fail-closed tamper tests).
- `check_output.txt`: deterministic output of `./verify.sh` (byte-identical across two consecutive runs).
- `summary.json`: machine-readable tables of all original, parity, differential, `dt`-convergence, and resolved `n=64` statistics.
- `proof.md`: complete mathematical, numerical, forensic, and literature analysis.
- `log.md`: chronological audit and publication log.
- `manifest.json`: SHA-256 hashes and byte sizes of all tracked files (except `manifest.json` itself).
- `data/`: `solve.cpp.gz`, `solve_fixed.cpp.gz`, `orig_results_0..3.json.gz`, `orig_parity_n72.json.gz`, `diff_n48.json.gz`, `dt_check_n48.json.gz`, `resolved_n64.json.gz`, `selftest_output.txt`, `manifest.json`.

## Reproducing verification

```bash
./verify.sh
```

Requires only Python 3 standard library. To recompile `data/solve_fixed.cpp.gz` (requires FFTW3 and OpenMP):

```bash
gzip -dc data/solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp solve_fixed.cpp -lfftw3 -lm -o solve_fixed
./solve_fixed selftest
```
