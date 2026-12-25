# Technical Report and Verification Analysis for PC-6740

**Problem:** `PC-006740` — *Anisotropic corrections to dissipative velocity-gradient statistics in sheared and stratified turbulence*
**Claim:** Strictly scoped **partial result** addressing open parts **(ii)** (quantitative higher-order velocity-gradient anisotropy in stably stratified turbulence as functions of $\mathrm{Re}_b$ and $\mathrm{Re}_\lambda$) and **(iii)** (threshold $\gamma_N = \mathrm{Re}_b^{-1/2}$ where small-anisotropy perturbations break down) in shear-free, wall-free periodic Boussinesq turbulence with $\mathrm{Pr} = 1$.

---

## 1. Shared Solver Lineage and Scope Boundary

The original source `data/solve.cpp.gz` (uncompressed SHA-256: `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is **byte-identical** to the shared `fam00` 3D pseudospectral turbulence code previously audited in:
- **`PC-10640`** ([issue #7319](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319), repo commit `84ff985d1ee66e6ed7b61bf9b13cdf2bd0f12f61`), and
- **`PC-7947`** ([issue #7332](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332), repo commit `0fc60086de359cfe5b46fae2538d9ab23bb92941`).

For `pc == 6740`, `solve.cpp` evolves the 3D incompressible periodic Boussinesq equations on $[0, 2\pi)^3$ with unit aspect ratio (`box = 1`, `h = 1`, `nz = n`), forcing wavenumber $k_f = 2.5$ (shell $|k - 2.5| \le 0.55$, stochastic energy injection rate $\varepsilon = 0.25$), low-$k$ Rayleigh drag $d = 0.2$ for $k^2 < 0.25 k_f^2 = 1.5625$ (i.e., $|k| = 1$ modes only), buoyancy variable $\theta \equiv b/N$ with $\mathrm{Pr} = 1$ diffusivity $\kappa = \nu$ and identical low-$k$ drag when $N > 0$:
$$\partial_t \mathbf{u} + \nabla\cdot(\mathbf{u}\otimes\mathbf{u}) = -\nabla p + N\theta\,\hat{\mathbf{z}} + \nu\nabla^2\mathbf{u} - d\mathbf{u}_{<} + \mathbf{f}, \qquad \nabla\cdot\mathbf{u} = 0,$$
$$\partial_t \theta + \nabla\cdot(\mathbf{u}\theta) = -N u_z + \nu\nabla^2\theta - d\theta_{<}.$$
The eight original benchmark cases span $N \in \{0, 0.5, 2.0, 6.0\}$ (`u = case % 4`) and $\nu \in \{0.009, 0.004\}$ (`v = case // 4`), with $32$ paired realizations each on two grids ($n = 72$ and $n = 96$, $512$ runs total, $T = 19.0$, $28$ samples per run).

**Crucial scope honesty:** There is **no imposed mean shear** ($S = 0$) and **no solid wall**. Under the exact Boussinesq reflection symmetry
$$(x, y, z) \mapsto (x, y, -z), \qquad (u, v, w, \theta) \mapsto (u, v, -w, -\theta),$$
the transverse components $\partial_z u, \partial_z v, \partial_x w, \partial_y w$ change sign (so all their odd moments vanish identically), whereas $\partial_x u, \partial_y v, \partial_z w$ and $\partial_z \theta$ are invariant (so their odd moments may be nonzero). Consequently, this suite cannot test the sheared ramp–cliff odd moments of $\partial_y u$ (Gong et al. 2025) or channel-flow wall-distance scaling (Kaneda & Yamamoto 2021; open part (i)). It directly probes stably stratified small-scale anisotropy (parts (ii)–(iii)) across $\mathrm{Re}_b \in [0.25, 193]$ and $\mathrm{Re}_\lambda \in [18.5, 87.7]$.

---

## 2. Forensic Solver Audit, RK3 Budget Fix, and Wave-Damping Discovery

### 2.1 Core discretization verification
Auditing `solve.cpp` and checking `data/solve_fixed.cpp.gz` confirms that:
1. Componentwise $2/3$ dealiasing retains $|k_i| \le k_{\max} = \lfloor (n - 1)/3 \rfloor$ (`15` for $n=48$, `21` for $n=64$, `23` for $n=72$, `31` for $n=96$).
2. Solenoidal projection, conservative flux $-\nabla\cdot(\mathbf{u}\otimes\mathbf{u})$, exact $k_z = 0$ Hermitian conjugate symmetry, and exact discrete Itô stochastic work accounting $\Delta E_{\rm force} = \frac{1}{2}\sum w_k (|\mathbf{u}_k + \delta\mathbf{u}_k|^2 - |\mathbf{u}_k|^2)$ are all exact.
3. **Sign convention (`fam00` shared):** `Pi_below_forcing = -trueLow` measures nonlinear energy flux **leaving** $k < k_f - 0.6 = 1.9$. In all steady-state `PC-6740` runs, `Pi_below_forcing < 0` (`-0.0039` to `-0.0049` at `n = 96, nu = 0.009`), meaning net energy transfers *into* $k < 1.9$ to balance low-$k$ drag (`0.0025–0.0029`) and low-$k$ viscous dissipation.
4. **Shell-binning caveat:** `Eu_k` bins modes by `round(|k|)`, so `Eu_k[1]` mixes dragged modes ($k^2 = 1$) with undragged modes ($k^2 = 2$, $\sqrt{2} \approx 1.414 \mapsto 1$), and $\sum_k 2\nu k^2 E_u(k)$ differs from exact unbinned $\varepsilon_\nu = \nu \sum_{i,j} \langle(\partial_j u_i)^2\rangle$ by `2–6%`. All $\varepsilon_\nu$, $k_\eta$, $\mathrm{Re}_\lambda$, and $\mathrm{Re}_b$ values reported here use exact unbinned $\varepsilon_\nu$ (from `gradient_raw_moments` in original shards and exact spectral sums in `solve_fixed.cpp.gz`).
5. **Original `PC-6740` buoyancy dissipation/drag note:** Because the `j = 6` ($\theta = b/N$) loop applies `-(d + nu * k^2)` and accumulates `vis` and `fric`, the published `viscous` and `drag` fields include both kinetic and potential losses consistently with the PDE evolved. `solve_fixed.cpp.gz` splits them into `vis_u, vis_b, fric_u, fric_b` and adds RK3-integrated buoyancy exchange work $W_b = \int N\langle w\theta\rangle\,dt$, closing kinetic and potential budgets separately.

### 2.2 RK3 quadrature fix and bit-level trajectory parity
Matching `PC-10640` and `PC-7947`, original `solve.cpp` integrates `vis` and `fric` with 1st-order forward Euler (`if (!stage)`), causing cumulative `budget_error` up to `3.046e-3` across all samples (`max_rel = 1.550e-3`; group mean end-of-run `|bErr|` `9.17e-4` to `2.45e-3`). Upgrading those integrals to matching 3rd-order low-storage Williamson RK3 leaves the state trajectory **bit-identical**:

| Test | Grid / Window | Case ($N, \nu$) | `max\|dEk\|` | `max\|dEp\|` | `max\|dG\|` (rel) | Orig/Euler `max\|bErr\|` | RK3 `max\|bErr\|` | Gain |
|---|---|---|---|---|---|---|---|---|
| `orig_parity_n72` | $72^3$, $t\le 2.04$ | 0 ($0.0, 0.009$) | `0.00e+00` | `0.00e+00` | `0.00e+00` | `5.941e-04` | `4.342e-06` | **136.83×** |
| `orig_parity_n72` | $72^3$, $t\le 2.04$ | 2 ($2.0, 0.009$) | `0.00e+00` | `0.00e+00` | `0.00e+00` | `5.702e-04` | `1.007e-05` | **56.60×** |
| `orig_parity_n72` | $72^3$, $t\le 2.04$ | 3 ($6.0, 0.009$) | `0.00e+00` | `0.00e+00` | `0.00e+00` | `4.201e-04` | `9.594e-05` | **4.38×** |

Selftest convergence on $\Delta t: 0.02 \to 0.01$ (`n = 24`, $T = 1.0$) confirms exact $O(\Delta t^3)$ scaling:
- Ideal 3D Euler ($N=0, \nu=0$): `|dE/E0| = 2.430e-6 -> 3.051e-7`, ratio **`7.9634×`** (target `8.0×`).
- Inviscid stratified Boussinesq ($N=2, \nu=0$): `|d(E_k+E_p)/E0| = 8.517e-6 -> 1.065e-6`, ratio **`7.9998×`** (target `8.0×`).

### 2.3 New `PC-6740` finding: RK3 internal-gravity-wave amplitude damping at large $N\Delta t$
In `diff_n48` ($n=48, T=19.0, \Delta t_{\max}=0.025$), RK3 reduced `max|budget_error|` by `2.04×` (`N=0`), `2.20×` (`N=0.5`), and `1.92×` (`N=2`), yet yielded `1.233e-3` (Euler) vs. `2.711e-3` (RK3) at `N=6` (`ratio = 0.45×`). The exact mechanism is linear stability of 3-stage explicit RK3 for oscillatory buoyancy modes $z = i N \Delta t$:
$$R(z) = 1 + z + \frac{z^2}{2} + \frac{z^3}{6} \implies |R(i N\Delta t)|^2 = 1 - \frac{(N\Delta t)^4}{12} + \frac{(N\Delta t)^6}{36}.$$
Over $T/\Delta t$ steps, this produces a strictly negative numerical energy loss scaling as $O(N^4 \Delta t^3)$ split **equally** between kinetic and potential wave energy ($\langle E_k^{\rm wave}\rangle \approx \langle E_p\rangle$). In the original Euler integrator at coarse $N\Delta t$, forward-Euler dissipation error partially cancels this negative wave-damping error, masking the true error. Directly testing `N = 6, n = 48, T = 4.0` (`dt_check_n48.json.gz`) confirms the analytical prediction quantitatively:

| Steps | $\langle\Delta t\rangle$ | Euler `bErr` (`k`, `p`) | RK3 `bErr` (`k`, `p`) | Euler/RK3 |
|---:|---:|---|---|---:|
| 240 | `0.01667` | `-1.221e-03` (`-3.911e-04`, `-8.302e-04`) | `-5.923e-04` (`-2.966e-04`, `-2.958e-04`) | `2.06×` |
| 500 | `0.00800` | `-3.112e-04` (`-2.350e-05`, `-2.877e-04`) | `-6.047e-05` (`-3.023e-05`, `-3.023e-05`) | `5.15×` |
| 1000 | `0.00400` | `-9.872e-05` (`-1.566e-04`, `+5.792e-05`) | `-7.353e-06` (`-3.681e-06`, `-3.672e-06`) | **`13.42×`** |

Halving $\Delta t$ from `0.008 -> 0.004` cuts RK3 `|bErr|` by **`8.22×`** (exact $O(\Delta t^3)$), keeps `bErr_k` and `bErr_p` equal to `< 0.3%`, and drives the Euler/RK3 ratio cleanly past `13×` as wave damping drops below dissipation quadrature error.

---

## 3. Resolution Segregation of the Original 512-Run Ensemble

Using Pope/Donzis–Yeung–Sreenivasan (2008) criteria with $k_{\max} = \lfloor(n-1)/3\rfloor$ and $k_\eta = (\varepsilon_\nu/\nu^3)^{1/4}$ across the steady window $t \ge 9.5$ (15 samples per run, 32 paired realizations per group):

- **Strictly resolved** ($k_{\max}/k_\eta \ge 1.5$): **0** original groups (addressed by our new `n = 64, nu = 0.020` `solve_fixed` ensemble below).
- **Moderately resolved** ($1.0 \le k_{\max}/k_\eta < 1.5$): **7** groups (`case 0` at `n=96`, `cases 1–3` at `n=72, 96`), with `tail_k2Eu` in `[1.84e-3, 3.68e-2]`.
- **Under-resolved** ($k_{\max}/k_\eta < 1.0$): **9** groups (`case 0` at `n=72` with `0.95`, and all `nu = 0.004` `cases 4–7` with `k_max/k_eta = 0.52–0.77`, `tail_k2Eu = 6.14e-2` to `4.95e-1`).

| Case | $n$ | $N$ | $\nu$ | Regime | $k_{\max}/k_\eta$ | `tail_k2Eu` | $\varepsilon_\nu$ | $\mathrm{Re}_\lambda$ | $\mathrm{Re}_b$ | $k_O$ | `dH/dz:H` | `longZ/H` | $S_{3,LH}$ | $S_{3,LZ}$ |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 72 | 0.0 | 0.009 | under | 0.95 | `5.23e-2` | 0.2475 | 36.1 | $\infty$ | 0.00 | 1.001 | 1.005 | -0.4948 | -0.4938 |
| 0 | 96 | 0.0 | 0.009 | moderate | 1.29 | `1.03e-2` | 0.2456 | 35.9 | $\infty$ | 0.00 | 1.003 | 1.002 | -0.5038 | -0.5056 |
| 1 | 72 | 0.5 | 0.009 | moderate | 1.01 | `3.69e-2` | 0.1954 | 35.6 | 86.9 | 0.80 | 1.060 | 0.986 | -0.5183 | -0.4371 |
| 1 | 96 | 0.5 | 0.009 | moderate | 1.36 | `6.63e-3` | 0.1954 | 35.5 | 86.8 | 0.80 | 1.069 | 0.986 | -0.5264 | -0.4458 |
| 2 | 72 | 2.0 | 0.009 | moderate | 1.05 | `3.62e-2` | 0.1656 | 35.4 | 4.6 | 6.96 | 1.947 | 1.249 | -0.6412 | -0.0969 |
| 2 | 96 | 2.0 | 0.009 | moderate | 1.42 | `6.13e-3` | 0.1657 | 35.2 | 4.6 | 6.95 | 1.959 | 1.250 | -0.6541 | -0.0939 |
| 3 | 72 | 6.0 | 0.009 | moderate | 1.04 | `1.55e-2` | 0.1748 | 45.2 | 0.5 | 35.20 | 5.307 | 1.308 | -0.5447 | +0.0191 |
| 3 | 96 | 6.0 | 0.009 | moderate | 1.40 | `1.85e-3` | 0.1754 | 45.4 | 0.5 | 35.15 | 5.291 | 1.295 | -0.5467 | +0.0135 |
| 4 | 96 | 0.0 | 0.004 | under | 0.70 | `1.86e-1` | 0.2461 | 59.8 | $\infty$ | 0.00 | 1.001 | 1.000 | -0.4645 | -0.4629 |
| 5 | 96 | 0.5 | 0.004 | under | 0.75 | `1.48e-1` | 0.1913 | 60.1 | 191.3 | 0.81 | 1.059 | 1.002 | -0.4912 | -0.4413 |
| 6 | 96 | 2.0 | 0.004 | under | 0.78 | `1.52e-1` | 0.1591 | 60.0 | 9.9 | 7.10 | 1.789 | 1.309 | -0.5554 | -0.2141 |
| 7 | 96 | 6.0 | 0.004 | under | 0.77 | `6.21e-2` | 0.1665 | 87.2 | 1.2 | 36.06 | 7.666 | 1.570 | -0.6861 | +0.0768 |

*(Under-resolved `n = 72, nu = 0.004` rows omitted for brevity; all 16 groups appear in `summary.json`.)*

**Grid-convergence drift (`n = 72 -> 96`):**
- Moderately resolved `cases 0–3`: `dH/dz:H` shifts `-0.3%` to `+0.8%`, `S3_LH` shifts `-0.4%` to `-2.0%`, `F4_LH` shifts `+0.7%` to `+1.6%`, `F4_wx` shifts `+2.2%` to `+4.3%`, `F6_LH` shifts `+3.4%` to `+5.2%`, and `F8_LH` shifts `+7.2%` to `+22.6%` (confirming Donzis, Yeung & Sreenivasan 2008 that 8th-order dissipation/gradient moments require stricter resolution than $k_{\max}/k_\eta \approx 1.4$).
- Under-resolved `cases 4–7`: `dH/dz:H` jumps up to **`+17.4%`** (`case 7`), `S3_LH` shifts **`-12.9%` to `-15.4%`**, `F4_wx` jumps **`+15.3%` to `+26.5%`**, `F6_LH` jumps **`+20.1%` to `+44.3%`**, and `F8_LH` jumps **`+40.5%` to `+94.1%`**. All `nu = 0.004` groups are therefore strictly segregated from quantitative claims.

---

## 4. Anisotropic Higher-Order Moments and $\gamma_N$ Breakdown (`n = 96, nu = 0.009`)

Define the dimensionless stratification-to-Kolmogorov-rate parameter $\gamma_N \equiv N(\nu/\langle\varepsilon_\nu\rangle)^{1/2} = \mathrm{Re}_b^{-1/2}$, the direct buoyancy analogue of Kaneda & Yamamoto's (2021) shear parameter $\gamma = S(\nu/\langle\varepsilon\rangle)^{1/2}$. Because reflection symmetry forbids $O(N)$ terms in even statistics, the leading perturbative correction to even gradient-variance ratios scales as $O(\gamma_N^2) = O(\mathrm{Re}_b^{-1})$:

| Case | $N$ | $\mathrm{Re}_b$ | $\gamma_N$ | $\gamma_N^2$ | `dH/dz:H - 1` | `(ratio-1)/gamma_N^2` | $S_{3,LH}$ | $S_{3,LZ}$ | $S_{5,LZ}$ | $S_{7,LZ}$ | $F_{4,uz}$ | $F_{4,wx}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0 | $\infty$ | 0.000 | 0.000 | +0.0029 | — | -0.5038±0.0027 | -0.5056±0.0039 | -6.691±0.079 | -119.69±2.84 | 5.228±0.020 | 5.201±0.018 |
| 1 | 0.5 | 86.83 | 0.107 | 0.0115 | +0.0686 | **5.96** | -0.5264±0.0026 | -0.4458±0.0028 | -5.769±0.061 | -98.37±2.35 | 5.137±0.028 | 5.257±0.025 |
| 2 | 2.0 | 4.60 | 0.466 | 0.2172 | +0.9585 | **4.41** | -0.6541±0.0037 | -0.0939±0.0042 | -1.069±0.063 | -16.99±1.42 | 4.607±0.021 | 5.727±0.025 |
| 3 | 6.0 | 0.54 | 1.359 | 1.8467 | +4.2910 | **2.32** | -0.5467±0.0047 | **+0.0135±0.0044** | **+0.531±0.100** | **+19.52±4.42** | 4.042±0.025 | 5.810±0.056 |

Three robust physical signatures emerge (matching and extending Gargett, Osborn & Nasmyth 1984; Itsweire et al. 1993; Smyth & Moum 2000; Brethouwer et al. 2007; de Bruyn Kops 2015):
1. **Weak-to-strong transition bracketed near $\mathrm{Re}_b \sim 5\text{--}10$ ($\gamma_N \sim 0.3\text{--}0.5$):** At `N = 0.5` ($\mathrm{Re}_b = 86.8, \gamma_N = 0.107, k_O = 0.80 < k_f$), second-moment anisotropy is small (`+6.9%`). By `N = 2.0` ($\mathrm{Re}_b = 4.6, \gamma_N = 0.466, k_O = 6.95 \in (k_f, k_\eta)$), `dH/dz:H` doubles (`1.959`), `(ratio-1)/gamma_N^2` rolls off from `5.96 -> 4.41 -> 2.32`, and `S3_LZ` collapses by `81%` (`-0.506 -> -0.094`).
2. **Sign inversion of higher odd vertical longitudinal moments at $\mathrm{Re}_b = 0.54$:** At `N = 6.0` ($k_O = 35.15 > k_\eta$), not only does $S_{3,LZ}$ cross zero (`+0.0135 ± 0.0044`, `+3.1σ`), the 5th- and 7th-order vertical longitudinal moments invert decisively positive: $S_{5,LZ} = +0.531 \pm 0.100$ (`+5.3σ`) and $S_{7,LZ} = +19.52 \pm 4.42$ (`+4.4σ`), while horizontal $S_{3,LH}, S_{5,LH}, S_{7,LH}$ stay strongly negative (`-0.5467, -8.36, -203.6`).
3. **Opposite intermittency evolution of $\partial_z u$ vs. $\partial_x w$:** Vertical shear of horizontal velocity ($\partial_z u, \partial_z v$) becomes *less* intermittent with stratification (`F4_uz: 5.228 -> 4.042`, `F6_uz: 73.03 -> 34.17`) as pancake layers make vertical shear more space-filling, whereas horizontal shear of vertical velocity ($\partial_x w, \partial_y w$) becomes *more* intermittent (`F4_wx: 5.201 -> 5.810`, `F6_wx: 70.41 -> 114.32`) due to rare localized vertical fronts.
4. **Symmetry null check:** Reflection-odd transverse skewness values `S3_uy, S3_uz, S3_wx` remain within statistical noise of zero (`|S3| <= 0.014`).

---

## 5. Strictly Resolved `n = 64` `solve_fixed` Ensemble: Tensor Invariants and Topology

To obtain strictly resolved ($k_{\max}/k_\eta \ge 1.5$) data and measure the full velocity-gradient tensor $A_{ij} = \partial_j u_i$, we ran 24 `solve_fixed.cpp.gz` simulations at $n = 64$ ($k_{\max} = 21, T = 19.0, \Delta t_{\max} = 0.0125$, steady window $t \ge 9.5$, 8 samples/run): 16 strictly resolved runs at $\nu = 0.020$ (`cases 10–13`, 4 reps each, $k_{\max}/k_\eta = 1.596\text{--}1.739$, `tail_k2Eu = 5.80e-4` to `2.56e-3`) and 8 moderately resolved runs at $\nu = 0.012$ (`cases 14–17`, 2 reps each, $k_{\max}/k_\eta = 1.104\text{--}1.202$).

**Machine-precision invariants across all 24 runs:** `herm_max = 0.0`, `div_max = 6.97e-16`, `parseval_grad_err = 2.38e-14`, `parseval_w_err = 4.77e-14`, and exact Betchov homogeneity identities `|Q_mean/Qw| <= 4.37e-16`, `|R_mean/Qw^{3/2}| <= 2.84e-16`, `|Rs_mean + Rw_mean| = 0.0` (where $Q = \frac{1}{4}(|\boldsymbol{\omega}|^2 - 2 S_{ij}S_{ij})$, $R = R_s + R_w = -\frac{1}{3}S_{ij}S_{jk}S_{ki} - \frac{1}{4}\omega_i S_{ij}\omega_j$, Chong, Perry & Cantwell 1990).

| Case | $N, \nu$ | $k_{\max}/k_\eta$ | $\mathrm{Re}_\lambda$ | $\mathrm{Re}_b$ | $E_h/2E_z$ | $\Omega_z/\Omega_H$ | $\rho(u_x,v_y)$ | `longZ/H` | `dH/dz:H` | $\langle\cos^2(\omega,z)\rangle$ | `align_strain_z` | `align_ws` | $s^*$ | $R_s/Q_w^{3/2}$ | $S_{3,z}(\theta)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---:|
| 10 | 0.0, 0.020 | 1.596 | 19.2 | $\infty$ | 1.001 | 1.006 | -0.500 | 1.000 | 0.988 | 0.334 | `[0.332,0.336,0.332]` | `[0.349,0.455,0.196]` | +0.362 | +0.286 | — |
| 11 | 0.5, 0.020 | 1.681 | 18.5 | 39.2 | 1.252 | 1.061 | -0.527 | 0.946 | 1.073 | 0.346 | `[0.326,0.341,0.333]` | `[0.354,0.440,0.206]` | +0.342 | +0.275 | +1.261±0.023 |
| 12 | 2.0, 0.020 | 1.739 | 18.6 | 2.13 | 1.937 | 0.854 | -0.478 | 1.044 | 1.647 | 0.323 | `[0.343,0.302,0.354]` | `[0.323,0.464,0.212]` | +0.297 | +0.238 | +0.748±0.059 |
| 13 | 6.0, 0.020 | 1.710 | 21.1 | 0.25 | 2.612 | 0.664 | -0.505 | 0.990 | 2.614 | 0.292 | `[0.361,0.274,0.365]` | `[0.309,0.465,0.226]` | +0.241 | +0.190 | +0.396±0.025 |
| 14 | 0.0, 0.012 | 1.104 | 28.9 | $\infty$ | 1.017 | 1.003 | -0.494 | 1.013 | 1.006 | 0.332 | `[0.334,0.333,0.333]` | `[0.333,0.485,0.182]` | +0.374 | +0.294 | — |
| 15 | 0.5, 0.012 | 1.163 | 28.9 | 61.5 | 1.228 | 1.042 | -0.510 | 0.981 | 1.059 | 0.344 | `[0.328,0.339,0.333]` | `[0.338,0.475,0.187]` | +0.367 | +0.289 | +1.200±0.002 |
| 16 | 2.0, 0.012 | 1.202 | 28.4 | 3.36 | 1.773 | 0.710 | -0.397 | 1.206 | 1.864 | 0.296 | `[0.362,0.272,0.366]` | `[0.309,0.499,0.193]` | +0.317 | +0.253 | +0.822±0.078 |
| 17 | 6.0, 0.012 | 1.183 | 33.8 | 0.40 | 2.667 | 0.447 | -0.389 | 1.223 | 4.005 | 0.245 | `[0.390,0.221,0.389]` | `[0.278,0.524,0.198]` | +0.255 | +0.195 | +0.410±0.045 |

Key physical findings:
1. **Exact isotropic null controls** (`cases 10, 14`): $E_h/(2E_z) = 1.001$, $\Omega_z/\Omega_H = 1.006$, $\rho(u_x, v_y) = -0.500$, $\langle\cos^2(\omega, z)\rangle = 0.334$, `align_strain_z = [0.332, 0.336, 0.332]`, and canonical intermediate-strain vorticity alignment `align_ws[1] = 0.455` (`nu=0.020`) and `0.485` (`nu=0.012`) (Ashurst et al. 1987).
2. **Incompressibility mechanism for `longZ/H > 1`:** By $\partial_z w = -(\partial_x u + \partial_y v)$ and horizontal symmetry, $\langle w_z^2\rangle / \langle u_x^2\rangle = 2 + 2\rho(u_x, v_y)$. Stratification suppresses horizontal anti-correlation from `-0.494` (`N=0`) to `-0.397` (`N=2`) and `-0.389` (`N=6`) at $\nu = 0.012$, predicting `1.012, 1.206, 1.222` vs. measured `1.013, 1.206, 1.223`.
3. **Approach to horizontal-layer simple shear:** At `N = 6, nu = 0.012`, principal strain axes shift toward the pure vertical-shear limit `[0.5, 0.0, 0.5]` (`[0.390, 0.221, 0.389]`), vorticity tilts horizontal (`omega_z_cos2 = 0.245`, `ensZ/H = 0.447`, intermediate alignment rises to `0.524`), Lund–Rogers strain state `s*` (Lund & Rogers 1994) falls from `+0.374 -> +0.255` (pure simple shear has $s^* = 0$), vortex stretching $R_s/Q_w^{3/2}$ drops `+0.294 -> +0.195`, $Q^2/Q_w^2$ drops `1.38 -> 0.67`, and `QR_quad_frac` shifts from unstable-node/saddle/saddle (`0.230 -> 0.175`) into unstable-focus/compressing (`0.298 -> 0.345`).
4. **Weak-stratification non-monotonicity of $\Omega_z/\Omega_H$:** At `N = 0.5`, $\Omega_z/\Omega_H$ rises slightly above unity (`1.061 ± 0.018` at $\nu=0.020$, `1.042 ± 0.001` at $\nu=0.012$) because buoyancy initially suppresses $\partial_x w, \partial_y w$ (`dwdH:H = 0.838–0.859`) faster than $\partial_z u, \partial_z v$ (`dHdz:H = 1.059–1.073`) amplifies, before pancake shear dominates at $N \ge 2$.
5. **Two-parameter dependence ($\mathrm{Re}_b$ and $\mathrm{Re}_\lambda$):** At comparable $\mathrm{Re}_b \approx 0.25\text{--}0.54$ (`N = 6`), `dH/dz:H` increases strongly with $\mathrm{Re}_\lambda$: `2.614` ($\mathrm{Re}_\lambda = 21.1$) $\to$ `4.005` ($\mathrm{Re}_\lambda = 33.8$) $\to$ `5.291` ($\mathrm{Re}_\lambda = 45.4$), confirming that $\mathrm{Re}_b$ alone does not collapse the gradient-anisotropy ratio at low-to-moderate $\mathrm{Re}_\lambda$.
6. **Positive vertical buoyancy-gradient skewness:** Consistent with Boussinesq symmetry ($\partial_z\theta \to +\partial_z\theta$), $S_{3,z}(\theta)$ is strongly positive and *largest* at weak stratification (`+1.261 ± 0.023` at `N=0.5`, dropping to `+0.748 ± 0.059` at `N=2` and `+0.396 ± 0.025` at `N=6` for $\nu=0.020$), mirroring scalar ramp–cliff physics driven by the background gradient $N w$.

---

## 6. Relation to Literature (All Primary Records Verified)

- **Kaneda & Yamamoto (2021)**, *J. Fluid Mech.* 929, A13, DOI [`10.1017/jfm.2021.815`](https://doi.org/10.1017/jfm.2021.815): perturbative extension of Kolmogorov local equilibrium in shear flow controlled by $\gamma = S(\nu/\langle\varepsilon\rangle)^{1/2}$; here $\gamma_N = N(\nu/\langle\varepsilon_\nu\rangle)^{1/2} = \mathrm{Re}_b^{-1/2}$ plays the analogous control-parameter role for stratification, with $O(\gamma_N^2)$ scaling rolling off sharply above $\gamma_N \sim 0.4$.
- **Gong, Yang, Xu & Pumir (2025)**, *J. Fluid Mech.* 1009, R6, DOI [`10.1017/jfm.2025.176`](https://doi.org/10.1017/jfm.2025.176): ramp–cliff model for persistent odd moments of $\partial_y u$ in sheared flows; our shear-free suite verifies vanishing odd transverse moments and complements this by revealing sign-inverting vertical longitudinal odd moments ($S_3, S_5, S_7$) in strongly stratified turbulence.
- **de Bruyn Kops (2015)**, *J. Fluid Mech.* 775, 436–463, DOI [`10.1017/jfm.2015.274`](https://doi.org/10.1017/jfm.2015.274): forced $\mathrm{Pr}=1$ strongly stratified Boussinesq DNS ($\mathrm{Re}_b = 13, 48, 220$) showing vertical-derivative dominance and departure from Kolmogorov–Oboukhov–Corrsin scaling at lower $\mathrm{Re}_b$; our runs extend into $\mathrm{Re}_b = 0.25\text{--}86.8$ at lower $\mathrm{Re}_\lambda$ with full ensemble uncertainty bars and tensor-invariant statistics.
- **Lefauve & Linden (2022)**, *J. Fluid Mech.* 937, A35, DOI [`10.1017/jfm.2022.21`](https://doi.org/10.1017/jfm.2022.21): energetics, anisotropic dissipation, and mixing parameterizations in stratified inclined duct turbulence.
- **Buaria & Pumir (2022)**, *Phys. Rev. Lett.* 128, 094501, DOI [`10.1103/PhysRevLett.128.094501`](https://doi.org/10.1103/PhysRevLett.128.094501), and **Buaria & Pumir (2026)**, *J. Fluid Mech.* 1034, P1, DOI [`10.1017/jfm.2026.11494`](https://doi.org/10.1017/jfm.2026.11494): vorticity–strain rate dynamics underlying small-scale intermittency and velocity-gradient extremes.
- **Johnson & Wilczek (2024)**, *Annu. Rev. Fluid Mech.* 56, 463–490, DOI [`10.1146/annurev-fluid-121021-031431`](https://doi.org/10.1146/annurev-fluid-121021-031431): multiscale velocity-gradient tensor dynamics and $Q\text{--}R$ topology review.
- **Biferale & Procaccia (2005)**, *Phys. Rep.* 414, 43–164, DOI [`10.1016/j.physrep.2005.04.001`](https://doi.org/10.1016/j.physrep.2005.04.001): $SO(3)$ decomposition framework for anisotropic scaling in turbulence.
- **Brethouwer, Billant, Lindborg & Chomaz (2007)**, *J. Fluid Mech.* 585, 343–368, DOI [`10.1017/s0022112007006854`](https://doi.org/10.1017/s0022112007006854): scaling regimes of strongly stratified turbulence in terms of $\mathrm{Re} F_h^2$ (buoyancy Reynolds number).
- **Smyth & Moum (2000)**, *Phys. Fluids* 12, 1343–1362, DOI [`10.1063/1.870386`](https://doi.org/10.1063/1.870386); **Gargett, Osborn & Nasmyth (1984)**, *J. Fluid Mech.* 144, 231–280, DOI [`10.1017/S0022112084001592`](https://doi.org/10.1017/S0022112084001592); **Itsweire, Koseff, Briggs & Ferziger (1993)**, *J. Phys. Oceanogr.* 23, 1508–1522, DOI [`10.1175/1520-0485(1993)023<1508:tissfi>2.0.co;2`](https://doi.org/10.1175/1520-0485(1993)023<1508:tissfi>2.0.co;2): classical stratified gradient-anisotropy diagnostics and buoyancy-Reynolds-number thresholds.
- **Donzis, Yeung & Sreenivasan (2008)**, *Phys. Fluids* 20, 045108, DOI [`10.1063/1.2907227`](https://doi.org/10.1063/1.2907227): DNS resolution requirements ($k_{\max}\eta$) for dissipation and higher-order gradient statistics.
- **Ashurst, Kerstein, Kerr & Gibson (1987)**, *Phys. Fluids* 30, 2343–2353, DOI [`10.1063/1.866513`](https://doi.org/10.1063/1.866513); **Chong, Perry & Cantwell (1990)**, *Phys. Fluids A* 2, 765–777, DOI [`10.1063/1.857730`](https://doi.org/10.1063/1.857730); **Lund & Rogers (1994)**, *Phys. Fluids* 6, 1838–1847, DOI [`10.1063/1.868440`](https://doi.org/10.1063/1.868440); **Sreenivasan & Antonia (1997)**, *Annu. Rev. Fluid Mech.* 29, 435–472, DOI [`10.1146/annurev.fluid.29.1.435`](https://doi.org/10.1146/annurev.fluid.29.1.435): vorticity–strain alignment, $Q\text{--}R$ topology classification, strain-state parameter $s^*$, and small-scale velocity-gradient phenomenology.
- **Hajiyev, Sefer, Otić, Ari & Ertunç (2026)**, arXiv:[`2611.39090`](https://arxiv.org/abs/2611.39090): Rogallo-extended DNS under general uniform mean velocity gradients highlighting resolution tests of the dissipation tensor.

---

## 7. Remaining Open Questions

1. Dynamical Navier–Stokes derivation of the ramp–cliff width $\sim \eta \mathrm{Re}_\lambda^{1/4}$ and persistent odd moments under imposed mean shear $S \ne 0$ (part (i)).
2. Extension to high-$\mathrm{Re}_\lambda$ ($\gtrsim 200$) stratified turbulence with simultaneous shear and stratification (finite Richardson number), and non-unity Prandtl number ($\mathrm{Pr} \ne 1$).
3. Wall-bounded turbulent channel / boundary-layer odd and higher-order velocity-gradient anisotropy as a function of $y^+$ and $\mathrm{Re}_\tau$.
