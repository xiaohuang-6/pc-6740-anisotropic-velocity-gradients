# Technical Report and Verification Analysis for PC-6740

**Problem:** `PC-006740` — *Anisotropic corrections to dissipative velocity-gradient statistics in sheared and stratified turbulence*
**Claim:** Strictly scoped **partial result** addressing open part **(ii)** (quantitative higher-order velocity-gradient anisotropy in stably stratified turbulence across low-to-moderate $\mathrm{Re}_\lambda = 18.5\text{--}45.4$ and $\mathrm{Re}_b = 0.25\text{--}86.8$) in shear-free, wall-free periodic Boussinesq turbulence with $\mathrm{Pr} = 1$. **Revision 1 scoping update:** Open part **(iii)** claims from the initial submission (a $\gamma_N^2 = 1/\mathrm{Re}_b$ weak-anisotropy scaling law and a $\mathrm{Re}_b \approx 5\text{--}10$ breakdown threshold) are **explicitly withdrawn** (Section 4.3); strongly stratified $N = 6$ runs are **not steady** over $t \in [9.5, 19.0]$ and are reported with time-resolved drifting-window diagnostics (Section 4.1); and positive odd vertical longitudinal moments ($S_{3,LZ}, S_{5,LZ}, S_{7,LZ}$) are restricted strictly to the runs exhibiting them (`case 3`, $N = 6, \nu = 0.009, n = 72, 96$, drifting window; Section 4.2). Open part **(i)**, imposed mean shear, and wall turbulence are not addressed.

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
the transverse components $\partial_z u, \partial_z v, \partial_x w, \partial_y w$ change sign (so all their odd moments vanish identically), whereas $\partial_x u, \partial_y v, \partial_z w$ and $\partial_z \theta$ are invariant (so their odd moments may be nonzero). Consequently, this suite cannot test the sheared ramp–cliff odd moments of $\partial_y u$ (Gong et al. 2025) or channel-flow wall-distance scaling (Kaneda & Yamamoto 2021; open part (i)). It directly probes stably stratified small-scale anisotropy (part (ii)) across $\mathrm{Re}_b \in [0.25, 193]$ and $\mathrm{Re}_\lambda \in [18.5, 87.7]$; part (iii) remains open (Section 4.3).

---

## 2. Forensic Solver Audit, RK3 Budget Fix, and Wave-Damping Discovery

### 2.1 Core discretization verification
Auditing `solve.cpp` and checking `data/solve_fixed.cpp.gz` confirms that:
1. Componentwise $2/3$ dealiasing retains $|k_i| \le k_{\max} = \lfloor (n - 1)/3 \rfloor$ (`15` for $n=48$, `21` for $n=64$, `23` for $n=72$, `31` for $n=96$).
2. Solenoidal projection, conservative flux $-\nabla\cdot(\mathbf{u}\otimes\mathbf{u})$, exact $k_z = 0$ Hermitian conjugate symmetry, and exact discrete Itô stochastic work accounting $\Delta E_{\rm force} = \frac{1}{2}\sum w_k (|\mathbf{u}_k + \delta\mathbf{u}_k|^2 - |\mathbf{u}_k|^2)$ are all exact.
3. **Sign convention (`fam00` shared):** `Pi_below_forcing = -trueLow` measures nonlinear energy flux **leaving** $k < k_f - 0.6 = 1.9$. In all late-time (`t >= 9.5`) `PC-6740` runs, `Pi_below_forcing < 0` (`-0.0039` to `-0.0049` at `n = 96, nu = 0.009`), meaning net energy transfers *into* $k < 1.9$ to balance low-$k$ drag (`0.0025–0.0029`) and low-$k$ viscous dissipation.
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

Using Pope/Donzis–Yeung–Sreenivasan (2008) criteria with $k_{\max} = \lfloor(n-1)/3\rfloor$ and $k_\eta = (\varepsilon_\nu/\nu^3)^{1/4}$ across the late-time averaging window $t \in [9.5, 19.0]$ (15 samples per run, 32 paired realizations per group; quasi-stationary for $N \le 2$ at $\nu = 0.009$, **still drifting upward for $N = 6$** — see Section 4.1):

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
| 3 | 72 | 6.0 | 0.009 | moderate | 1.04 | `1.55e-2` | 0.1748 | 45.2 | 0.5 | 35.20 | 5.307† | 1.308 | -0.5447 | +0.0191† |
| 3 | 96 | 6.0 | 0.009 | moderate | 1.40 | `1.85e-3` | 0.1754 | 45.4 | 0.5 | 35.15 | 5.291† | 1.295 | -0.5467 | +0.0135† |
| 4 | 96 | 0.0 | 0.004 | under | 0.70 | `1.86e-1` | 0.2461 | 59.8 | $\infty$ | 0.00 | 1.001 | 1.000 | -0.4645 | -0.4629 |
| 5 | 96 | 0.5 | 0.004 | under | 0.75 | `1.48e-1` | 0.1913 | 60.1 | 191.3 | 0.81 | 1.059 | 1.002 | -0.4912 | -0.4413 |
| 6 | 96 | 2.0 | 0.004 | under | 0.78 | `1.52e-1` | 0.1591 | 60.0 | 9.9 | 7.10 | 1.789 | 1.309 | -0.5554 | -0.2141 |
| 7 | 96 | 6.0 | 0.004 | under | 0.77 | `6.21e-2` | 0.1665 | 87.2 | 1.2 | 36.06 | 7.666† | 1.570 | -0.6861 | +0.0768† |

*(Under-resolved `n = 72, nu = 0.004` rows omitted for brevity; all 16 groups appear in `summary.json`. †Drifting-window average over $t \in [9.5, 19.0]$, not a steady-state value; see Section 4.1.)*

**Grid-convergence drift (`n = 72 -> 96`):**
- Moderately resolved `cases 0–3`: `dH/dz:H` shifts `-0.3%` to `+0.8%` (note that for `case 3`, this compares two drifting-window averages), `S3_LH` shifts `-0.4%` to `-2.0%`, `F4_LH` shifts `+0.7%` to `+1.6%`, `F4_wx` shifts `+2.2%` to `+4.3%`, `F6_LH` shifts `+3.4%` to `+5.2%`, and `F8_LH` shifts `+7.2%` to `+22.6%` (confirming Donzis, Yeung & Sreenivasan 2008 that 8th-order dissipation/gradient moments require stricter resolution than $k_{\max}/k_\eta \approx 1.4$).
- Under-resolved `cases 4–7`: `dH/dz:H` jumps up to **`+17.4%`** (`case 7`), `S3_LH` shifts **`-12.9%` to `-15.4%`**, `F4_wx` jumps **`+15.3%` to `+26.5%`**, `F6_LH` jumps **`+20.1%` to `+44.3%`**, and `F8_LH` jumps **`+40.5%` to `+94.1%`**. All `nu = 0.004` groups are therefore strictly segregated from quantitative claims.

---

## 4. Stratified Anisotropy, `N = 6` Non-Stationarity, Odd-Moment Comparison, and Withdrawal of Part (iii) Scaling Claims

Averaging over $t \in [9.5, 19.0]$ for `n = 96, nu = 0.009` (32 paired realizations per case; quasi-stationary for `cases 0–2`, **drifting upward for `case 3`**, see Section 4.1):

| Case | $N$ | $\mathrm{Re}_b$ | $\gamma_N$ | $\gamma_N^2$ | `dH/dz:H - 1` | `(ratio-1)/gamma_N^2`* | $S_{3,LH}$ | $S_{3,LZ}$ | $S_{5,LZ}$ | $S_{7,LZ}$ | $F_{4,uz}$ | $F_{4,wx}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0 | $\infty$ | 0.000 | 0.000 | +0.0029±0.0035 | — | -0.5038±0.0027 | -0.5056±0.0039 | -6.691±0.079 | -119.69±2.84 | 5.228±0.020 | 5.201±0.018 |
| 1 | 0.5 | 86.83 | 0.107 | 0.0115 | +0.0686±0.0047 | 5.96 | -0.5264±0.0026 | -0.4458±0.0028 | -5.769±0.061 | -98.37±2.35 | 5.137±0.028 | 5.257±0.025 |
| 2 | 2.0 | 4.60 | 0.466 | 0.2172 | +0.9585±0.0183 | 4.41 | -0.6541±0.0037 | -0.0939±0.0042 | -1.069±0.063 | -16.99±1.42 | 4.607±0.021 | 5.727±0.025 |
| 3† | 6.0 | 0.54 | 1.359 | 1.8467 | +4.2910±0.1166† | 2.32† | -0.5467±0.0047 | **+0.0135±0.0044†** | **+0.531±0.100†** | **+19.52±4.42†** | 4.042±0.025 | 5.810±0.056 |

*\*Descriptive ratio only; $\gamma_N \equiv N(\nu/\langle\varepsilon_\nu\rangle)^{1/2} = \mathrm{Re}_b^{-1/2}$ is reported strictly as a dimensionless diagnostic, NOT as a validated weak-anisotropy scaling law (withdrawn in Section 4.3). †Drifting-window average over $t \in [9.5, 19.0]$, NOT a steady-state value (Section 4.1); positive $S_{3,LZ}, S_{5,LZ}, S_{7,LZ}$ are restricted to `case 3` (`n = 72, 96`) and are NOT seen in the `n = 64` `N = 6` runs (Section 4.2).*

Robust `case 0 -> 3` empirical signatures within this `n = 96, nu = 0.009` suite (consistent qualitatively with Gargett, Osborn & Nasmyth 1984; Itsweire et al. 1993; Smyth & Moum 2000; Brethouwer et al. 2007; de Bruyn Kops 2015):
- **Opposite intermittency evolution of $\partial_z u$ vs. $\partial_x w$:** Vertical shear of horizontal velocity ($\partial_z u, \partial_z v$) becomes *less* intermittent with stratification (`F4_uz: 5.228 -> 4.042`, `F6_uz: 73.03 -> 34.17`) as pancake layers make vertical shear more space-filling, whereas horizontal shear of vertical velocity ($\partial_x w, \partial_y w$) becomes *more* intermittent (`F4_wx: 5.201 -> 5.810`, `F6_wx: 70.41 -> 114.32`).
- **Symmetry null check:** Pair-averaged reflection-odd transverse skewness values `S3_uy, S3_uz, S3_wx` remain within statistical noise of zero (`|S3| <= 0.014` in `case 3`: `-0.0139 ± 0.0056`, `-0.0062 ± 0.0083`, `-0.0123 ± 0.0057`).

### 4.1 Time-resolved non-stationarity at `N = 6` (`case 3, n = 96`, `t = 9.5–19.0`)

The `N = 6` simulations **do not reach a stationary state** by `t = 9.5`. Accordingly, **`dH/dz:dH/dH = 5.2910 ± 0.1166`** for `case 3, n = 96, nu = 0.009` is an **average over a drifting window (`t = 9.5–19.0`)**, not a steady-state value. Over the 15 samples in `[9.5, 19.0]` (32 paired realizations), `dH/dz:dH/dH` climbs steadily from **`4.8535 ± 0.1308`** (`t = 9.5–11.5`) to **`5.7417 ± 0.1773`** (`t = 17.5–19.0`), with a paired late-minus-early half difference (`first 8 [9.50–14.25]` vs. `last 7 [14.93–19.00]`) of **`+0.5568 ± 0.1024`** (`+0.56 ± 0.10`, `5.4σ`; for comparison, `first 7 vs. last 8` gives `+0.5502 ± 0.1019` and `first 7 vs. last 7` gives `+0.5897 ± 0.1083`). `Ek`, `eps_nu`, `S3_LZ`, `S5_LZ`, and `S7_LZ` drift upward simultaneously over the same window:

| Window | Sample times $t$ | `dH/dz:H` (mean ± SEM) | $S_{3,LZ}$ | $S_{5,LZ}$ | $S_{7,LZ}$ |
|---|---|---:|---:|---:|---:|
| `[9.5, 11.5]` | 9.50, 10.18, 10.86 | **4.8535 ± 0.1308** | +0.0001 ± 0.0077 | +0.212 ± 0.172 | +6.38 ± 7.21 |
| `[12.0, 14.0]` | 12.21, 12.89, 13.57 | **5.2024 ± 0.1166** | +0.0122 ± 0.0061 | +0.493 ± 0.172 | +18.32 ± 8.51 |
| `[14.25, 17.0]` | 14.25, 14.93, 15.61, 16.29, 16.96 | **5.4627 ± 0.1299** | +0.0133 ± 0.0077 | +0.590 ± 0.186 | +24.25 ± 8.01 |
| `[17.5, 19.0]` | 17.64, 18.32, 19.00 | **5.7417 ± 0.1773** | +0.0286 ± 0.0086 | +0.822 ± 0.185 | +28.58 ± 9.14 |
| First half (`n=8`) | `9.50–14.25` | 5.0430 ± 0.1118 | +0.0060 ± 0.0051 | +0.339 ± 0.112 | +11.74 ± 4.82 |
| Second half (`n=7`) | `14.93–19.00` | 5.5998 ± 0.1457 | +0.0225 ± 0.0065 | +0.756 ± 0.147 | +28.72 ± 6.77 |
| **Paired late − early** | `last 7 − first 8` | **`+0.5568 ± 0.1024`** | **`+0.0165 ± 0.0075`** | **`+0.418 ± 0.162`** | **`+16.98 ± 7.51`** |

Full 15-point time series for `case 3, n = 96` (`N = 6, nu = 0.009`, 32 realizations):

| $t$ | `dH/dz:H` | $E_k$ | $\varepsilon_\nu$ | $\mathrm{Re}_b$ | $S_{3,LZ}$ | $S_{5,LZ}$ | $S_{7,LZ}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9.50 | 4.7589±0.1208 | 0.6616 | 0.1691 | 0.522 | -0.0071±0.0146 | +0.068±0.301 | +0.49±13.42 |
| 10.18 | 4.8729±0.1406 | 0.6739 | 0.1711 | 0.528 | +0.0022±0.0122 | +0.256±0.207 | +8.09±5.00 |
| 10.86 | 4.9589±0.1506 | 0.6676 | 0.1717 | 0.530 | +0.0023±0.0130 | +0.238±0.310 | +8.76±13.10 |
| 11.54 | 4.9546±0.1192 | 0.6909 | 0.1743 | 0.538 | +0.0148±0.0173 | +0.514±0.315 | +15.46±8.56 |
| 12.21 | 5.1474±0.1417 | 0.6910 | 0.1746 | 0.539 | -0.0054±0.0149 | +0.350±0.345 | +19.34±13.66 |
| 12.89 | 5.1571±0.1173 | 0.7010 | 0.1768 | 0.546 | +0.0359±0.0159 | +0.829±0.330 | +25.60±12.97 |
| 13.57 | 5.3324±0.1201 | 0.6979 | 0.1755 | 0.542 | +0.0039±0.0130 | +0.176±0.307 | +4.02±11.69 |
| 14.25 | 5.3123±0.1409 | 0.6912 | 0.1740 | 0.537 | -0.0026±0.0133 | +0.197±0.215 | +10.41±6.35 |
| 14.93 | 5.4050±0.1408 | 0.7098 | 0.1770 | 0.546 | +0.0313±0.0164 | +0.857±0.355 | +27.41±12.33 |
| 15.61 | 5.5462±0.1706 | 0.6932 | 0.1752 | 0.541 | +0.0152±0.0167 | +0.810±0.455 | +37.70±24.19 |
| 16.29 | 5.5171±0.1364 | 0.7064 | 0.1771 | 0.547 | +0.0096±0.0131 | +0.629±0.374 | +29.52±17.51 |
| 16.96 | 5.5979±0.1415 | 0.7158 | 0.1787 | 0.552 | +0.0116±0.0133 | +0.369±0.215 | +11.15±5.21 |
| 17.64 | 5.7805±0.1993 | 0.7221 | 0.1792 | 0.553 | +0.0258±0.0126 | +0.681±0.236 | +19.00±7.91 |
| 18.32 | 5.6667±0.1706 | 0.7226 | 0.1777 | 0.548 | +0.0284±0.0135 | +0.608±0.223 | +15.62±5.48 |
| 19.00 | 5.7991±0.1827 | 0.7406 | 0.1797 | 0.555 | +0.0296±0.0146 | +1.120±0.440 | +48.95±24.62 |

**Drift comparison across all other groups (`last 7 − first 8` for `orig`; `last 4 − first 4` for `n = 64`):**
- `N <= 2` at `n = 96, nu = 0.009` are quasi-stationary within noise: `d(dH/dz:H) = +0.0090 ± 0.0096` (`case 0, N = 0`), `-0.0007 ± 0.0126` (`case 1, N = 0.5`), `-0.0001 ± 0.0179` (`case 2, N = 2.0`).
- Other `N = 6` runs also drift upward except `case 13` (where noise dominates the 4-run ensemble): `case 3, n = 72` (`4.9945 ± 0.1211` at `9.5–11.5` $\to$ `5.7109 ± 0.1349` at `17.5–19.0`, paired `+0.4321 ± 0.0901`, `dEk = +0.0490 ± 0.0089`), excluded under-resolved `case 7, n = 96` (`+0.8208 ± 0.1165`), `case 17, n = 64, nu = 0.012` (`+0.3346 ± 0.0131`, 2 reps; `dS3_LZ = -0.0573 ± 0.0208`), and `case 13, n = 64, nu = 0.020` (`+0.0317 ± 0.1107`, 4 reps; `dEk = +0.0258 ± 0.0066`). Extending `N = 6` runs beyond `t = 19` until gradient statistics level off remains open future work.

### 4.2 Side-by-side `N = 6` vertical longitudinal odd moments (`n = 64` vs. `n = 72, 96`)

The positive sign of $S_{3,LZ}, S_{5,LZ}, S_{7,LZ}$ at `N = 6` is **NOT** seen in our `n = 64` ensembles. All `N = 6` groups with $k_{\max}/k_\eta \ge 1.0$ compare side by side as follows:

| Group | $n, \nu$ | Reps | $k_{\max}/k_\eta$ | $\mathrm{Re}_\lambda$ | $\mathrm{Re}_b$ | `dH/dz:H` | $S_{3,LZ}$ (pos/total) | $S_{5,LZ}$ (pos/total) | $S_{7,LZ}$ (pos/total) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `case 13` (strict) | 64, 0.020 | 4 | 1.710 | 21.1 | 0.254 | 2.614±0.095 | **-0.0175±0.0135** (2/4) | **-0.118±0.231** (2/4) | -1.84±4.80 (2/4) |
| `case 17` (mod, drift) | 64, 0.012 | 2 | 1.183 | 33.8 | 0.398 | 4.005±0.107† | **-0.0133±0.0004‡** (0/2) | **-0.054±0.148** (1/2) | +2.78±5.29 (1/2) |
| `case 3` (mod, drift) | 72, 0.009 | 32 | 1.040 | 45.2 | 0.540 | 5.307±0.109† | **+0.0191±0.0031** (27/32) | **+0.510±0.056** (29/32) | +14.43±1.81 (30/32) |
| `case 3` (mod, drift) | 96, 0.009 | 32 | 1.401 | 45.4 | 0.542 | 5.291±0.117† | **+0.0135±0.0044** (22/32) | **+0.531±0.100** (25/32) | +19.52±4.42 (26/32) |

*Per-realization `n = 64` values: `case 13` `S3_LZ = [+0.0110, -0.0392, -0.0420, +0.0002]`, `S5_LZ = [+0.344, -0.461, -0.567, +0.213]`, `S7_LZ = [+6.14, -8.95, -11.27, +6.73]`; `case 17` `S3_LZ = [-0.0129, -0.0137]`, `S5_LZ = [+0.094, -0.202]`, `S7_LZ = [+8.06, -2.51]`. †Drifting-window average over $t \in [9.5, 19.0]$. ‡With only 2 realizations, `±0.0004` is the half-range of two nearly coincident draws and severely underestimates true sampling uncertainty.*

**Why the `n = 64` and `n = 72, 96` signs differ (confounded factors):**
1. **Co-varied $\mathrm{Re}_\lambda$ and $\mathrm{Re}_b$:** Because forcing and $N = 6$ are held fixed while $\nu$ drops (`0.020 -> 0.012 -> 0.009`), $\mathrm{Re}_\lambda$ (`21.1 -> 33.8 -> 45.4`) and $\mathrm{Re}_b$ (`0.254 -> 0.398 -> 0.542`) increase together with `dH/dz:H` (`2.61 -> 4.01 -> 5.29`). If sign inversion requires higher $\mathrm{Re}_\lambda$ (stronger gradient intermittency) or a higher $\mathrm{Re}_b$ regime, `cases 13` and `17` sit below that crossover — though the present dataset cannot separate $\mathrm{Re}_\lambda$ from $\mathrm{Re}_b$.
2. **Ensemble size and sampling variance:** `n = 64` has only `4` (`nu = 0.020`) and `2` (`nu = 0.012`) realizations (`8` samples/run in `t >= 9.5`), versus `32` realizations (`15` samples/run) at `n = 72, 96`. Two of four `case 13` runs actually have positive `S3_LZ` and `S5_LZ`, so its mean differs from zero by `-1.29σ` (`S3_LZ`) and `-0.51σ` (`S5_LZ`), and from `case 3, n = 96` by Welch `2.18σ` (`S3_LZ`), `2.58σ` (`S5_LZ`), and `3.27σ` (`S7_LZ`). For `case 17` (`n_rep = 2`), `S5_LZ` is `-0.36σ` from zero (`3.28σ` below `case 3`), while `S3_LZ`'s apparent `6.04σ` gap vs. `case 3` is fragile because of the 2-run SEM (`0.0004`). Thus ensemble size alone cannot be ruled out for `S3_LZ` in `case 13`, though the consistent `2.6–3.3σ` separation in `S5_LZ` and `S7_LZ` points toward a real parameter ($\mathrm{Re}_\lambda$/$\mathrm{Re}_b$) or drift difference that warrants larger `n = 64` ensembles.
3. **Non-stationarity and resolution:** `case 3` (`n = 72, 96`) drifts *upward* in `S3_LZ, S5_LZ, S7_LZ` during $t \in [9.5, 19.0]$ (in `case 3, n = 96`, `S3_LZ` starts at `+0.0001 ± 0.0077` in `[9.5, 11.5]` and rises to `+0.0286 ± 0.0086` in `[17.5, 19.0]`), whereas `case 17` shifts downward (`-0.0573 ± 0.0208` across its 2 runs) and `case 13` is stationary within noise. Note also that `case 3` at `n = 72` ($k_{\max}/k_\eta = 1.04$) and `n = 96` ($1.40$) agree closely (`+0.0191` vs. `+0.0135` in `S3_LZ`, `+0.510` vs. `+0.531` in `S5_LZ`), arguing against pure grid under-resolution as the sole cause of the positive sign in `case 3`.

**Restricted claim:** We restrict the positive odd-moment sign-inversion claim **strictly to the moderately resolved, drifting-window `N = 6, nu = 0.009` runs (`case 3` at `n = 72, 96`, $\mathrm{Re}_\lambda \approx 45.2\text{--}45.4$, $\mathrm{Re}_b \approx 0.54$, $t \in [9.5, 19.0]$)**. *(For completeness, excluded under-resolved `case 7` at `N = 6, nu = 0.004, k_max/k_eta = 0.57–0.77` also shows positive `S3_LZ = +0.077, S5_LZ = +1.37, S7_LZ = +30.7` at `n = 96`, but is excluded from quantitative claims due to severe under-resolution.)* We do **not** claim sign inversion as a general feature of $N = 6$ or low-$\mathrm{Re}_b$ turbulence.

### 4.3 Explicit withdrawal of $\gamma_N^2 = 1/\mathrm{Re}_b$ scaling and $\mathrm{Re}_b \approx 5\text{--}10$ breakdown threshold (open part (iii))

In Revision 1, we **explicitly withdraw** both:
1. the claim that `dH/dz:dH/dH - 1` obeys a weak-anisotropy $\gamma_N^2 = 1/\mathrm{Re}_b$ scaling, and
2. the claim of a breakdown threshold at $\mathrm{Re}_b \approx 5\text{--}10$ ($\gamma_N \approx 0.3\text{--}0.5$)

as an answer to open part **(iii)**. Two direct features of our own dataset refute those claims:

**1. Failure of $1/\mathrm{Re}_b$ scaling at fixed $N = 0.5$:** Across all groups with $k_{\max}/k_\eta \ge 1.0$ at fixed $N = 0.5$, $\mathrm{Re}_b$ rises by **`2.22×`** (`39.17 -> 61.48 -> 86.83`), yet the excess `dH/dz:dH/dH - 1` **does not fall as $1/\mathrm{Re}_b$** — it stays flat at **`0.073, 0.059, 0.069`**, causing `(ratio - 1)/gamma_N^2` to *more than double* from `2.85 ± 0.85` to `5.96 ± 0.40` (while $\mathrm{Re}_\lambda$ simultaneously rises from `18.5` to `35.5`, and $\varepsilon_\nu \approx 0.185\text{--}0.196$ stays nearly constant):

| Source & case | $n, \nu$ | $N$ | $k_{\max}/k_\eta$ | $\mathrm{Re}_\lambda$ | $\mathrm{Re}_b$ | $\gamma_N^2 = 1/\mathrm{Re}_b$ | `dH/dz:H - 1` | `(ratio-1)/gamma_N^2` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `res case 13` (strict) | 64, 0.020 | 6.0 | 1.710 | 21.1 | **0.254** | 3.943 | +1.6144±0.0951 | 0.41 |
| `res case 17` (mod, drift) | 64, 0.012 | 6.0 | 1.183 | 33.8 | **0.398** | 2.515 | +3.0054±0.1069† | 1.20† |
| `orig case 3` (mod, drift) | 72, 0.009 | 6.0 | 1.040 | 45.2 | **0.540** | 1.852 | +4.3073±0.1089† | 2.32† |
| `orig case 3` (mod, drift) | 96, 0.009 | 6.0 | 1.401 | 45.4 | **0.542** | 1.847 | +4.2910±0.1166† | 2.32† |
| `res case 12` (strict) | 64, 0.020 | 2.0 | 1.739 | 18.6 | **2.132** | 0.469 | +0.6468±0.0297 | 1.38 |
| `res case 16` (mod) | 64, 0.012 | 2.0 | 1.202 | 28.4 | **3.358** | 0.298 | +0.8635±0.0331 | 2.90 |
| `orig case 2` (mod) | 72, 0.009 | 2.0 | 1.054 | 35.4 | **4.599** | 0.217 | +0.9465±0.0184 | 4.35 |
| `orig case 2` (mod) | 96, 0.009 | 2.0 | 1.420 | 35.2 | **4.604** | 0.217 | +0.9585±0.0183 | 4.41 |
| *— Resolved-data gap —* | — | — | — | — | ***(4.60, 39.17)*** | — | ***0 groups*** | — |
| `res case 11` (strict) | 64, 0.020 | 0.5 | 1.681 | 18.5 | **39.17** | 0.0255 | **+0.0728±0.0217** (`0.073`) | 2.85±0.85 |
| `res case 15` (mod) | 64, 0.012 | 0.5 | 1.163 | 28.9 | **61.48** | 0.0163 | **+0.0593±0.0068** (`0.059`) | 3.65±0.42 |
| `orig case 1` (mod) | 96, 0.009 | 0.5 | 1.363 | 35.5 | **86.83** | 0.0115 | **+0.0686±0.0047** (`0.069`) | 5.96±0.40 |
| `orig case 1` (mod) | 72, 0.009 | 0.5 | 1.011 | 35.6 | **86.85** | 0.0115 | **+0.0596±0.0063** (`0.060`) | 5.18±0.55 |

*(†Drifting-window average over $t \in [9.5, 19.0]$.)*

**2. Unsampled resolved-data gap:** As the table above makes explicit, **no group with $k_{\max}/k_\eta \ge 1.0$ lies between $\mathrm{Re}_b = 4.60$ and $\mathrm{Re}_b = 39.17$** (the only run in that range is under-resolved `case 6`, `nu = 0.004`, $\mathrm{Re}_b = 9.94$ at $k_{\max}/k_\eta = 0.78$). Addressing open part (iii) rigorously would require adequately resolved runs spanning $\mathrm{Re}_b \in (4.6, 39.2)$ together with a factorial parameter sweep separating the effects of $\mathrm{Re}_b$, $N$, and $\mathrm{Re}_\lambda$. Accordingly, this submission addresses **open part (ii) only**; open part (iii) remains open.

---

## 5. Strictly Resolved `n = 64` `solve_fixed` Ensemble: Tensor Invariants and Topology

To obtain strictly resolved ($k_{\max}/k_\eta \ge 1.5$) data and measure the full velocity-gradient tensor $A_{ij} = \partial_j u_i$, we ran 24 `solve_fixed.cpp.gz` simulations at $n = 64$ ($k_{\max} = 21, T = 19.0, \Delta t_{\max} = 0.0125$, averaging window $t \in [9.5, 19.0]$, 8 samples/run; note upward drift in `case 17` at `N = 6, nu = 0.012`, Section 4.1): 16 strictly resolved runs at $\nu = 0.020$ (`cases 10–13`, 4 reps each, $k_{\max}/k_\eta = 1.596\text{--}1.739$, `tail_k2Eu = 5.80e-4` to `2.56e-3`) and 8 moderately resolved runs at $\nu = 0.012$ (`cases 14–17`, 2 reps each, $k_{\max}/k_\eta = 1.104\text{--}1.202$). *(For the side-by-side `N = 6` vertical odd-moment comparison $S_{3,LZ}, S_{5,LZ}, S_{7,LZ}$ against `n = 72, 96`, see Section 4.2.)*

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
5. **Two-parameter dependence ($\mathrm{Re}_b$ and $\mathrm{Re}_\lambda$):** At comparable $\mathrm{Re}_b \approx 0.25\text{--}0.54$ (`N = 6`), `dH/dz:H` increases strongly with $\mathrm{Re}_\lambda$: `2.614` ($\mathrm{Re}_\lambda = 21.1$, `case 13`) $\to$ `4.005`† ($\mathrm{Re}_\lambda = 33.8$, `case 17`, drifting `+0.33 ± 0.01`) $\to$ `5.291`† ($\mathrm{Re}_\lambda = 45.4$, `case 3 n=96`, drifting-window average rising `4.85 -> 5.74`, Section 4.1), confirming that $\mathrm{Re}_b$ alone does not collapse the gradient-anisotropy ratio at low-to-moderate $\mathrm{Re}_\lambda$ (see also fixed-$N = 0.5$ in Section 4.3).
6. **Positive vertical buoyancy-gradient skewness:** Consistent with Boussinesq symmetry ($\partial_z\theta \to +\partial_z\theta$), $S_{3,z}(\theta)$ is strongly positive and *largest* at weak stratification (`+1.261 ± 0.023` at `N=0.5`, dropping to `+0.748 ± 0.059` at `N=2` and `+0.396 ± 0.025` at `N=6` for $\nu=0.020$), mirroring scalar ramp–cliff physics driven by the background gradient $N w$.

---

## 6. Relation to Literature (All Primary Records Verified)

- **Kaneda & Yamamoto (2021)**, *J. Fluid Mech.* 929, A13, DOI [`10.1017/jfm.2021.815`](https://doi.org/10.1017/jfm.2021.815): perturbative extension of Kolmogorov local equilibrium in shear flow controlled by $\gamma = S(\nu/\langle\varepsilon\rangle)^{1/2}$; here $\gamma_N = N(\nu/\langle\varepsilon_\nu\rangle)^{1/2} = \mathrm{Re}_b^{-1/2}$ is defined as the analogous dimensionless parameter for stratification, though our fixed-$N = 0.5$ runs show that pure $O(\gamma_N^2) = O(1/\mathrm{Re}_b)$ scaling does **not** hold across co-varied $(\mathrm{Re}_b, \mathrm{Re}_\lambda)$ (withdrawn as part (iii) answer in Section 4.3).
- **Gong, Yang, Xu & Pumir (2025)**, *J. Fluid Mech.* 1009, R6, DOI [`10.1017/jfm.2025.176`](https://doi.org/10.1017/jfm.2025.176): ramp–cliff model for persistent odd moments of $\partial_y u$ in sheared flows; our shear-free suite verifies vanishing odd transverse moments and complements this by documenting positive vertical longitudinal odd moments ($S_3, S_5, S_7$) specifically in the drifting-window `case 3` (`N = 6, nu = 0.009, n = 72, 96`) runs (not seen in `n = 64` `cases 13, 17`; Section 4.2).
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

1. **Open part (iii) — scaling law and breakdown threshold:** Adequately resolved ($k_{\max}/k_\eta \ge 1.5$) simulations filling the $\mathrm{Re}_b \in (4.60, 39.17)$ gap and independently separating $\mathrm{Re}_b$, $N$, and $\mathrm{Re}_\lambda$, plus longer `N = 6` integrations past $t = 19$ until gradient ratios reach statistical stationarity and larger `n = 64` ensembles to pin down the sign transition in $S_{3,LZ}, S_{5,LZ}$.
2. Dynamical Navier–Stokes derivation of the ramp–cliff width $\sim \eta \mathrm{Re}_\lambda^{1/4}$ and persistent odd moments under imposed mean shear $S \ne 0$ (part (i)).
3. Extension to high-$\mathrm{Re}_\lambda$ ($\gtrsim 200$) stratified turbulence with simultaneous shear and stratification (finite Richardson number), and non-unity Prandtl number ($\mathrm{Pr} \ne 1$).
4. Wall-bounded turbulent channel / boundary-layer odd and higher-order velocity-gradient anisotropy as a function of $y^+$ and $\mathrm{Re}_\tau$.
