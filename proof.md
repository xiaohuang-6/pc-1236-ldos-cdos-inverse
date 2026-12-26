# Identifiability, Evanescent Ill-Conditioning, and Born-Series Bounds for Recovering Bulk Structural Statistics from Near-Field LDOS and CDOS Measurements (`PC-1236`)

**Problem:** [PC-1236 · Inferring bulk structural statistics from near-field LDOS and CDOS measurements](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001236) (`PC-001236`)
**Claim type:** `partial result`
**Primary review anchor:** K. Vynck, R. Pierrat, R. Carminati, L. S. Froufe-Pérez, F. Scheffold, R. Sapienza, S. Vignolini, and J. J. Sáenz, *Light in correlated disordered media*, Rev. Mod. Phys. **95**, 045003 (2023), [`arXiv:2106.13892v2`](https://arxiv.org/abs/2106.13892v2) (Secs. V.3.2, V.4, VII.3, Appendix D).

---

## Executive Summary & Scope

This work establishes a self-contained analytical and computer-certified framework answering which subwavelength bulk structural features of a **lossless, transparent disordered dielectric** can and cannot be recovered from single-point local density of states (LDOS) and two-point cross density of states (CDOS) measurements, accompanied by a verbatim mathematical audit of five primary open-access references cited in Vynck et al. (2023):

1. **Theorem 1 (Evanescent Weyl Kernel, Cauchy–Gram Ill-Conditioning, Lambert-$W$ Ceiling, and Parity Degeneracy):** Proves the exact 2D Hankel transforms underlying Vynck et al. (2023) Eqs. (140)–(141) and the half-space quasistatic Born kernel; proves the exact rational Cauchy–Gram determinant $\det[1/(2(z_i+z_j))]$ for $N = 2, 4, 6, 8$ ($\kappa_2(G_6) = 4.94944680 \times 10^8$); certifies the exact Lambert-$W$ resolution ceiling $q_{\max}(\eta, z)\, z = -W_{-1}(-\eta^{1/2}/e)$ (improving dynamic range by $10^6\times$ from $\eta = 10^{-6}$ to $10^{-12}$ raises $q_{\max} z$ by only $1.728497\times$); and proves mirror-parity invariance of axis-aligned single-point LDOS vs. exact sign reversal in two-point cross-polarized CDOS.
2. **Theorem 2 (Born-Series Cancellation, Exact Full-Wave Cavity-Excluded Green's FT, $S(q)$ Sensitivity Kernels, and Realizable Non-Identifiability):** Proves verbatim that Leseur et al. (2017) Eq. (16) is exact and that in the **first-order Born** expansion for a lossless dipole scatterer, all $x^{-4}, x^{-3}, x^{-2}, x^{-1}, x^0$ terms cancel identically in the orientation-averaged LDOS, leaving $+\frac{11}{30\pi}\frac{\alpha_0 k_0^2}{R}$, whereas projected dipoles retain an $O(\alpha_0 R^{-3}) P_2(\cos\theta)$ linear shift; derives the **exact full-wave retarded Fourier transform** $\mathbf{F}(\mathbf{p}; k_0, R_0)$ of $\mathbf{G}_0(\mathbf{r}; k_0)\mathbf{1}_{|\mathbf{r}|>R_0}$ valid for all complex $k_0$ ($\operatorname{Im} k_0 > 0$) and all $p \neq k_0$; proves the exact quasistatic structure-factor kernel $W_{\mathrm{LDOS}}^{\mathrm{qs}}(q; R_0) = 2[j_1(q R_0)/(q R_0)]^2$ with closed-form antiderivative, stealthy hyperuniform suppression $\sim 3/(\pi K R_0)$, and five certified blind wavenumbers $\tan(u_m) = u_m$; and constructs an explicit smooth $C^\infty$-bump perturbation $\delta S(q)$ strictly supported above $2 k_0$ ($0.7062 \le S(q)$, $|h(r)| \le 0.568859 < 1$) that leaves $\ell_s$, $\ell^*$, and single-point mean LDOS identically unchanged while separating two-point CDOS cleanly.
3. **Theorem 3 (Passive/Reciprocal PSD Cone, 3-Point CDOS Inequality, Coupled-Dipole Verification, and Riboli Convolution Theorem):** Proves the reciprocal passive PSD matrix cone and the 3-point determinant inequality $1 - c_{12}^2 - c_{13}^2 - c_{23}^2 + 2 c_{12} c_{13} c_{23} \ge 0$; verifies exact 3D longitudinal/transverse vacuum CDOS connectivities; validates full-wave 16-dipole multiple scattering with exact optical-theorem power conservation (`3.331e-16`); and verifies both Riboli et al. (2017) Eq. (S10) normalization (`1.488e-24`) and Eq. (S11) 2D convolution theorem (`0.000e+00`).
4. **Theorem 4 (Verbatim Literature Audit):** Confirms exact published formulas and proves five concrete published discrepancies (plus one minor notation typo) across Leseur et al. (2017), de Sousa et al. (2016), and Canaguier-Durand et al. (2019).

**Honest scope boundaries.** This is a **partial result**. It does *not* solve the full nonlinear multiple-scattering inverse problem for arbitrary dense, high-index ($k\ell^* \sim 1$) 3D dielectrics, does *not* replace three-body correlations $g_3(\mathbf{r}_1, \mathbf{r}_n, \mathbf{r}_m)$ when scatterer diameter $a \sim R_0$, and does *not* prove full canonical point-process realizability beyond the necessary conditions $S(q) \ge 0$ and $g_2(r) \ge 0$ for the smooth-bump non-identifiability witness. All results explicitly distinguish exact operator theorems, perturbative Born/hole-correction results, and open questions.

**Independence from concurrent submission `#9096`.** Live GitHub inspection of `OpenRSI-Foundation/physics-commons` (`--state all`) found zero prior `xiaohuang-6` submissions for `PC-1236` and one concurrent independent open submission (`#9096` by `DelicateNorman`), which analyzes a specific registered cubic-lattice dimer-mark model with bounded absolute-unit error. This work does **not** build on `#9096` and addresses the general continuum/discrete inverse-problem structure, evanescent-kernel ill-conditioning, $S(q)$ nullspaces, and primary literature audit.

---

## Theorem 1 — Evanescent Weyl Kernels, Cauchy–Gram Ill-Conditioning, Lambert-$W$ Ceiling, and Parity Degeneracy

### 1(a) Exact 2D Hankel / Weyl Identities and Half-Space Quasistatic Born Kernel

Consider a statistically stationary, lossless dielectric half-space occupying $z' \le 0$ with permittivity $\epsilon(\mathbf{r}) = \epsilon_b + \Delta\epsilon(\mathbf{r}_\parallel, z')$, probed by electric dipole emitters at height $z > 0$ in vacuum ($\epsilon = 1$). The linearized Lippmann–Schwinger (first-order Born) perturbation to the electric dyadic Green tensor is

$$
\delta \mathbf{G}(\mathbf{r}_1, \mathbf{r}_2, \omega) = k_0^2 \int_{z' \le 0} \Delta\epsilon(\mathbf{r}_\parallel', z')\, \mathbf{G}_0(\mathbf{r}_1, \mathbf{r}', \omega)\, \mathbf{G}_0(\mathbf{r}', \mathbf{r}_2, \omega)\, d^2 r_\parallel'\, dz'.
$$

In the quasistatic regime ($k_0 |z_i - z'| \ll 1$, transverse wavenumber $q = |\mathbf{q}_\parallel| \gg k_0$), the scalar Coulomb propagator has the 2D Weyl representation

$$
\frac{1}{4\pi \sqrt{|\mathbf{x} - \mathbf{x}'|^2 + (z - z')^2}} = \int_{\mathbb{R}^2} \frac{d^2 q}{(2\pi)^2}\, \frac{e^{i\mathbf{q}\cdot(\mathbf{x}-\mathbf{x}') - q(z - z')}}{2 q} \qquad (z > z').
$$

Applying $-\nabla_{\mathbf{r}} \nabla_{\mathbf{r}'}$ assigns the vector factor $(i\mathbf{q}, -q)$ at the source and $(-i\mathbf{q}, -q)$ at the scatterer, so for a vertical ($z$-aligned) dipole pair at $(\mathbf{x}_1, z_1)$ and $(\mathbf{x}_2, z_2)$ the perturbation kernel carries the exact exponential damping $e^{-q(z_1 + z_2 - 2z')}$:

- **Uniform-perturbation cross-check ($\epsilon_b = 1$, $\Delta\epsilon = \text{const}$):** The exact electrostatic Fresnel reflection coefficient $r_p^{\mathrm{qs}}(\epsilon_b) = (\epsilon_b - 1)/(\epsilon_b + 1)$ satisfies

  $$
  \frac{dr_p^{\mathrm{qs}}}{d\epsilon_b} = \frac{2}{(\epsilon_b + 1)^2} \Big|_{\epsilon_b = 1} = \frac{1}{2}.
  $$

  Integrating the 2D Born kernel over $z' \in (-\infty, 0]$ yields $\int_{-\infty}^0 e^{2qz'}\, dz' = (2q)^{-1}$, and at $\mathbf{r}_1 = \mathbf{r}_2 = (0, z)$ gives

  $$
  \frac{1}{2\pi} \int_0^\infty q\, dq \left(\frac{q}{2}\right) e^{-2qz} \left(\frac{1}{2q}\right) = \frac{1}{8\pi} \int_0^\infty q\, e^{-2qz}\, dq = \frac{1}{32\pi z^3} = \frac{1/2}{16\pi z^3},
  $$

  matching the image-dipole reflection $G_{zz}^{\mathrm{ref}} = r_p^{\mathrm{qs}} / (16\pi k_0^2 z^3)$ exactly (verified in 60-dps `mpmath` to residual `0.000e+00`, with the exact factor $1/2$ for parallel dipoles $G_{xx}^{\mathrm{ref}} = G_{yy}^{\mathrm{ref}} = \frac{1}{2} G_{zz}^{\mathrm{ref}}$). Note that for a uniform lossless dielectric shift $\Delta\epsilon$, this quasistatic image contribution enters $\operatorname{Re} \mathbf{G}$, while spatial permittivity fluctuations $\Delta\epsilon$ enter near-field speckles and second-order radiative/CDOS correlations through the same Weyl factor $e^{-q(z_1 + z_2 - 2z')}$.

- **Verification of Vynck et al. (2023) Eqs. (140)–(141):** Using $\int_0^\infty q J_0(q\rho) e^{-2qz}\, dq = 2z / (\rho^2 + 4z^2)^{3/2}$ and differentiating once with respect to $z$ gives the exact 2D Hankel identity matching Vynck et al. (2023) Eq. (140) ($\ell_c \ll z \ll \lambda$):

  $$
  4 z^3 \int_0^\infty q^2 e^{-2qz} J_0(q\rho)\, dq = \frac{1 - \rho^2/(8z^2)}{[1 + \rho^2/(4z^2)]^{5/2}},
  $$

  verified at $\rho/z \in \{0, 0.5, 1, 2\}$ in 60-dps `mpmath` with maximum absolute error `9.723e-63`. In the extreme near field ($\ell_c \simeq z \ll \lambda$), replacing the exponential cutoff $e^{-2qz}$ by a Gaussian structural correlation filter $e^{-q^2 \ell_c^2 / 4}$ with the identical $q^2$ dipole-surface prefactor yields Vynck et al. (2023) Eq. (141):

  $$
  \frac{\ell_c^3}{2\sqrt{\pi}} \int_0^\infty q^2 e^{-q^2 \ell_c^2 / 4} J_0(q\rho)\, dq = M\!\left(\frac{3}{2}, 1, -\frac{\rho^2}{\ell_c^2}\right),
  $$

  verified at $\rho/\ell_c \in \{0, 0.5, 1, 2\}$ to maximum absolute error `0.000e+00`.

### 1(b) Compactness, Hilbert–Schmidt Norm, and Exact Cauchy–Gram Ill-Conditioning

For recovering a depth-dependent Fourier component $f(t) = \widetilde{\Delta\epsilon}(\mathbf{q}, -t)$ ($t \in [0, H]$) from multi-height measurements $z \in [z_0, z_1]$ ($0 < z_0 < z_1$), the forward map is the finite Laplace operator

$$
(L_q f)(z) = \int_0^H e^{-2q(z+t)} f(t)\, dt.
$$

Because its kernel is smooth and square-integrable, $L_q$ is compact and Hilbert–Schmidt (for fixed $q$, $e^{-2q(z+t)} = e^{-2qz}e^{-2qt}$ is rank-1 positive; the full multi-$q$ Laplace operator $(L f)(z) = \int_0^\infty e^{-2qz} f(q)\, dq$ is strictly infinite-rank, compact, and Hilbert–Schmidt on $[z_0, z_1]$). Integrating $e^{-2q(z+t)}$ over $z \in [z_0, z_1]$ and $t \in [0, H]$ yields the exact identity (verified symbolically in SymPy to difference `0`):

$$
\int_{z_0}^{z_1} \int_0^H e^{-2q(z+t)}\, dt\, dz = \frac{(e^{-2q z_0} - e^{-2q z_1})(1 - e^{-2q H})}{4 q^2}.
$$

When $N$ distinct probe heights $0 < z_1 < z_2 < \dots < z_N$ sample the Laplace transform over $q \in (0, \infty)$, the $N \times N$ Gram matrix has exact entries

$$
G_{ij} = \int_0^\infty e^{-2q(z_i + z_j)}\, dq = \frac{1}{2(z_i + z_j)}.
$$

By Cauchy's determinant identity,

$$
\det G = \frac{\prod_{1 \le i < j \le N} (z_i - z_j)^2}{2^N \prod_{i=1}^N \prod_{j=1}^N (z_i + z_j)} > 0.
$$

Although $\det G > 0$ implies formal algebraic uniqueness of finite-parameter Prony/exponential fits in zero noise, the determinant collapses super-exponentially with $N$. For uniform standoff heights $z_i = \frac{1}{10} + \frac{i-1}{20}$ ($i = 1, \dots, N$), exact rational Bareiss elimination in `verify.py` matches the closed-form Cauchy identity identically:

| $N$ | Exact $\det G_N \in \mathbb{Q}$ | Approximate decimal |
| --- | --- | --- |
| $2$ | `1/6` | $1.667 \times 10^{-1}$ |
| $4$ | `5/74680704` | $6.695 \times 10^{-8}$ |
| $6$ | `5/22630943407146826752` | $2.209 \times 10^{-19}$ |
| $8$ | `5/617523090820815539645290309341413376` | $8.097 \times 10^{-36}$ |

At $N = 6$, 80-dps spectral computation gives the exact condition number

$$
\kappa_2(G_6) = \frac{\lambda_{\max}(G_6)}{\lambda_{\min}(G_6)} \approx 4.94944680034 \times 10^8,
$$

with 80-dps `flint.arb_mat.det()` rigorously enclosing the exact rational determinant `5/22630943407146826752`. Hence depth-resolved multi-exponential recovery of bulk profiles from standoff sweeps is severely ill-posed: even 6 height samples amplify relative noise by $\sim 5 \times 10^8$.

### 1(c) Exact Lambert-$W$ Resolution Ceiling

For the dipolar evanescent spectral weight $w(q; z) = q^2 e^{-2qz}$, its global maximum occurs at $q z = 1$ with value $w_{\max} = z^{-2} e^{-2}$. A transverse feature at wavenumber $q > z^{-1}$ falls below relative noise floor $\eta \in (0, 1)$ whenever $q^2 e^{-2qz} < \eta z^{-2} e^{-2}$. Setting $u = q z > 1$, the exact threshold satisfies $u e^{-u} = \eta^{1/2} / e$, whose unique branch-$({-1})$ solution is

$$
q_{\max}(\eta, z)\, z = -W_{-1}\!\left(-\frac{\sqrt{\eta}}{e}\right), \qquad a_{\min}(\eta, z) = \frac{\pi}{q_{\max}(\eta, z)}.
$$

Certified in 80-dps `python-flint` Arb (residual $< 10^{-70}$):

- $\eta = 10^{-6}$: $q_{\max} z = 10.2334134765$ ($a_{\min}/z \approx 0.3070$).
- $\eta = 10^{-12}$: $q_{\max} z = 17.6884207909$ ($a_{\min}/z \approx 0.1776$).

Improving the signal-to-noise ratio by six orders of magnitude ($10^6\times$) improves the recoverable transverse spatial resolution by only a factor of $17.6884207909 / 10.2334134765 = 1.7284966382$. Subwavelength structural recovery across a vacuum gap $z > 0$ obeys strict **logarithmic stability**.

### 1(d) Mirror-Parity Degeneracy of Axis-Aligned Point LDOS vs. Two-Point CDOS

Consider two subwavelength point scatterers placed symmetrically under the reflection $M_x : (x, y, z) \mapsto (-x, y, z)$ at $\mathbf{s}_\pm = (\pm d, 0, -h)$ with distinct polarizabilities $(\alpha_A, \alpha_B)$, compared with the mirror-reflected twin $(\alpha_B, \alpha_A)$. At a probe site $\mathbf{r}_0 = (0, 0, z)$ on the symmetry plane, the quasistatic second-order Green's shift $\delta\mathbf{G}(\mathbf{r}_0, \mathbf{r}_0) = \sum_{\pm} \alpha_\pm \mathbf{G}_0(\mathbf{r}_0, \mathbf{s}_\pm) \mathbf{G}_0(\mathbf{s}_\pm, \mathbf{r}_0)$ obeys $M_x \delta\mathbf{G}_{\mathrm{mirr}}(\mathbf{r}_0, \mathbf{r}_0) M_x = \delta\mathbf{G}_{\mathrm{orig}}(\mathbf{r}_0, \mathbf{r}_0)$. Because $M_x = \operatorname{diag}(-1, 1, 1)$ commutes with all diagonal entries, **all three axis-aligned point LDOS components** ($\delta G_{xx}, \delta G_{yy}, \delta G_{zz}$) and the isotropic trace $\operatorname{Tr}\delta\mathbf{G}$ are **identically invariant** under swapping $\alpha_A \leftrightarrow \alpha_B$ (numerical residual `0.00e+00`).

By contrast, for two axis-aligned probes at $\mathbf{r}_L = (-r_p, 0, z)$ and $\mathbf{r}_R = (+r_p, 0, z)$ (with $d = 0.4$, $h = 0.3$, $z = 0.5$, $r_p = 0.2$, $\alpha_A = 1.0$, $\alpha_B = 0.2$), reflection swaps $\mathbf{r}_L \leftrightarrow \mathbf{r}_R$, and reciprocity $\mathbf{G}(\mathbf{r}_R, \mathbf{r}_L) = \mathbf{G}(\mathbf{r}_L, \mathbf{r}_R)^T$ yields the exact identity

$$
\delta G_{\mathrm{mirr}}(\mathbf{r}_L, \mathbf{r}_R)_{xz} = -\delta G_{\mathrm{orig}}(\mathbf{r}_L, \mathbf{r}_R)_{zx}
$$

(verified to `0.00e+00`). Hence the symmetric off-diagonal cross-polarized combination $\delta G_{xz}(\mathbf{r}_L, \mathbf{r}_R) + \delta G_{zx}(\mathbf{r}_L, \mathbf{r}_R)$ **strictly flips sign** under mirror reflection (`-0.019387` vs. `+0.019387`, separation `0.03877420`). (Remark: tilted $45^\circ$ local polarizations at $\mathbf{r}_0$ also access $G_{xz}(\mathbf{r}_0, \mathbf{r}_0)$ and therefore break mirror symmetry locally; the no-go theorem applies strictly to axis-aligned and orientation-averaged point LDOS measurements on the reflection plane.)

---

## Theorem 2 — Born-Series Cancellation, Full-Wave Cavity-Excluded Green's FT, and $S(q)$ Identifiability Bounds

### 2(a) Exact 1st-Born Decomposition and Cancellation in Lossless Dielectrics

Let the 3D vacuum dyadic Green tensor (in $e^{-i\omega t}$ convention, $x = k_0 R$, $\hat{\mathbf{R}} = (\mathbf{r} - \mathbf{r}_0)/R$) be

$$
\mathbf{G}_0(\mathbf{r}, \mathbf{r}_0) = \frac{e^{ix}}{4\pi R}\left[a(x)\mathbf{I} + b(x)\hat{\mathbf{R}}\otimes\hat{\mathbf{R}}\right],
$$

with $a(x) = 1 + (ix - 1)/x^2$, $b(x) = (3 - 3ix - x^2)/x^2$, and longitudinal eigenvalue $a(x) + b(x) = 2(1 - ix)/x^2$. SymPy expansion yields verbatim:

$$
\operatorname{Tr}\!\left[\mathbf{G}_0(\mathbf{r}, \mathbf{r}_0)^2\right] = \frac{e^{2ix}}{16\pi^2 R^2}\left[2 + \frac{4i}{x} - \frac{10}{x^2} - \frac{12i}{x^3} + \frac{6}{x^4}\right],
$$

matching Leseur et al. (2017) Eq. (16) identically (`diff = 0`).

For a **lossless** transparent Rayleigh scatterer ($\operatorname{Im}\alpha_0 = 0$ at first order in $\alpha_0$), expanding the imaginary part $\operatorname{Im}[e^{2ix} \mathbf{u}\cdot\mathbf{G}_0^2\cdot\mathbf{u}]$ as $x \to 0$ yields sharply distinct behaviors for projected vs. orientation-averaged LDOS:

- **Transverse projection** ($\mathbf{u} \perp \hat{\mathbf{R}}$): $\operatorname{Im}[e^{2ix} a(x)^2] = -\frac{4}{3x} + \frac{14x}{15} - \frac{68x^3}{105} + O(x^5)$.
- **Longitudinal projection** ($\mathbf{u} \parallel \hat{\mathbf{R}}$): $\operatorname{Im}[e^{2ix} (a(x)+b(x))^2] = +\frac{8}{3x} + \frac{16x}{15} - \frac{16x^3}{35} + O(x^5)$.
- **Combined projected 1st-Born shift** ($\Gamma/\Gamma_0 = 1 + 6\pi k_0 \alpha_0 \operatorname{Im}[\mathbf{u}\cdot\mathbf{G}_0^2\cdot\mathbf{u}]$):

  $$
  \frac{\Delta\Gamma^{(1)}(\mathbf{r}_0, \mathbf{u})}{\Gamma_0} = \frac{\alpha_0 (3\cos^2\theta - 1)}{2\pi R^3} + O(k_0^2 \alpha_0 / R),
  $$

  which is $k_0$-independent and arises physically from the far-field interference term $2\mathbf{p}\cdot\mathbf{p}_{\mathrm{ind}}$ between the emitter dipole and the in-phase induced dipole $\mathbf{p}_{\mathrm{ind}} = \frac{\alpha_0}{4\pi R^3}(3(\mathbf{p}\cdot\hat{\mathbf{R}})\hat{\mathbf{R}} - \mathbf{p})$.
- **Isotropic trace (orientation-averaged) cancellation:** Taking $\frac{1}{3}(2\,\text{trans} + 1\,\text{long})$, **all five orders** $x^{-4}, x^{-3}, x^{-2}, x^{-1}, x^0$ cancel identically, leaving

  $$
  \operatorname{Im}\!\left[\frac{e^{2ix}}{3}(2a^2 + (a+b)^2)\right] = \frac{44}{45} x - \frac{184}{315} x^3 + O(x^5),
  $$

  so that

  $$
  \frac{\Delta\Gamma_{\mathrm{iso}}^{(1)}}{\Gamma_0} = \frac{11}{30\pi}\frac{\alpha_0 k_0^2}{R} - \frac{23}{105\pi}\alpha_0 k_0^4 R + O(k_0^6 \alpha_0 R^3).
  $$

Hence in an isotropic transparent medium, **no $R^{-6}$ or $R^{-3}$ near-field LDOS enhancement exists at first order in $\Delta\epsilon$**; only anisotropic/nematic orientational order couples linearly to $R^{-3}$.

### 2(b) Exact 2nd-Born Radiative Shift via the Optical Theorem

For a lossless dipole scatterer satisfying the optical theorem $\alpha(\omega) = \alpha_0 / (1 - i k_0^3 \alpha_0 / (6\pi))$, $\operatorname{Im}\alpha = k_0^3 |\alpha|^2 / (6\pi) = k_0^3 \alpha_0^2 / (6\pi) + O(\alpha_0^4)$. Using $|a(x)|^2 = 1 - x^{-2} + x^{-4}$ and $|a(x)+b(x)|^2 = 4x^{-2} + 4x^{-4}$ (SymPy-exact), the $O(\alpha_0^2)$ radiative power $|\mathbf{p}_{\mathrm{ind}}|^2$ yields

$$
\frac{\Delta\Gamma^{(2)}(\mathbf{r}_0, \mathbf{u})}{\Gamma_0} = \frac{\alpha_0^2 (3\cos^2\theta + 1)}{16\pi^2 R^6} \quad (\text{quasistatic } x \ll 1),
$$

with exact longitudinal-to-transverse anisotropy ratio $\Delta\Gamma_\parallel^{(2)} / \Delta\Gamma_\perp^{(2)} = 4$ and isotropic average

$$
\frac{\Delta\Gamma_{\mathrm{iso}}^{(2)}}{\Gamma_0} = \frac{\alpha_0^2}{8\pi^2 R^6} = \frac{3\alpha''(\omega)}{4\pi k_0^3 R^6},
$$

matching Leseur et al. (2017) Eq. (18) exactly. Both the $R^{-3}$ (projected) and $R^{-6}$ (isotropic) laws are confirmed directly against full nonlinear coupled-dipole inversion in Theorem 3(c).

### 2(c) Exact Full-Wave Retarded Cavity-Excluded Green's Tensor Fourier Transform

Let $\mathbf{F}(\mathbf{p}; k_0, R_0) = \int_{|\mathbf{r}| > R_0} \mathbf{G}_0(\mathbf{r}; k_0)\, e^{-i\mathbf{p}\cdot\mathbf{r}}\, d^3 r$ denote the 3D Fourier transform of the full-wave vacuum dyadic Green tensor outside a spherical exclusion cavity of radius $R_0 > 0$. Writing $u = p R_0$, spherical Bessel functions $j_\ell$, and the scalar Helmholtz cavity transform

$$
\tilde{g}_0(p; k_0, R_0) = \int_{|\mathbf{r}|>R_0} \frac{e^{ik_0 r}}{4\pi r} e^{-i\mathbf{p}\cdot\mathbf{r}}\, d^3 r = \frac{e^{ik_0 R_0}}{p^2 - k_0^2}\left[\cos u - i\frac{k_0}{p}\sin u\right] \qquad (\operatorname{Im} k_0 > 0,\; p \neq k_0),
$$

**Proof.** Apply Green's theorem twice to $\mathbf{G}_0(\mathbf{r}) = (\mathbf{I} + k_0^{-2}\nabla\nabla)g_0(r)$ on $|\mathbf{r}| > R_0$ (with inward normal $-\hat{\mathbf{r}}$ on $|\mathbf{r}| = R_0$), using $\frac{1}{4\pi}\oint \hat{\mathbf{r}} e^{-i\mathbf{p}\cdot\mathbf{r}}\, d\Omega = -i j_1(u)\hat{\mathbf{p}}$ and $\frac{1}{4\pi}\oint \hat{\mathbf{r}}\hat{\mathbf{r}}^T e^{-i\mathbf{p}\cdot\mathbf{r}}\, d\Omega = \frac{1}{3} j_0(u)\mathbf{I} - j_2(u)(\hat{\mathbf{p}}\hat{\mathbf{p}}^T - \frac{1}{3}\mathbf{I})$. Using the exact identity $j_0(u) + j_2(u) = 3 j_1(u)/u$ and $\nabla\cdot\mathbf{G}_0 = 0$ for $r > R_0$ yields $\mathbf{F}(\mathbf{p}; k_0, R_0) = F_\perp(p; k_0, R_0)(\mathbf{I} - \hat{\mathbf{p}}\hat{\mathbf{p}}^T) + F_\parallel(p; k_0, R_0)\hat{\mathbf{p}}\hat{\mathbf{p}}^T$ with:

$$
F_\parallel(p; k_0, R_0) = -\frac{2 e^{ik_0 R_0}(1 - i k_0 R_0)}{k_0^2}\, \frac{j_1(p R_0)}{p R_0},
$$

$$
F_\perp(p; k_0, R_0) = \tilde{g}_0(p; k_0, R_0) + \frac{e^{ik_0 R_0}(1 - i k_0 R_0)}{k_0^2}\, \frac{j_1(p R_0)}{p R_0}.
$$

Notably, $F_\parallel$ is **entire in $p$** (zero pole at the Ewald sphere $p = k_0$) and vanishes identically for **all** $k_0$ at the roots of $j_1(p R_0) = 0$. Verified directly against 60-dps radial numerical integration at complex $k_0 = 0.7 + 0.3i$, $R_0 = 1.1$ for both $p = 0.4 < |k_0|$ and $p = 2.3 > |k_0|$, with maximum complex discrepancy `5.709e-13`.

### 2(d) Exact Quasistatic $S(q)$ Sensitivity Kernel, Hyperuniform Suppression, and Blind Wavenumbers

In the single-scattering (Born) field approximation $\mathbf{p}_n = \alpha_0 k_0^2 \mathbf{G}_0(\mathbf{r}_n, \mathbf{r}_1)\mathbf{u}_1$ inside a lossless scatterer ensemble with density $n$, spherical exclusion radius $R_0$ around each emitter, and static structure factor $S(q) = 1 + n\hat{h}(q)$ (under the hole-correction approximation $g_2(\mathbf{r}_n, \mathbf{r}_m) = 1 + h(|\mathbf{r}_n - \mathbf{r}_m|)$ for $|\mathbf{r}_n - \mathbf{r}_1|, |\mathbf{r}_m - \mathbf{r}_2| > R_0$), applying the exact optical theorem (de Sousa et al. 2016 Eq. (8)) and Parseval's identity in the quasistatic regime ($k_0 R_0 \ll 1$, $q \gg k_0$) yields the fluctuation contribution to the isotropic mean LDOS ($\Delta = 0$) and two-point CDOS ($\Delta = |\mathbf{r}_1 - \mathbf{r}_2|$):

$$
\frac{\langle\Delta\rho_{\mathrm{iso}}(\Delta)\rangle_{\mathrm{fluct}}^{(2)}}{\rho_0} = \frac{n \alpha_0^2}{2\pi^2} \int_0^\infty q^2 S(q)\, W_{\mathrm{LDOS}}^{\mathrm{qs}}(q; R_0)\, j_0(q\Delta)\, dq, \qquad W_{\mathrm{LDOS}}^{\mathrm{qs}}(q; R_0) = 2\left[\frac{j_1(q R_0)}{q R_0}\right]^2 \ge 0.
$$

(Here $S(q)$ denotes the mean-subtracted fluctuation structure factor; the coherent $(2\pi)^3 n\delta(\mathbf{q})$ term supplies the separate mean-medium cavity wall term.) For polarized probes aligned along $\boldsymbol{\Delta}$ (longitudinal) or perpendicular to $\boldsymbol{\Delta}$ (transverse), the angular kernel $2 j_0(q\Delta)$ becomes $2 j_0(q\Delta) - 2 j_2(q\Delta)$ and $2 j_0(q\Delta) + j_2(q\Delta)$, respectively (both verified in 60-dps `mpmath` to $< 10^{-50}$; their $\frac{1}{3}(\text{long} + 2\,\text{trans})$ average restores $2 j_0(q\Delta)$).

Three exact corollaries follow:

1. **Exact closed-form antiderivative & Poisson limit.** Direct SymPy FTC verification confirms

   $$
   \int_0^x j_1(u)^2\, du = \frac{\operatorname{Si}(2x)}{3} + \frac{x^2(\cos 2x - 3) + 2x\sin 2x + \cos 2x - 1}{6 x^3},
   $$

   with limit $0$ at $x = 0$ and $\pi/6$ as $x \to \infty$. Thus for uncorrelated Poisson scatterers ($S(q) \equiv 1$), $\langle\Delta\Gamma\rangle_{\mathrm{fluct}}^{(2)}/\Gamma_0 = \frac{n\alpha_0^2}{\pi^2 R_0^3}\frac{\pi}{6} = \frac{n\alpha_0^2}{6\pi R_0^3}$, matching the real-space integral $n \int_{r>R_0} \frac{\alpha_0^2}{8\pi^2 r^6} 4\pi r^2\, dr$ identically.

2. **Near-field stealthy hyperuniform suppression.** For an idealized stealthy hyperuniform fluid with $S(q) = 0$ for $q < K$ and $S(q) = 1$ for $q > K$, the ratio to the Poisson mean LDOS enhancement is

   $$
   \frac{\langle\Delta\Gamma\rangle_{\mathrm{HU}}^{(2)}}{\langle\Delta\Gamma\rangle_{\mathrm{Poisson}}^{(2)}} = 1 - \frac{6}{\pi}\int_0^{K R_0} j_1(u)^2\, du \sim \frac{3}{\pi K R_0} \qquad (K R_0 \gg 1).
   $$

   Certified 80-dps Arb values yield `0.0912384545` at $K R_0 = 10$ (vs. asymptotic `0.09549297`) and `0.0469354673` at $K R_0 = 20$ (vs. asymptotic `0.04774648`).

3. **Hard-cavity algebraic resolution vs. exact blind wavenumbers.** For a sharp exclusion boundary $r = R_0$, $W_{\mathrm{LDOS}}^{\mathrm{qs}}(q; R_0) \sim 2\cos^2(q R_0)/(q R_0)^4$, giving algebraic SNR-limited resolution $q_{\max} \sim R_0^{-1} \mathrm{SNR}^{1/4}$ (contrasting sharply with the logarithmic planar standoff ceiling of Theorem 1(c)). However, $W_{\mathrm{LDOS}}^{\mathrm{qs}}$ vanishes identically at the positive roots $u_m = q_m R_0$ of $\tan u = u$, which are **exact blind wavenumbers** of the cavity. The first five roots certified via 80-dps Arb bisection (and verified to nullify full-wave $F_\parallel$ to $< 10^{-12}$) are:

   | $m$ | Certified 80-dps enclosure $[u_m^{\mathrm{lo}}, u_m^{\mathrm{hi}}]$ |
   | --- | --- |
   | $1$ | `[4.49340945790896418, 4.49340945790916418]` |
   | $2$ | `[7.72525183693760716, 7.72525183693780716]` |
   | $3$ | `[10.9041216594287998, 10.9041216594289998]` |
   | $4$ | `[14.0661939128313735, 14.0661939128315735]` |
   | $5$ | `[17.2207552719306687, 17.2207552719308687]` |

*(Note: finite scatterer-radius/smooth exclusion boundaries replace the algebraic $(q R_0)^{-4}$ envelope with super-algebraic or exponential decay, and at finite $k_0 R_0$, the retarded $\tilde{g}_0$ term in $F_\perp$ lifts the exact zero at $u_m$ to an $O((k_0 R_0)^2)$ floor while $F_\parallel(q_m)$ remains strictly zero.)*

### 2(e) Explicit Realizable Non-Identifiability Pair Separating Far-Field, Mean LDOS, and CDOS

Let $\psi(t) = e^{-1/(1-t^2)}$ for $|t| < 1$ and $0$ otherwise. Setting $R_0 = 1$, $n = 1$, $q_1 = 4.0$, $q_2 = 6.0$, $w = 0.5$, define

$$
S_1(q) = 1 + \varepsilon\left[A_1 \psi\!\left(\frac{q - q_1}{w}\right) - A_2 \psi\!\left(\frac{q - q_2}{w}\right)\right], \qquad S_2(q) \equiv 1,
$$

with $A_1 = 1$, $A_2 = M_1/M_2 = 0.5875736362$ (where $M_k = \int_{q_k - w}^{q_k + w} q^2 \psi((q-q_k)/w) W_{\mathrm{LDOS}}^{\mathrm{qs}}(q; 1)\, dq$), and $\varepsilon = \frac{1}{2} e / \max(A_1, A_2)$. Then:

1. **Far-field invisibility:** $S_1(q) \equiv S_2(q) = 1$ identically on $[0, 3.5]$, which contains the entire single-scattering extinction/transport band $[0, 2 k_0]$ for all $k_0 R_0 \le 1.75$ (Riboli et al. 2017 Eq. (S1)).
2. **Positivity ($S_1 \ge 0$ and $g_2 \ge 0$):** On $[0, 8]$, $\min_q S_1(q) = 0.7062 > 0$, and the exact triangle bound $|h_1(r)| \le (2\pi^2 n)^{-1} \int_0^\infty q^2 |S_1(q) - 1|\, dq = 0.5688587235 < 1$ guarantees $g_{2,1}(r) = 1 + h_1(r) \ge 0.4311412765 > 0$ for all $r \ge 0$.
3. **Single-point mean LDOS invisibility:** By construction, $\int_0^\infty q^2 [S_1(q) - S_2(q)] W_{\mathrm{LDOS}}^{\mathrm{qs}}(q; 1)\, dq = 0$ to $< 10^{-50}$.
4. **Two-point CDOS separation:** Evaluating the spherical Hankel transform at $\Delta > 0$ yields a clean sign-changing separation: $\delta\mathrm{CDOS}(0.5) = +0.0042049932$ and $\delta\mathrm{CDOS}(1.0) = -0.0011510284$ (in units of $n\alpha_0^2 / (2\pi^2 R_0^3)$).

This demonstrates a strict hierarchy of structural information: **far-field transport ($\ell_s, \ell^*$, $q \le 2 k_0$) $\subsetneq$ single-point mean LDOS (one linear functional over all $q$) $\subsetneq$ distance-resolved two-point CDOS (full spherical Hankel transform of $S(q) W_{\mathrm{LDOS}}^{\mathrm{qs}}(q)$, invertible away from $u_m$)**.

---

## Theorem 3 — Passivity Cone, 3-Point CDOS Bound, Coupled-Dipole Verification, and Riboli Convolution

### 3(a) Passive/Reciprocal PSD Cone and 3-Point Determinant Inequality

For any linear, passive, reciprocal medium (lossless *or* absorbing), the projected spectral density matrix $\mathcal{R}_{ij} = \frac{2\omega}{\pi c^2} \operatorname{Im}[\mathbf{u}_i \cdot \mathbf{G}(\mathbf{r}_i, \mathbf{r}_j, \omega) \mathbf{u}_j]$ is real, symmetric, and positive semidefinite ($\mathcal{R} \succeq 0$); for non-reciprocal passive media, $\frac{\omega}{\pi i c^2}[\mathbf{u}_i \cdot \mathbf{G}(\mathbf{r}_i, \mathbf{r}_j)\mathbf{u}_j - \mathbf{u}_j^* \cdot \mathbf{G}(\mathbf{r}_j, \mathbf{r}_i)^* \mathbf{u}_i] \succeq 0$ replaces $\operatorname{Im}\mathbf{G}$. Beyond the pairwise Cauchy–Schwarz bound $|c_{ij}| \le 1$ ($c_{ij} = \rho_{ij}/\sqrt{\rho_{ii}\rho_{jj}}$), $\det \mathcal{R}_{3\times 3} \ge 0$ imposes the exact **3-point CDOS inequality**:

$$
1 - c_{12}^2 - c_{13}^2 - c_{23}^2 + 2 c_{12} c_{13} c_{23} \ge 0.
$$

For example, the triple $(c_{12}, c_{13}, c_{23}) = (0.8, 0.8, -0.8)$ satisfies every pairwise bound yet fails passivity ($\det_3 = -1.944 < 0$; rejected by `tamper_test.py` test 14). For three collinear $z$-polarized vacuum points at $k_0 z \in \{0, 0.7, 1.9\}$, $\det_3 = 0.0046063245 > 0$.

### 3(b) Exact 3D Dyadic Vacuum CDOS Connectivities

Along $\mathbf{r} = (0, 0, r)$ ($x = k_0 r$), normalizing $\operatorname{Im}\mathbf{G}_0(\mathbf{r})$ by $\operatorname{Im}\mathbf{G}_0(\mathbf{0}) = \frac{k_0}{6\pi}\mathbf{I}$ gives exact longitudinal and transverse signed connectivities $c_{0,\parallel}(x) = 3(\sin x - x\cos x)/x^3$ and $c_{0,\perp}(x) = \frac{3}{2}[\sin x / x - (\sin x - x\cos x)/x^3]$, verified at $x = 1.5$ to $< 10^{-14}$ with exact isotropic average $(c_{0,\parallel} + 2 c_{0,\perp})/3 = \mathrm{sinc}(x)$ (contrasting with the 2D TE connectivity $|J_0(k_0 r)|$ in Canaguier-Durand et al. 2019, Appendix C.1).

### 3(c) Full-Wave 3D Coupled-Dipole Cluster & Nonlinear Born Verification

On a deterministic random cluster of $N = 16$ lossless resonant point dipoles ($\alpha_0 = 0.05$, $k_0 = 1.0$, emitter at origin, exclusion radius $0.55$, min inter-particle spacing $0.45$, RNG seed `20261236`), full $48 \times 48$ linear inversion yields $\Gamma / \Gamma_0 = 0.9727479203$, matching the exact far-field optical-theorem radiated power ratio (de Sousa et al. 2016 Eq. (8), including the source dipole $\mathbf{p}_0$) to residual **`3.331e-16`**. For a single weak lossless dipole ($\alpha_0 = 10^{-6}$, $R = 0.05$, $k_0 = 1.0$), the full nonlinear solve matches the Theorem 2(a)–(b) predicted longitudinal ($R^{-3} + R^{-6}$) shift to relative error `1.00e-03` and isotropic ($R^{-1} + R^{-6}$) shift to `< 2e-2` (confirming exact cancellation of $R^{-3}$ in the trace).

### 3(d) Riboli et al. (2017) Eqs. (S10)–(S11) Verification

- **Eq. (S10) normalization confirmed exact:** Direct evaluation of $f(\Delta r) = [1 - \frac{2}{\pi}\operatorname{arccot}(2k\ell)]^{-1} \operatorname{Re} H_0^{(1)}[(k + \frac{i}{2\ell})\Delta r]$ at $k\ell = 4.0$, $k\Delta r = 10^{-12}$ yields $|f(10^{-12}) - 1| = 1.488 \times 10^{-24}$ (because $i Y_0(r e^{i\theta}) \sim -\frac{2}{\pi}\theta$ cancels the logarithmic divergence in the real part).
- **Eq. (S11) 2D convolution theorem verified:** Writing $K(\mathbf{r}) = \operatorname{Re} H_0^{(1)}[(k + \frac{i}{2\ell}) r] \operatorname{Im} H_0^{(1)}[(k + \frac{i}{2\ell}) r]$, the non-universal LDOS correlation $C_\rho^{(NU)}(\Delta\mathbf{r}, \Omega) = \frac{k}{\ell} \int d^2 r\, d^2 r'\, h(\mathbf{r}-\mathbf{r}') K(\mathbf{r}) K(\Delta\mathbf{r} - \mathbf{r}')$ transforms as $\widehat{C_\rho^{(NU)}}(\mathbf{q}) = \frac{k}{\ell} \hat{h}(\mathbf{q}) [\widehat{K}(\mathbf{q})]^2$. Cross-check of direct cyclic sum vs. 2D FFT on a $64 \times 64$ grid gives relative error `0.000e+00`.

---

## Theorem 4 — Verbatim Literature Audit

Every equation below was read directly from the downloaded open-access arXiv HTML sources in `refs/` and cross-checked in SymPy, 80-dps `python-flint` Arb, and 60-dps `mpmath`.

| Source & Equation | Published Statement (verbatim / summary) | Verified Status & Exact Finding |
| --- | --- | --- |
| Leseur et al. (2017) `1609.03729v1` Eq. (16) | $\operatorname{Tr}\mathbf{G}_0^2$ polynomial in $(k_0 R)^{-1}$ | **EXACT** (SymPy difference `0`). |
| Leseur et al. (2017) Eq. (26a) | $\int_{\rho>R_0} |\mathbf{r}-\mathbf{r}_0|^{-6}\, d^3 r = \pi^2/(4 R_0^3)$ | **EXACT** (for infinite-cylinder geometry $\rho > R_0, z \in \mathbb{R}$). |
| Leseur et al. (2017) Eq. (26b) | $\int_{\rho>R_0} |\mathbf{r}-\mathbf{r}_0|^{-6}|\mathbf{r}-\mathbf{r}_0'|^{-6}\, d^3 r = \frac{\pi^2}{2 R_0^3}\frac{\Delta^2+28 R_0^2}{(\Delta^2+4 R_0^2)^4}$ | **EXACT** (proved via SymPy residue calculus + exact FTC check `-dI_2/dR_0 - 2 pi R_0 I_z(R_0) = 0`, limit `0` at $\infty$). |
| Leseur et al. (2017) **Eqs. (28) & (30)** | Drops minus sign from $h = -1$ (Eq. (27)); writes $[1 + (N'-1) V_0/V]$ | **DISCREPANCY A (sign flip):** Correct sign is $[1 - (N'-1) V_0/V]$; repulsive hard-sphere anti-correlation suppresses rather than enhances $C_\Gamma$. |
| Leseur et al. (2017) **Eq. (31)** | $\langle\Gamma\rangle/\Gamma_0 = 1 + \frac{3\pi\alpha''(\omega)}{16\pi k_0^3 R_0^3}\frac{N'}{V}$ | **DISCREPANCY B (spurious $\pi$):** Eq. (21)$\times$Eq. (26a) gives $\frac{3\pi}{16 k_0^3 R_0^3}\frac{N'}{V}$, **$\pi\times$ larger** than printed. |
| Leseur et al. (2017) **text after Eq. (31)** | *"the full width at half maxium can be approximated by $\ell_{1/2} = 0.89 R_0$"* | **DISCREPANCY C (HWHM vs. FWHM):** Certified 80-dps Arb root is **HWHM** $= 0.888838119853\, R_0$; true **FWHM** $= 1.777676239707\, R_0$ ($2\times$ larger). |
| Leseur et al. (2017) **Eq. (29)** | Replaces $|\mathbf{r}'-\mathbf{r}_0'|^{-6}$ by $|\mathbf{r}-\mathbf{r}_0'|^{-6}$ over ball $B_a(\mathbf{r})$ | **DISCREPANCY D (quantified breakdown):** Exact ball average is $(1 - (a/R)^2)^{-3}$ times the midpoint value: `15625/13824` ($a/R=0.2$), `64/27` ($a/R=0.5$), `1000000/6859` ($a/R=0.9$), diverging for $a \ge R$. |
| de Sousa et al. (2016) `1606.04005v2` Eqs. (9)–(11) & $b$ | $\rho = 1.07 r_m^{-3}$, $N=515$, $b \simeq 2.48(\lambda/r_m)^2 \simeq 3.27, 11.44$ | **CONFIRMED** (`b = 3.266408` at $r_m/\lambda = 0.872$; `b = 11.437513` at $r_m/\lambda = 0.466$). |
| de Sousa et al. (2016) **App. B Eq. (14)** | $k\ell_{\mathrm{tr}} = \frac{4\pi^2}{3}(r_m/\lambda)^3 \simeq 27.81$ ($0.872$), $4.20$ ($0.466$) | **DISCREPANCY E (missing $1.07$ & $3.4\times$ overestimate):** Eqs. (9)–(11) imply $k\ell_{\mathrm{tr}} = \frac{4\pi^2}{3(1.07)}(r_m/\lambda)^3 =$ **`8.154628`** ($3.4103\times$ smaller) and **`1.244550`** ($3.3747\times$ smaller), satisfying $b \cdot k\ell_{\mathrm{tr}} = k R$ to $<10^{-70}$. At $r_m/\lambda = 0.466$, $k\ell_{\mathrm{tr}} \approx 1.245$ sits at the Ioffe–Regel threshold, undermining *"the system can not localize due to the large values of $k\ell_{\mathrm{tr}}$"*. |
| Canaguier-Durand et al. (2019) `1807.03716v2` Eqs. (2), (4), (18) | Eq. (2): $\rho_{12} \le \sqrt{\rho_{11}\rho_{22}}$; Eq. (4): $i\pi/(2\omega_n)$; Eq. (18): $\rho_{12}^2 \le \rho_{11}\rho_{22}$ | **Eq. (18) EXACT** for passive reciprocal media; **DISCREPANCY F (minor typos):** Eq. (2) omits $|\cdot|$ bars; Eq. (4) prints $\omega_n$ instead of $\omega_M$. |
| Vynck et al. (2023) `2106.13892v2` Eqs. (140)–(141) | Near-field speckle correlations $\gamma^E(\rho)$ | **EXACT** (Theorem 1(a), max error `9.723e-63` and `0.000e+00`). |
| Riboli et al. (2017) `1609.01975v3` Eqs. (S10)–(S11) | $f(\Delta r)$ normalization & $C_\rho^{(NU)}$ integral | **EXACT** (Theorem 3(d), errors `1.488e-24` and `0.000e+00`). |

---

## Reproducibility & Adversarial Verification

All results above are verified deterministically by `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (using Python 3.13, `python-flint 0.9.0`, `mpmath 1.4.1`, `sympy 1.14.0`, `numpy 2.5.4`, `scipy 1.18.1`), producing byte-identical output across repeated runs and a fresh remote clone (`check_output.txt`, `summary.json`, `data/certificates.json`), and audited by `python3 -B tamper_test.py` (`16/16` rejected with exact expected error substrings covering corrupted rational determinants, condition-number inflation, Lambert-$W$ bounds, 1st-Born coefficients, blind roots, hyperuniform tail, bump amplitude, Leseur Eqs. (31)/FWHM/ball-average, de Sousa $k\ell_{\mathrm{tr}}$, active non-PSD media, 3-point CDOS triangle violation, negative $S(q)$, and manifest SHA-256 mismatch).

## Verified References

1. K. Vynck, R. Pierrat, R. Carminati, L. S. Froufe-Pérez, F. Scheffold, R. Sapienza, S. Vignolini, and J. J. Sáenz, *Light in correlated disordered media*, Rev. Mod. Phys. **95**, 045003 (2023), [`arXiv:2106.13892v2`](https://arxiv.org/abs/2106.13892v2), [`10.1103/revmodphys.95.045003`](https://doi.org/10.1103/revmodphys.95.045003). (HTML opened; Secs. V.3.2, V.4, VII.3, Appendix D.)
2. O. Leseur, R. Pierrat, and R. Carminati, *Spatial correlations of the spontaneous decay rate as a probe of dense and correlated disordered materials*, Eur. Phys. J. Spec. Top. **226**, 1423–1432 (2017), [`arXiv:1609.03729v1`](https://arxiv.org/abs/1609.03729v1), [`10.1140/epjst/e2016-60251-9`](https://doi.org/10.1140/epjst/e2016-60251-9). (HTML opened; Eqs. (16), (18), (21), (25)–(31).)
3. N. de Sousa, J. J. Sáenz, F. Scheffold, A. García-Martín, and L. S. Froufe-Pérez, *Fluctuations of the electromagnetic local density of states as a probe for structural phase switching*, Phys. Rev. A **94**, 043832 (2016), [`arXiv:1606.04005v2`](https://arxiv.org/abs/1606.04005v2), [`10.1103/physreva.94.043832`](https://doi.org/10.1103/physreva.94.043832). (HTML opened; Eqs. (8)–(11), Appendix B Eq. (14).)
4. A. Canaguier-Durand, R. Pierrat, and R. Carminati, *Cross density of states and mode connectivity: Probing wave localization in complex media*, Phys. Rev. A **99**, 013835 (2019), [`arXiv:1807.03716v2`](https://arxiv.org/abs/1807.03716v2), [`10.1103/physreva.99.013835`](https://doi.org/10.1103/physreva.99.013835). (HTML opened; Eqs. (1)–(4), Appendices A and C.)
5. A. Cazé, R. Pierrat, and R. Carminati, *Spatial coherence in complex photonic and plasmonic systems*, Phys. Rev. Lett. **110**, 063903 (2013), [`arXiv:1207.3945v4`](https://arxiv.org/abs/1207.3945v4), [`10.1103/physrevlett.110.063903`](https://doi.org/10.1103/physrevlett.110.063903). (HTML opened; Eq. (1) and CDOS definition.)
6. F. Riboli, F. Uccheddu, G. Monaco, N. Caselli, F. Intonti, M. Gurioli, and S. E. Skipetrov, *Tailoring correlations of the local density of states in disordered photonic materials*, Phys. Rev. Lett. **119**, 043902 (2017), [`arXiv:1609.01975v3`](https://arxiv.org/abs/1609.01975v3), [`10.1103/physrevlett.119.043902`](https://doi.org/10.1103/physrevlett.119.043902). (HTML opened; Eqs. (S1), (S10), (S11).)
