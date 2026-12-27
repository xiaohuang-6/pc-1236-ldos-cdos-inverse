# Identifiability, Evanescent Ill-Conditioning, and Born-Series Bounds for Recovering Bulk Structural Statistics from Near-Field LDOS and CDOS Measurements (`PC-1236`)

**Problem:** [PC-1236 · Inferring bulk structural statistics from near-field LDOS and CDOS measurements](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001236) (`PC-001236`)
**Claim type:** `partial result`
**Primary review anchor:** K. Vynck, R. Pierrat, R. Carminati, L. S. Froufe-Pérez, F. Scheffold, R. Sapienza, S. Vignolini, and J. J. Sáenz, *Light in correlated disordered media*, Rev. Mod. Phys. **95**, 045003 (2023), [`arXiv:2106.13892v2`](https://arxiv.org/abs/2106.13892v2) (Secs. V.3.2, V.4, VII.3, Appendix D).

---

## Executive Summary & Scope

This work establishes a self-contained analytical and computer-certified framework answering which subwavelength bulk structural features of a **lossless, transparent disordered dielectric** can and cannot be recovered from single-point local density of states (LDOS) and two-point cross density of states (CDOS) measurements, accompanied by a verbatim mathematical audit of five primary open-access references cited in Vynck et al. (2023):

1. **Theorem 1 (Evanescent Weyl Kernel, Cauchy–Gram Ill-Conditioning, Lambert-$W$ Ceiling, and Symmetry-Plane Parity Degeneracy):** Proves the exact 2D Hankel transforms underlying Vynck et al. (2023) Eqs. (140)–(141) and the half-space quasistatic Born kernel; proves the exact rational Cauchy–Gram determinant $\det[1/(2(z_i+z_j))]$ for $N = 2, 4, 6, 8$ of the $q$-space forward Gram matrix $G_N = A_N A_N^*$, with $\kappa_2(G_6) = 4.94944680 \times 10^8$ and **data-inversion amplification** $\kappa_2(A_6) = \sqrt{\kappa_2(G_6)} = 2.22473522 \times 10^4$ (describing recovery of a function of $q$, *not* depth, since the fixed-$q$ depth kernel has rank 1); certifies the exact Lambert-$W$ resolution ceiling $q_{\max}(\eta, z)\, z = -W_{-1}(-\eta^{1/2}/e)$ (improving dynamic range by $10^6\times$ from $\eta = 10^{-6}$ to $10^{-12}$ raises $q_{\max} z$ by only $1.728497\times$); and proves mirror-parity invariance of axis-aligned single-point LDOS **strictly on the reflection symmetry plane** vs. sign reversal in two-point cross-polarized CDOS (explicitly noting that point LDOS at the off-plane CDOS sites $\mathbf{r}_L, \mathbf{r}_R$ already distinguishes the two arrangements).
2. **Theorem 2 (Born-Series Cancellation, Exact Full-Wave Cavity-Excluded Green's FT, Full $O(\alpha_0^2)$ $S(q)$ Kernels, and Non-Identifiability Pair):** Proves verbatim that Leseur et al. (2017) Eq. (16) is exact and that in the **first-order Born** expansion for a lossless dipole scatterer, all $x^{-4}, x^{-3}, x^{-2}, x^{-1}, x^0$ terms cancel identically in the orientation-averaged LDOS, leaving $+\frac{11}{30\pi}\frac{\alpha_0 k_0^2}{R}$, whereas projected dipoles retain an $O(\alpha_0 R^{-3}) P_2(\cos\theta)$ linear shift; derives the **exact full-wave retarded Fourier transform** $\mathbf{F}(\mathbf{p}; k_0, R_0)$ of $\mathbf{G}_0(\mathbf{r}; k_0)\mathbf{1}_{|\mathbf{r}|>R_0}$ valid for all complex $k_0$ ($\operatorname{Im} k_0 > 0$) and all $p \neq k_0$; derives the **full $O(\alpha_0^2)$ quasistatic pair kernels** $W_{\mathrm{LDOS}}^{\mathrm{tot}}(u) = W_1(u) + W_{23}(u)$ and $W_{\mathrm{CDOS}}^{\mathrm{fact}}(u; \delta) = W_1(u) j_0(u\delta) + W_{23}^{\mathrm{fact}}(u; \delta)$ including both $2\operatorname{Re}(\mathbf{p}_0\cdot\mathbf{p}^{(2)})$ source–doubly-scattered interference terms (exact closed forms, verified in real and Fourier space), clarifies that the hyperuniform suppression ratio and five certified blind roots $\tan(u_m)=u_m$ apply strictly to the single-scattering radiative term $W_1$ (and $F_\parallel$), *not* to the full kernel $W_{\mathrm{LDOS}}^{\mathrm{tot}}$; and constructs a redone smooth $C^\infty$-bump perturbation ($A_2 = 0.6664001334$, $S_1 \ge 0.6668$, $|h_1| \le 0.6122830408 < 1$) leaving $q \le 2k_0$ transport and full $O(\alpha_0^2)$ mean LDOS identically unchanged while separating two-point CDOS in both the factorized and disjoint double-ball cavity geometries.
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

### 1(b) Compactness, Rank-1 Fixed-$q$ Depth Kernel, and $q$-Space Cauchy–Gram Ill-Conditioning

For a fixed transverse wavenumber $q$, the depth forward map recovering $f_q(t) = \widetilde{\Delta\epsilon}(\mathbf{q}, -t)$ ($t \in [0, H]$) from multi-height measurements $z \in [z_0, z_1]$ ($0 < z_0 < z_1$) is

$$
(L_q f_q)(z) = \int_0^H e^{-2q(z+t)} f_q(t)\, dt = e^{-2qz} \int_0^H e^{-2qt} f_q(t)\, dt.
$$

Because $e^{-2q(z+t)} = e^{-2qz} e^{-2qt}$ separates identically (its $2 \times 2$ minor vanishes identically in SymPy), $L_q$ is **strictly rank-1** at fixed $q$: sampling at multiple heights $z_1, \dots, z_N$ merely rescales the single exponential moment $\int_0^H e^{-2qt} f_q(t)\, dt$ by $(e^{-2qz_1}, \dots, e^{-2qz_N})$ and gives **no depth resolution**. Integrating $e^{-2q(z+t)}$ over $z \in [z_0, z_1]$ and $t \in [0, H]$ gives the exact integral identity (SymPy difference `0`):

$$
\int_{z_0}^{z_1} \int_0^H e^{-2q(z+t)}\, dt\, dz = \frac{(e^{-2q z_0} - e^{-2q z_1})(1 - e^{-2q H})}{4 q^2}.
$$

By contrast, recovering an unknown **function of transverse wavenumber $q$**, $f \in L^2(0, \infty)$, from $N$ distinct probe heights $0 < z_1 < z_2 < \dots < z_N$ defines the compact, infinite-rank multi-$q$ Laplace forward operator $(A_N f)_i = \int_0^\infty e^{-2q z_i} f(q)\, dq$. Its $N \times N$ **Gram matrix** $G_N = A_N A_N^*$ has exact entries

$$
(G_N)_{ij} = (A_N A_N^*)_{ij} = \int_0^\infty e^{-2q(z_i + z_j)}\, dq = \frac{1}{2(z_i + z_j)}.
$$

By Cauchy's determinant identity,

$$
\det G_N = \frac{\prod_{1 \le i < j \le N} (z_i - z_j)^2}{2^N \prod_{i=1}^N \prod_{j=1}^N (z_i + z_j)} > 0.
$$

Although $\det G_N > 0$ implies formal algebraic uniqueness of $N$-parameter exponential fits in zero noise, the determinant collapses super-exponentially with $N$. For uniform standoff heights $z_i = \frac{1}{10} + \frac{i-1}{20}$ ($i = 1, \dots, N$), exact rational Bareiss elimination in `verify.py` matches the closed-form Cauchy identity identically:

| $N$ | Exact $\det G_N \in \mathbb{Q}$ | Approximate decimal |
| --- | --- | --- |
| $2$ | `1/6` | $1.667 \times 10^{-1}$ |
| $4$ | `5/74680704` | $6.695 \times 10^{-8}$ |
| $6$ | `5/22630943407146826752` | $2.209 \times 10^{-19}$ |
| $8$ | `5/617523090820815539645290309341413376` | $8.097 \times 10^{-36}$ |

At $N = 6$, 80-dps spectral computation gives the exact Gram-matrix condition number

$$
\kappa_2(G_6) = \kappa_2(A_6 A_6^*) = \frac{\lambda_{\max}(G_6)}{\lambda_{\min}(G_6)} \approx 4.94944680034 \times 10^8,
$$

with 80-dps `flint.arb_mat.det()` rigorously enclosing the exact rational determinant `5/22630943407146826752`. Because the singular values of $A_6$ are $\sigma_k(A_6) = \sqrt{\lambda_k(A_6 A_6^*)}$, the **data-inversion amplification** (spectral condition number of $A_6$, bounding worst-case relative-error amplification in minimum-norm $q$-space inversion $f = A_6^+ y$) is the **square root**:

$$
\kappa_2(A_6) = \frac{\sigma_{\max}(A_6)}{\sigma_{\min}(A_6)} = \sqrt{\kappa_2(G_6)} \approx 2.22473522028 \times 10^4.
$$

Thus even 6 height samples make **Laplace recovery of a $q$-space function** severely ill-conditioned (data-inversion amplification $\approx 2.22 \times 10^4$), whereas at fixed $q$ multiple heights provide **no depth resolution** at all (rank 1). *(Revision-1 correction: Revision 0 misstated $\kappa_2(G_6) \approx 4.9 \times 10^8$ as the data-inversion amplification and described it as depth recovery.)*

### 1(c) Exact Lambert-$W$ Resolution Ceiling

For the dipolar evanescent spectral weight $w(q; z) = q^2 e^{-2qz}$, its global maximum occurs at $q z = 1$ with value $w_{\max} = z^{-2} e^{-2}$. A transverse feature at wavenumber $q > z^{-1}$ falls below relative noise floor $\eta \in (0, 1)$ whenever $q^2 e^{-2qz} < \eta z^{-2} e^{-2}$. Setting $u = q z > 1$, the exact threshold satisfies $u e^{-u} = \eta^{1/2} / e$, whose unique branch-$({-1})$ solution is

$$
q_{\max}(\eta, z)\, z = -W_{-1}\!\left(-\frac{\sqrt{\eta}}{e}\right), \qquad a_{\min}(\eta, z) = \frac{\pi}{q_{\max}(\eta, z)}.
$$

Certified in 80-dps `python-flint` Arb (residual $< 10^{-70}$):

- $\eta = 10^{-6}$: $q_{\max} z = 10.2334134765$ ($a_{\min}/z \approx 0.3070$).
- $\eta = 10^{-12}$: $q_{\max} z = 17.6884207909$ ($a_{\min}/z \approx 0.1776$).

Improving the signal-to-noise ratio by six orders of magnitude ($10^6\times$) improves the recoverable transverse spatial resolution by only a factor of $17.6884207909 / 10.2334134765 = 1.7284966382$. Subwavelength structural recovery across a vacuum gap $z > 0$ obeys strict **logarithmic stability**.

### 1(d) Symmetry-Plane Mirror-Parity Degeneracy of Axis-Aligned Point LDOS (vs. Off-Plane LDOS and CDOS)

Consider two subwavelength point scatterers placed symmetrically under the reflection $M_x : (x, y, z) \mapsto (-x, y, z)$ at $\mathbf{s}_\pm = (\pm d, 0, -h)$ with distinct polarizabilities $(\alpha_A, \alpha_B)$, compared with the mirror-reflected twin $(\alpha_B, \alpha_A)$. At a probe site $\mathbf{r}_0 = (0, 0, z)$ **on the symmetry plane $x = 0$**, the quasistatic second-order Green's shift $\delta\mathbf{G}(\mathbf{r}_0, \mathbf{r}_0) = \sum_{\pm} \alpha_\pm \mathbf{G}_0(\mathbf{r}_0, \mathbf{s}_\pm) \mathbf{G}_0(\mathbf{s}_\pm, \mathbf{r}_0)$ obeys $M_x \delta\mathbf{G}_{\mathrm{mirr}}(\mathbf{r}_0, \mathbf{r}_0) M_x = \delta\mathbf{G}_{\mathrm{orig}}(\mathbf{r}_0, \mathbf{r}_0)$. Because $M_x = \operatorname{diag}(-1, 1, 1)$ commutes with all diagonal entries, **all three axis-aligned point LDOS components** ($\delta G_{xx}, \delta G_{yy}, \delta G_{zz}$) and the isotropic trace $\operatorname{Tr}\delta\mathbf{G}$ measured **at $\mathbf{r}_0$ on the symmetry plane** are **identically invariant** under swapping $\alpha_A \leftrightarrow \alpha_B$ (numerical residual `0.00e+00`).

By contrast, for two axis-aligned probes at off-plane sites $\mathbf{r}_L = (-r_p, 0, z)$ and $\mathbf{r}_R = (+r_p, 0, z)$ (with $d = 0.4$, $h = 0.3$, $z = 0.5$, $r_p = 0.2$, $\alpha_A = 1.0$, $\alpha_B = 0.2$), reflection swaps $\mathbf{r}_L \leftrightarrow \mathbf{r}_R$:

- **Two-point cross-polarized CDOS between $(\mathbf{r}_L, \mathbf{r}_R)$:** Reciprocity $\mathbf{G}(\mathbf{r}_R, \mathbf{r}_L) = \mathbf{G}(\mathbf{r}_L, \mathbf{r}_R)^T$ yields $\delta G_{\mathrm{mirr}}(\mathbf{r}_L, \mathbf{r}_R)_{xz} = -\delta G_{\mathrm{orig}}(\mathbf{r}_L, \mathbf{r}_R)_{zx}$ (`0.00e+00`), so $\delta G_{xz}(\mathbf{r}_L, \mathbf{r}_R) + \delta G_{zx}(\mathbf{r}_L, \mathbf{r}_R)$ strictly flips sign (`-0.019387` vs. `+0.019387`, separation `0.03877420`).
- **Single-point LDOS evaluated at those same off-plane sites $\mathbf{r}_L, \mathbf{r}_R$:** Reflection swaps $\delta G_{ii}^{\mathrm{mirr}}(\mathbf{r}_L, \mathbf{r}_L) = \delta G_{ii}^{\mathrm{orig}}(\mathbf{r}_R, \mathbf{r}_R)$ (`0.00e+00`), so **point LDOS at $\mathbf{r}_L$ (or $\mathbf{r}_R$) already distinguishes the two mirror arrangements**, with separations $|\delta G_{zz}^{\mathrm{orig}}(\mathbf{r}_L) - \delta G_{zz}^{\mathrm{mirr}}(\mathbf{r}_L)| = 0.04681097$ and $|\operatorname{Tr}\delta\mathbf{G}^{\mathrm{orig}}(\mathbf{r}_L) - \operatorname{Tr}\delta\mathbf{G}^{\mathrm{mirr}}(\mathbf{r}_L)| = 0.06627432$.

*(Scope clarification, revision 1: This example demonstrates mirror-parity blindness **only** for axis-aligned and orientation-averaged point LDOS measured **on the reflection symmetry plane $x = 0$** — not for off-plane point-LDOS scans at $\mathbf{r}_L, \mathbf{r}_R$, and not for tilted $45^\circ$ local polarizations at $\mathbf{r}_0$ that access $\delta G_{xz}(\mathbf{r}_0, \mathbf{r}_0)$. It does not show that CDOS beats point LDOS when both are measured at the same off-plane sites $\mathbf{r}_L, \mathbf{r}_R$.)*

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

### 2(d) Full $O(\alpha_0^2)$ Quasistatic $S(q)$ Kernels (Including $2\operatorname{Re}\mathbf{p}_0\cdot\mathbf{p}^{(2)}$ Interference)

Expanding the exact lossless coupled-dipole equations $\mathbf{p}_n = \alpha k_0^2 \mathbf{G}_0(\mathbf{r}_n, \mathbf{r}_1)\mathbf{p}_0 + \alpha k_0^2 \sum_{m \neq n} \mathbf{G}_0(\mathbf{r}_n, \mathbf{r}_m)\mathbf{p}_m$ with $\alpha = \alpha_0 + i \frac{k_0^3}{6\pi}\alpha_0^2 + O(\alpha_0^3)$ ($\mathbf{p}_0 = \mathbf{u}_1 / k_0^2$) to **complete** order $O(\alpha_0^2)$ gives

$$
\Delta\mathbf{G}^{(2)}(\mathbf{r}_2, \mathbf{r}_1) = i\frac{k_0^5 \alpha_0^2}{6\pi}\sum_n \mathbf{G}_0(\mathbf{r}_2, \mathbf{r}_n)\mathbf{G}_0(\mathbf{r}_n, \mathbf{r}_1) + \alpha_0^2 k_0^4 \sum_{n} \sum_{m \neq n} \mathbf{G}_0(\mathbf{r}_2, \mathbf{r}_n)\mathbf{G}_0(\mathbf{r}_n, \mathbf{r}_m)\mathbf{G}_0(\mathbf{r}_m, \mathbf{r}_1).
$$

Writing $\mathbf{G}_0 = \mathbf{R} + i\mathbf{I}$ in the exact optical theorem $P_{\mathrm{rad}}/P_0$ (de Sousa et al. 2016 Eq. (8)), the $O(\alpha_0^2)$ pair ($n \neq m$) contribution decomposes identically into **three** terms of the same order $O(n^2\alpha_0^2)$:

$$
\operatorname{Im}(\mathbf{G}_{2n}\mathbf{G}_{nm}\mathbf{G}_{m1}) = \underbrace{\mathbf{R}_{2n}\mathbf{I}_{nm}\mathbf{R}_{m1}}_{T_1:\; \mathbf{p}_n^{(1)*}\cdot\mathbf{I}_{nm}\mathbf{p}_m^{(1)}} + \underbrace{\mathbf{I}_{2n}\mathbf{R}_{nm}\mathbf{R}_{m1} + \mathbf{R}_{2n}\mathbf{R}_{nm}\mathbf{I}_{m1}}_{T_2 + T_3:\; 2\operatorname{Re}[\mathbf{p}_0^*\cdot\mathbf{I}\mathbf{p}^{(2)}]} - \underbrace{\mathbf{I}_{2n}\mathbf{I}_{nm}\mathbf{I}_{m1}}_{O(k_0^3)\text{ subleading}}.
$$

*(Revision-1 correction: Revision 0 dropped the source–doubly-scattered interference $T_2 + T_3 = 2\operatorname{Re}(\mathbf{p}_0\cdot\mathbf{p}^{(2)})$, which is also $O(\alpha_0^2)$ and depends on $h(r)$. Pointwise 60-dps `mpmath` verification at $k_0 = 10^{-6}$ confirms $\frac{6\pi}{k_0}\frac{k_0^4}{3}\operatorname{Im}\operatorname{Tr}(\mathbf{G}_{1n}\mathbf{G}_{nm}\mathbf{G}_{m1}) = T_1 + T_2 + T_3$ to `8.357e-16`, where $\mathbf{g}(\mathbf{r}) \equiv k_0^2 \mathbf{G}^{\mathrm{qs}}(\mathbf{r}) = \frac{1}{4\pi r^3}(3\hat{\mathbf{r}}\hat{\mathbf{r}}^T - \mathbf{I})$ and $\mathbf{I} = \frac{k_0}{6\pi}\mathbf{I}_3 + O(k_0^3 r^2)$.)*

Consider a lossless ensemble with density $n$, pair correlation $g_2(\mathbf{r}_n, \mathbf{r}_m) = 1 + h(|\mathbf{r}_n - \mathbf{r}_m|)$ ($S(q) - 1 = n\hat{h}(q)$), and hole-correction exclusion $\mathbf{r}_n \in \Omega_1 = \{|\mathbf{r}_n - \mathbf{r}_1| > R_0\}$, $\mathbf{r}_m \in \Omega_2 = \{|\mathbf{r}_m - \mathbf{r}_2| > R_0\}$. At $\Delta = |\mathbf{r}_1 - \mathbf{r}_2| = 0$ ($\Omega_1 = \Omega_2 = B_{R_0}(\mathbf{r}_1)^c$), the $n = m$ self term contributes $\frac{n\alpha_0^2}{6\pi R_0^3}$ (independent of $h$), the coherent $g_2 = 1$ piece is independent of $h$ (canceling in any difference $S_1 - S_2$ at fixed $n$), and the **complete** $O(\alpha_0^2)$ isotropic mean-LDOS pair functional of $h$ is:

$$
\frac{\langle\Delta\rho_{\mathrm{iso}}(0)\rangle_{\mathrm{pair}, h}^{(2)}}{\rho_0} = n^2 \alpha_0^2 \int_0^\infty \frac{ds}{s}\, h(s R_0)\,[K_1(s) + K_{23}(s)] = \frac{n\alpha_0^2}{2\pi^2 R_0^3} \int_0^\infty u^2 [S(u/R_0) - 1]\, W_{\mathrm{LDOS}}^{\mathrm{tot}}(u)\, du,
$$

with $W_{\mathrm{LDOS}}^{\mathrm{tot}}(u) = W_1(u) + W_{23}(u)$, where:

1. **Radiative scatterer–scatterer kernel $W_1$ (from $T_1$):**
   $$
   W_1(u) = 2\left[\frac{j_1(u)}{u}\right]^2 \ge 0, \qquad W_1(0^+) = \frac{2}{9}, \qquad W_1(u) \sim \frac{2\cos^2 u}{u^4}.
   $$
2. **Source–doubly-scattered interference kernel $W_{23}$ (from $T_2 + T_3$):** By symmetry $T_2 = T_3$ at $\Delta = 0$. Writing $s = |\mathbf{r}_n - \mathbf{r}_m|/R_0$ and $r = |\mathbf{r}_m|/R_0$, the angular integral of $P_2(\cos\theta_s)$ over $|\mathbf{r}_m + \mathbf{s}| > R_0$ yields $\frac{1}{2} c_{\max}(1 - c_{\max}^2)$ with $c_{\max} = (1 - r^2 - s^2)/(2rs)$ for $|r - 1| < s < r + 1$. Exact SymPy integration over $r \in [\max(1, s-1), s+1]$ yields the continuous radial kernel:
   $$
   K_{23}(s) = \begin{cases} \dfrac{s(s^2 - 6)}{24}, & 0 < s \le 2, \\[8pt] -\dfrac{4}{3 s^3}, & s > 2, \end{cases}
   \qquad K_{23}(2^\pm) = -\frac{1}{6}.
   $$
   Its spherical Bessel transform $W_{23}(u) = \int_0^\infty \frac{K_{23}(s)}{s} j_0(us)\, ds$ evaluates in exact closed form (SymPy difference `0`):
   $$
   W_{23}(u) = \left(\frac{u^3}{18} - \frac{1}{4u}\right)\!\left(\operatorname{Si}(2u) - \frac{\pi}{2}\right) + \left(\frac{u^2}{36} - \frac{1}{72} - \frac{1}{12u^2}\right)\cos 2u + \left(\frac{u}{72} - \frac{1}{48u} + \frac{1}{24u^3}\right)\sin 2u - \frac{\pi}{8u},
   $$
   with $W_{23}(0^+) = -\frac{4}{9}$ (hence $W_{\mathrm{LDOS}}^{\mathrm{tot}}(0^+) = \frac{2}{9} - \frac{4}{9} = -\frac{2}{9}$) and slow large-$u$ decay $W_{23}(u) \sim -\frac{\pi}{8u}$ (reflecting short-range $s \to 0$ dipole–dipole coupling near the cavity wall, $K_{23}(s)/s \to -\frac{1}{4}$). For a hard-sphere step $h(s) = -\mathbf{1}_{s < a}$ ($a \le 2 R_0$), $T_{23}^{\mathrm{pair}} = n^2\alpha_0^2\left(\frac{a}{4 R_0} - \frac{a^3}{72 R_0^3}\right) > 0$ ($\frac{7}{18} n^2\alpha_0^2$ at $a = 2 R_0$). Note that the Fourier integral converges absolutely whenever $S(q) - 1$ decays faster than $q^{-2}$ (as for smooth compactly supported $\delta S$); otherwise the real-space integral with $K_{23}(s)/s$ applies directly.

**Factorized-cavity CDOS kernel ($\Delta > 0$, $\delta = \Delta/R_0$).** Writing $\mathbf{1}_{|\mathbf{r}_n - \mathbf{r}_1| > R_0} = 1 - \mathbf{1}_{B_{R_0}(\mathbf{r}_1)}$ (the $1$ drops out since $\int_{\mathbb{R}^3} h(\mathbf{s})\mathbf{g}(\mathbf{s})\, d^3 s = 0$ by isotropy and tracelessness) and applying Parseval's theorem gives $W_{\mathrm{CDOS}}^{\mathrm{fact}}(u; \delta) = W_1(u) j_0(u\delta) + W_{23}^{\mathrm{fact}}(u; \delta)$, where (with $I_2(x) = \frac{5}{8} - \frac{3}{8}x^2 + \frac{3(1-x^2)^2}{16x}\ln\left|\frac{1+x}{1-x}\right|$, $I_2(1) = \frac{1}{4}$, and the exact lens-overlap integral $\int_0^\infty j_1(p)^2 j_0(p\delta)\, dp = \frac{\pi}{6}(1 - \frac{3\delta}{4} + \frac{\delta^3}{16})_+$):

$$
W_{23}^{\mathrm{fact}}(u; \delta) = -\frac{8}{3\pi}\left[\frac{\pi}{6}\!\left(1 - \frac{3\delta}{4} + \frac{\delta^3}{16}\right)_+ + \int_0^\infty j_1(p)^2 j_0(p\delta)\,\bigl(I_2(u/p) - 1\bigr)\, dp\right].
$$

At $\delta = 0$, this Fourier representation agrees with the exact closed form $W_{23}(u)$ across $u \in \{0.5, 1, 2, 4, 6\}$ to `2.083e-07` (`< 1e-6`). *(For polarized probes aligned parallel or perpendicular to $\boldsymbol{\Delta}$, the $T_1$-only angular factor $2 j_0(u\delta)$ becomes $2 j_0 - 2 j_2$ and $2 j_0 + j_2$, respectively; verified to $< 10^{-50}$.)*

**Audit of revision-0 corollaries and $W_1$-only scope:**

1. *Exact $W_1$ antiderivative & Poisson self term (unchanged, exact):* SymPy FTC confirms $\int_0^x j_1(u)^2\, du = \frac{\operatorname{Si}(2x)}{3} + \frac{x^2(\cos 2x - 3) + 2x\sin 2x + \cos 2x - 1}{6x^3} \to \frac{\pi}{6}$, giving the $n = m$ self term $\frac{n\alpha_0^2}{6\pi R_0^3}$.
2. *Hyperuniform suppression ($T_1$-only!):* For $S(q) = \mathbf{1}_{q > K}$, the $T_1$-only ratio $1 - \frac{6}{\pi}\int_0^{K R_0} j_1(u)^2\, du \sim \frac{3}{\pi K R_0}$ equals `0.0912384545` at $K R_0 = 10$ (`0.0469354673` at $K R_0 = 20$). This applies **strictly to the single-scattering $T_1$ term alone**: $W_{23}(u) \sim -\pi/(8u)$ does not decay as $u^{-4}$, and an idealized step $S(q) = \mathbf{1}_{q > K}$ violates $g_2(0) \ge 0$ once $K^3 > 6\pi^2 n$.
3. *Roots $\tan u_m = u_m$ (zeros of $W_1$ and $F_\parallel$ only, NOT of $W_{\mathrm{LDOS}}^{\mathrm{tot}}$!):* The five certified 80-dps Arb roots nullify $W_1(u)$ and full-wave $F_\parallel(u_m/R_0; k_0, R_0)$ (`< 1e-12`), but $W_{\mathrm{LDOS}}^{\mathrm{tot}}(u_1) = W_{23}(u_1) = -0.0875851928 \neq 0$, and $W_{\mathrm{LDOS}}^{\mathrm{tot}}(u) < 0$ strictly across $(0, 30]$:

   | $m$ | Certified 80-dps enclosure $[u_m^{\mathrm{lo}}, u_m^{\mathrm{hi}}]$ |
   | --- | --- |
   | $1$ | `[4.49340945790896418, 4.49340945790916418]` |
   | $2$ | `[7.72525183693760716, 7.72525183693780716]` |
   | $3$ | `[10.9041216594287998, 10.9041216594289998]` |
   | $4$ | `[14.0661939128313735, 14.0661939128315735]` |
   | $5$ | `[17.2207552719306687, 17.2207552719308687]` |

4. *Audit of the revision-0 bump pair:* With $T_2 + T_3$ restored, the old $W_1$-only pair ($A_2^{\mathrm{old}} = 0.5875736362$) shifts the full $O(\alpha_0^2)$ mean LDOS by $\delta T_{23} = -0.0546979126\,\frac{n\alpha_0^2}{2\pi^2 R_0^3}$ ($\approx -0.055$, matching Fourier-space `W23` and real-space `K23(s)/s` integration to `1.631e-11`), confirming the reviewer's finding.

### 2(e) Redone Smooth $C^\infty$-Bump Non-Identifiability Pair for the Full $O(\alpha_0^2)$ Kernel

Let $\psi(t) = e^{-1/(1-t^2)}$ for $|t| < 1$ and $0$ otherwise. Setting $R_0 = 1$, $n = 1$, $q_1 = 4.0$, $q_2 = 6.0$, $w = 0.5$, define

$$
S_1(q) = 1 + \varepsilon\left[A_1 \psi\!\left(\frac{q - q_1}{w}\right) - A_2 \psi\!\left(\frac{q - q_2}{w}\right)\right], \qquad S_2(q) \equiv 1,
$$

now matched to the **full** $O(\alpha_0^2)$ mean-LDOS kernel $W_{\mathrm{LDOS}}^{\mathrm{tot}}(u) = W_1(u) + W_{23}(u)$: $A_1 = 1$, $A_2 = M_1^{\mathrm{tot}}/M_2^{\mathrm{tot}} = 0.6664001334$ (where $M_k^{\mathrm{tot}} = \int_{q_k-w}^{q_k+w} q^2 \psi((q-q_k)/w)\, W_{\mathrm{LDOS}}^{\mathrm{tot}}(q)\, dq$), and $\varepsilon = \frac{1}{2} e / \max(A_1, A_2)$. In units of $n\alpha_0^2 / (2\pi^2 R_0^3)$:

1. **Far-field transport invisibility:** $S_1(q) \equiv S_2(q) = 1$ identically on $[0, 3.5]$, covering $[0, 2 k_0]$ for all $k_0 R_0 \le 1.75$ (in the quasistatic regime $k_0 R_0 \ll 1$, finite-$k_0$ corrections are $O((k_0 R_0)^2)$ because $h_1$ is Schwartz).
2. **Necessary positivity conditions ($S_1 \ge 0$ and $g_2 \ge 0$):** On $[0, 8]$, $\min_q S_1(q) = 0.6668 > 0$, and $|h_1(r)| \le (2\pi^2 n)^{-1}\int_0^\infty q^2 |S_1(q) - 1|\, dq = 0.6122830408 < 1$ implies $g_{2,1}(r) = 1 + h_1(r) \ge 0.3877169592 > 0$ for all $r \ge 0$. *(Necessary conditions only; full canonical point-process realizability remains open.)*
3. **Full $O(\alpha_0^2)$ single-point mean-LDOS invisibility ($\Delta = 0$):** $\delta T_1(0) = -0.0012915123$ and $\delta T_{23}(0) = +0.0012915123$ cancel identically: $\delta T_1(0) + \delta T_{23}(0) = 0$ to `< 1e-50`. (The $n = m$ self term and coherent $g_2 = 1$ contribution are independent of $h$ and cancel identically.)
4. **Full $O(\alpha_0^2)$ two-point CDOS separation ($\Delta > 0$):**
   - *Factorized cavity ($\Omega_1 = B_{R_0}(\mathbf{r}_1)^c, \Omega_2 = B_{R_0}(\mathbf{r}_2)^c$):* The Fourier evaluator passes the $\Delta = 0$ self-check (`1.656e-06`) and separates $S_1$ from $S_2$ with sign changes across $\delta = 0.5, 1.0, 2.0, 2.5$: $\delta\mathrm{CDOS}^{\mathrm{fact}}(0.5) = -0.03037789$, $\delta\mathrm{CDOS}^{\mathrm{fact}}(1.0) = -0.00655858$, $\delta\mathrm{CDOS}^{\mathrm{fact}}(2.0) = +0.00509241$, $\delta\mathrm{CDOS}^{\mathrm{fact}}(2.5) = -0.00181190$.
   - *Disjoint double-ball cavity ($\Omega = \mathbb{R}^3 \setminus (B_{R_0}(\mathbf{r}_1) \cup B_{R_0}(\mathbf{r}_2))$, $\Delta \ge 2 R_0$):* In the quasistatic window $R_0 \ll \Delta \ll k_0^{-1}$, $T_1^{\mathrm{db}}(\Delta) \to 0$ (since $h_1$ is Schwartz) while $T_2^{\mathrm{db}}(\Delta) \to T_2(0)$ and $T_3^{\mathrm{db}}(\Delta) \to T_3(0)$ (error $O((R_0/\Delta)^3, (k_0\Delta)^2)$), so $\delta\mathrm{CDOS}^{\mathrm{db}}(\Delta) \to \delta T_{23}(0) = -\delta T_1(0) = +0.0012915123 \neq 0$ (modulated by $\operatorname{sinc}(k_0\Delta)$ at finite $k_0\Delta$, verified to `9.049e-05` at $k_0 = 0.02, \Delta = 50$).

**What this does and does not imply.** Far-field transport ($\ell_s, \ell^*$ as functions of $k_0$, or angular scattering) probes $S(q)$ over the band $q \le 2 k_0$; single-point mean LDOS at a single frequency provides **one scalar linear functional** of $S(q) - 1$ over all $q \in (0, \infty)$ and **cannot** fix $S(q)$ on $q \le 2 k_0$ (so neither observable contains the other). The witness $(S_1, S_2)$ shows only that distance-resolved two-point CDOS (a one-parameter family of functionals indexed by $\Delta > 0$) separates pairs indistinguishable by both $q \le 2 k_0$ transport and single-frequency mean LDOS at $\Delta = 0$. *(Revision-1 correction: The false claim that far-field information is contained in the single mean-LDOS value has been removed.)*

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

All results above are verified deterministically by `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (using Python 3.13, `python-flint 0.9.0`, `mpmath 1.4.1`, `sympy 1.14.0`, `numpy 2.5.4`, `scipy 1.18.1`), producing byte-identical output across repeated runs and a fresh remote clone (`check_output.txt`, `summary.json`, `data/certificates.json`), and audited by `python3 -B tamper_test.py` (`19/19` rejected with exact expected error substrings covering corrupted rational determinants, Gram condition-number inflation, missing $\sqrt{\cdot}$ on the $q$-space data-inversion amplification, Lambert-$W$ bounds, 1st-Born coefficients, dropped $W_{23}(0^+) = -4/9$, claimed zero $T_2+T_3$ shift for the revision-0 bump pair, blind roots, $T_1$-only hyperuniform tail, revision-0 bump amplitude, Leseur Eqs. (31)/FWHM/ball-average, de Sousa $k\ell_{\mathrm{tr}}$, active non-PSD media, 3-point CDOS triangle violation, negative $S(q)$, and manifest SHA-256 mismatch).

## Verified References

1. K. Vynck, R. Pierrat, R. Carminati, L. S. Froufe-Pérez, F. Scheffold, R. Sapienza, S. Vignolini, and J. J. Sáenz, *Light in correlated disordered media*, Rev. Mod. Phys. **95**, 045003 (2023), [`arXiv:2106.13892v2`](https://arxiv.org/abs/2106.13892v2), [`10.1103/revmodphys.95.045003`](https://doi.org/10.1103/revmodphys.95.045003). (HTML opened; Secs. V.3.2, V.4, VII.3, Appendix D.)
2. O. Leseur, R. Pierrat, and R. Carminati, *Spatial correlations of the spontaneous decay rate as a probe of dense and correlated disordered materials*, Eur. Phys. J. Spec. Top. **226**, 1423–1432 (2017), [`arXiv:1609.03729v1`](https://arxiv.org/abs/1609.03729v1), [`10.1140/epjst/e2016-60251-9`](https://doi.org/10.1140/epjst/e2016-60251-9). (HTML opened; Eqs. (16), (18), (21), (25)–(31).)
3. N. de Sousa, J. J. Sáenz, F. Scheffold, A. García-Martín, and L. S. Froufe-Pérez, *Fluctuations of the electromagnetic local density of states as a probe for structural phase switching*, Phys. Rev. A **94**, 043832 (2016), [`arXiv:1606.04005v2`](https://arxiv.org/abs/1606.04005v2), [`10.1103/physreva.94.043832`](https://doi.org/10.1103/physreva.94.043832). (HTML opened; Eqs. (8)–(11), Appendix B Eq. (14).)
4. A. Canaguier-Durand, R. Pierrat, and R. Carminati, *Cross density of states and mode connectivity: Probing wave localization in complex media*, Phys. Rev. A **99**, 013835 (2019), [`arXiv:1807.03716v2`](https://arxiv.org/abs/1807.03716v2), [`10.1103/physreva.99.013835`](https://doi.org/10.1103/physreva.99.013835). (HTML opened; Eqs. (1)–(4), Appendices A and C.)
5. A. Cazé, R. Pierrat, and R. Carminati, *Spatial coherence in complex photonic and plasmonic systems*, Phys. Rev. Lett. **110**, 063903 (2013), [`arXiv:1207.3945v4`](https://arxiv.org/abs/1207.3945v4), [`10.1103/physrevlett.110.063903`](https://doi.org/10.1103/physrevlett.110.063903). (HTML opened; Eq. (1) and CDOS definition.)
6. F. Riboli, F. Uccheddu, G. Monaco, N. Caselli, F. Intonti, M. Gurioli, and S. E. Skipetrov, *Tailoring correlations of the local density of states in disordered photonic materials*, Phys. Rev. Lett. **119**, 043902 (2017), [`arXiv:1609.01975v3`](https://arxiv.org/abs/1609.01975v3), [`10.1103/physrevlett.119.043902`](https://doi.org/10.1103/physrevlett.119.043902). (HTML opened; Eqs. (S1), (S10), (S11).)
