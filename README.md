# PC-1236: Identifiability, Evanescent Ill-Conditioning, and Born-Series Bounds for Near-Field LDOS and CDOS Inverse Problems

Partial-result submission to [OpenRSI Physics Commons `PC-1236`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001236) (*"Inferring bulk structural statistics from near-field LDOS and CDOS measurements"*).

## Main Result

This repository proves and certifies exact analytical and numerical bounds determining which bulk structural statistics of a lossless, transparent disordered dielectric can and cannot be recovered from single-point LDOS and two-point CDOS measurements, together with a verbatim mathematical audit of five primary open-access sources cited in Vynck et al., Rev. Mod. Phys. **95**, 045003 (2023) ([`arXiv:2106.13892v2`](https://arxiv.org/abs/2106.13892v2), Secs. V.4, VII.3):

1. **Theorem 1 (Evanescent Weyl Kernels, Cauchy–Gram Ill-Conditioning, Lambert-$W$ Ceiling & Symmetry-Plane Parity Degeneracy):** Verifies Vynck et al. (2023) Eqs. (140)–(141) to `9.723e-63` / `0.000e+00`; proves exact rational Cauchy–Gram determinants for $N=2,4,6,8$ of the $q$-space Gram matrix $G_N = A_N A_N^*$ ($\kappa_2(G_6) = 4.94944680 \times 10^8$, data-inversion amplification $\sqrt{\kappa_2(G_6)} = 2.22473522 \times 10^4$; fixed-$q$ depth kernel has rank 1 and gives no depth resolution); certifies the Lambert-$W$ resolution ceiling ($q_{\max} z = 10.2334134765$ at $\eta = 10^{-6}$, $17.6884207909$ at $\eta = 10^{-12}$, ratio $1.7284966382$); and proves mirror-parity invariance of axis-aligned point LDOS strictly on the symmetry plane (`0.00e+00`) vs. two-point cross-polarized CDOS (separation `0.03877420`), while explicitly reporting that point LDOS at the off-plane CDOS sites $\mathbf{r}_L, \mathbf{r}_R$ already distinguishes the two arrangements (`zz` separation `0.04681097`, trace `0.06627432`).
2. **Theorem 2 (Born Cancellation, Full-Wave Cavity FT, Full $O(\alpha_0^2)$ $S(q)$ Kernels & Non-Identifiability Pair):** Proves exact 1st-Born cancellation of $x^{-4} \dots x^0$ in isotropic LDOS (leaving $+\frac{11}{30\pi}\frac{\alpha_0 k_0^2}{R}$) vs. $O(\alpha_0 R^{-3}) P_2(\cos\theta)$ for projected dipoles; derives the exact full-wave retarded cavity-excluded Green's FT $\mathbf{F}(\mathbf{p}; k_0, R_0)$ (`5.709e-13`); derives the **complete** $O(\alpha_0^2)$ quasistatic pair kernels $W_{\mathrm{LDOS}}^{\mathrm{tot}} = W_1 + W_{23}$ and $W_{\mathrm{CDOS}}^{\mathrm{fact}} = W_1 j_0 + W_{23}^{\mathrm{fact}}$ including both $2\operatorname{Re}(\mathbf{p}_0\cdot\mathbf{p}^{(2)})$ interference terms (exact closed form with $W_{23}(0^+) = -4/9$, asymptotic $-\pi/(8u)$), clarifying that the hyperuniform ratio (`0.0912384545` at $K R_0 = 10$) and five certified roots $\tan u_m = u_m$ apply strictly to $W_1$ (and $F_\parallel$), not $W_{\mathrm{LDOS}}^{\mathrm{tot}}$; audits the revision-0 pair ($\delta T_{23} = -0.0546979126$); and constructs a redone smooth $C^\infty$-bump pair ($A_2 = 0.6664001334$, $S \ge 0.6668$, $|h| \le 0.6122830408$, identical $q \le 2k_0$ transport and full $O(\alpha_0^2)$ mean LDOS) separated by two-point CDOS in both factorized and disjoint double-ball cavities.
3. **Theorem 3 (Passivity Cone, Coupled-Dipole Cluster & Riboli Convolution):** Certifies the 3-point CDOS determinant inequality, exact 3D vacuum connectivities, 16-dipole optical-theorem power conservation (`3.331e-16`), and Riboli et al. (2017) Eqs. (S10)–(S11) (`1.488e-24`, `0.000e+00`).
4. **Theorem 4 (Verbatim Literature Audit):** Confirms Leseur et al. (2017) Eqs. (16), (26a)–(26b) (FTC proof) and flags five published discrepancies across Leseur et al. (2017) (Eq. (28)/(30) sign flip, Eq. (31) spurious $\pi$, HWHM `0.888838119853` mislabeled as FWHM `0.89`, Eq. (29) exact ball-average ratio `64/27` at $a/R=0.5$ and `1000000/6859` at $a/R=0.9$) and de Sousa et al. (2016) (App. B Eq. (14) $k\ell_{\mathrm{tr}}$ overestimated by $3.4103\times$ / $3.3747\times$: true values `8.154628` and `1.244550`), plus minor typos in Canaguier-Durand et al. (2019) Eqs. (2) and (4).

## Contents

- `proof.md` — Complete self-contained proofs, tables, scope boundaries, and verified references.
- `verify.py` / `verify.sh` — Deterministic exact-rational (`Fraction`), SymPy, 80-dps Arb (`python-flint`), 60-dps `mpmath`, and coupled-dipole verifier.
- `tamper_test.py` — `19/19` adversarial tamper tests asserting exact expected error substrings.
- `data/certificates.json` — Certified rational fractions, Arb enclosures, and audit constants verified by `verify.py`.
- `summary.json` / `check_output.txt` — Canonical deterministic verification output.
- `manifest.json` — SHA-256 manifest of all repository artifacts.
- `log.md` — Chronological development log documenting catches and corrections.
- `trace/events.jsonl` — Redacted research trajectory.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

Dependencies: Python 3.13, `python-flint`, `mpmath`, `sympy`, `numpy`, `scipy`.

## License

Text and data under CC BY 4.0; code under Apache-2.0.
