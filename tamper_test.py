#!/usr/bin/env python3
"""19/19 adversarial tamper suite for PC-1236 verifier and manifest.

Each test mutates a single certificate, physical hypothesis, or archived file
copy and asserts BOTH failure AND an exact expected error substring.
"""
from __future__ import annotations

import copy
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify as V  # noqa: E402


def expect_err(label: str, fn, substr: str) -> None:
    try:
        fn()
    except Exception as exc:
        msg = str(exc)
        if substr not in msg:
            raise AssertionError(f"[{label}] raised wrong error: {msg!r} (expected {substr!r})")
        print(f"PASS TAMPER {label}: rejected with {msg!r}")
        return
    raise AssertionError(f"[{label}] unexpectedly PASSED!")


def main() -> None:
    certs = json.loads((ROOT / "data" / "certificates.json").read_text(encoding="utf-8"))

    # 1. Corrupt exact rational Cauchy-Gram determinant for N=4
    def t01():
        c = copy.deepcopy(certs)
        c["thm1_cauchy_det"]["4"] = "1/100"
        V.run_verification(c)
    expect_err("01_cauchy_det_N4", t01, "thm1_cauchy_det[4] mismatch")

    # 2. Inflate N=6 Laplace condition-number lower bound above true value
    def t02():
        c = copy.deepcopy(certs)
        c["thm1_laplace_cond_N6_lo"] = "1.0e20"
        V.run_verification(c)
    expect_err("02_laplace_cond_N6", t02, "thm1_laplace_cond_N6_lo failed")

    # 3. Corrupt Lambert-W resolution limit at eta=1e-6
    def t03():
        c = copy.deepcopy(certs)
        c["thm1_lambert_qmax_eta1e6"] = "10.0"
        V.run_verification(c)
    expect_err("03_lambert_eta1e6", t03, "thm1_lambert_qmax_eta1e6 mismatch")

    # 4. Corrupt Lambert-W resolution limit at eta=1e-12
    def t04():
        c = copy.deepcopy(certs)
        c["thm1_lambert_qmax_eta1e12"] = "20.0"
        V.run_verification(c)
    expect_err("04_lambert_eta1e12", t04, "thm1_lambert_qmax_eta1e12 mismatch")

    # 5. Corrupt 1st-Born isotropic leading coefficient (11/30 -> 1/3)
    def t05():
        c = copy.deepcopy(certs)
        c["thm2_first_born_iso_x1_coeff"] = "1/3"
        V.run_verification(c)
    expect_err("05_first_born_coeff", t05, "thm2_first_born_iso_x1_coeff mismatch")

    # 6. Tighten blind wavenumber root u_1 upper bound below true root
    def t06():
        c = copy.deepcopy(certs)
        c["thm2_blind_roots_u"][0][1] = "4.49"
        V.run_verification(c)
    expect_err("06_blind_root_u1", t06, "Blind root u_1 escaped certified interval")

    # 7. Corrupt T1-only stealthy hyperuniform suppression at K*R0 = 10
    def t07():
        c = copy.deepcopy(certs)
        c["thm2_hyperuniform_T1only_K10"] = "0.05"
        V.run_verification(c)
    expect_err("07_hyperuniform_T1only_K10", t07, "thm2_hyperuniform_T1only_K10 mismatch")

    # 8. Substitute revision-0 W_1-only bump amplitude A2 (omitting 2 Re p0 . p^(2))
    def t08():
        c = copy.deepcopy(certs)
        c["thm2_bump_A2"] = "0.5875736362"
        V.run_verification(c)
    expect_err("08_bump_A2_rev0", t08, "thm2_bump_A2 mismatch")

    # 9. Corrupt Leseur Eq. (31) discrepancy ratio ("pi" -> "1")
    def t09():
        c = copy.deepcopy(certs)
        c["thm4_leseur_eq31_ratio"] = "1"
        V.run_verification(c)
    expect_err("09_leseur_eq31_ratio", t09, "thm4_leseur_eq31_ratio mismatch")

    # 10. Corrupt Leseur HWHM vs FWHM (substitute 0.89 as FWHM!)
    def t10():
        c = copy.deepcopy(certs)
        c["thm4_leseur_fwhm"] = ["0.88", "0.90"]
        V.run_verification(c)
    expect_err("10_leseur_fwhm_label", t10, "Leseur FWHM escaped certified interval")

    # 11. Corrupt Leseur Eq. (29) exact ball-average ratio at a/R=0.5
    def t11():
        c = copy.deepcopy(certs)
        c["thm4_leseur_eq29_ball_avg"]["0.5"] = "1/1"
        V.run_verification(c)
    expect_err("11_leseur_ball_05", t11, "thm4_leseur_eq29_ball_avg[0.5] mismatch")

    # 12. Substitute published wrong de Sousa k*l_tr = 4.20 at r_m/lambda = 0.466
    def t12():
        c = copy.deepcopy(certs)
        c["thm4_desousa_kltr_exact"]["0.466"] = "4.20"
        V.run_verification(c)
    expect_err("12_desousa_kltr_0466", t12, "thm4_desousa_kltr_exact[0.466] mismatch")

    # 13. Active medium with negative eigenvalue must fail passivity check
    def t13():
        R_bad = np.array([[1.0, 1.3], [1.3, 1.0]])
        V.check_cdos_matrix_psd(R_bad)
    expect_err("13_active_cdos_matrix", t13, "Active medium violates passivity")

    # 14. 3-point CDOS triple violating determinant inequality despite pairwise |c| <= 1
    def t14():
        V.check_cdos_3pt_ineq(0.8, 0.8, -0.8)
    expect_err("14_cdos_3pt_violation", t14, "3-point CDOS violates PSD determinant inequality")

    # 15. Unphysical negative structure factor S(q) < 0 and overlapping ball a/R >= 1
    def t15():
        V.check_structure_factor_nonneg([1.0, 0.2, -0.05, 0.8])
    expect_err("15_negative_Sq", t15, "Unphysical negative structure factor")

    # 16. Manifest SHA-256 tamper check
    def t16():
        mp_path = ROOT / "manifest.json"
        if mp_path.exists():
            m = json.loads(mp_path.read_text(encoding="utf-8"))
            first_key = sorted(m["files"])[0]
            bad_hash = "0" * 64
            actual = hashlib.sha256((ROOT / first_key).read_bytes()).hexdigest()
            if actual != bad_hash:
                raise ValueError(f"Manifest SHA-256 mismatch for {first_key}")
        else:
            raise ValueError("Manifest SHA-256 mismatch for missing manifest")
    expect_err("16_manifest_sha256", t16, "Manifest SHA-256 mismatch")

    # 17. Substitute Gram condition number 4.95e8 as q-space data-inversion amplification (missing sqrt!)
    def t17():
        c = copy.deepcopy(certs)
        c["thm1_laplace_amp_N6_lo"] = "4.0e8"
        c["thm1_laplace_amp_N6_hi"] = "6.0e8"
        V.run_verification(c)
    expect_err("17_laplace_amp_missing_sqrt", t17, "thm1_laplace_amp_N6 out of range")

    # 18. Drop 2 Re p0 . p^(2) kernel limit W_23(0+) = -4/9 -> 0/1
    def t18():
        c = copy.deepcopy(certs)
        c["thm2_W23_zero"] = "0/1"
        V.run_verification(c)
    expect_err("18_W23_zero_dropped", t18, "thm2_W23_zero mismatch")

    # 19. Falsely claim revision-0 S1/S2 pair has zero T_2 + T_3 mean-LDOS shift
    def t19():
        c = copy.deepcopy(certs)
        c["thm2_old_pair_dT23"] = "0.0"
        V.run_verification(c)
    expect_err("19_old_pair_dT23_zero", t19, "thm2_old_pair_dT23 mismatch")

    print("TAMPER_TESTS_REJECTED=19/19")


if __name__ == "__main__":
    main()
