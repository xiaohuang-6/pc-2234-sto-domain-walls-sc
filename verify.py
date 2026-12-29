#!/usr/bin/env python3
"""Strict reproducible verifier + 34-case tamper suite for PC-2234.

Refuses python3 -O / PYTHONOPTIMIZE=1 (exit code 2).
Usage:
    python3 -B verify.py [--run-tamper]
"""

import csv
import hashlib
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

# Refuse optimized execution before any check runs (asserts must never be stripped).
if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python execution (-O / PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"

LEAK_PATTERNS = [
    re.compile(r"/pscratch/"),
    re.compile(r"/global/homes/"),
    re.compile(r"\bxhuang6\b"),
    re.compile(r"\blogin\d+\b"),
    re.compile(r"\bnid\d+\b"),
    re.compile(r"\bgho_[A-Za-z0-9_]+\b"),
    re.compile(r"\bghp_[A-Za-z0-9_]+\b"),
    re.compile(r"\bglpat-[A-Za-z0-9_\-]+\b"),
    re.compile(r"alumni\.emory\.edu"),
    re.compile(r"\bm5446\b"),
    re.compile(r"\b64[01]\d{5}\b"),
    re.compile(r"\bINC\d{7}\b"),
]


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_csv(path: pathlib.Path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def check_manifest(root: pathlib.Path):
    mp = root / "manifest.json"
    if not mp.exists():
        raise ValueError("Missing manifest.json")
    manifest = json.loads(mp.read_text(encoding="utf-8"))
    files = manifest.get("files", {})
    if manifest.get("file_count") != len(files):
        raise ValueError("manifest file_count mismatch")
    for rel, meta in sorted(files.items()):
        p = root / rel
        if not p.exists():
            raise ValueError(f"Missing manifest entry: {rel}")
        if p.stat().st_size != meta["size_bytes"]:
            raise ValueError(f"Size mismatch for {rel}")
        if sha256_file(p) != meta["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {rel}")
    return len(files)


def scan_pyc_and_leaks(root: pathlib.Path):
    pyc_count = 0
    leak_hits = 0
    for p in root.rglob("*"):
        if ".git" in p.parts:
            continue
        if p.suffix in (".pyc", ".pyo") or "__pycache__" in p.parts:
            pyc_count += 1
        if p.is_file() and p.name != "verify.py":
            txt = p.read_text(encoding="utf-8", errors="ignore")
            for pat in LEAK_PATTERNS:
                if pat.search(txt):
                    leak_hits += 1
                    print(f"LEAK_HIT file={p.relative_to(root)} pattern={pat.pattern}", file=sys.stderr)
    return pyc_count, leak_hits


def verify_scientific_invariants(data_dir: pathlib.Path):
    """Verify all physical, mathematical, numerical, and schema invariants."""
    certs = json.loads((data_dir / "analytic_certs.json").read_text(encoding="utf-8"))
    audit = json.loads((data_dir / "primary_sources_audit.json").read_text(encoding="utf-8"))
    summary = json.loads((data_dir / "sim_summary.json").read_text(encoding="utf-8"))

    if certs.get("schema") != "pc2234-analytic-certs/3":
        raise ValueError("Bad analytic_certs schema")

    # Schema & zero fake booleans in primary_sources_audit.json
    if audit.get("schema") != "pc2234-primary-sources-audit/1":
        raise ValueError("Bad primary_sources_audit schema")
    if set(audit.keys()) != {"schema", "checked_by_calculation", "manual_reading_only"}:
        raise ValueError("Unexpected keys in primary_sources_audit.json")
    audit_text = json.dumps(audit).lower()
    if '"verified"' in audit_text or '"confirmed"' in audit_text:
        raise ValueError("Forbidden hardcoded verified/confirmed boolean in audit")
    if len(audit["checked_by_calculation"]) < 5 or len(audit["manual_reading_only"]) < 8:
        raise ValueError("Incomplete primary source audit coverage")

    # Background: Sapriel compatibility & Noad et al. (2016) Fig. 9 attribution
    bg = certs["background_sapriel_and_noad_fig9"]
    if bg.get("role") != "background_verification_not_new_theorem":
        raise ValueError("Orientation argument must be labeled background, not new theorem")
    if "Noad et al. (2016)" not in bg.get("credited_orientation_argument", ""):
        raise ValueError("Missing explicit credit to Noad et al. (2016) Fig. 9")
    for key in ("sapriel_ZX_residual", "sapriel_ZY_residual", "sapriel_XY_residual"):
        if bg[key] != "0":
            raise ValueError(f"Nonzero Sapriel residual {key}={bg[key]}")
    if not bg["matches_2601_13654_fig3a_rounded_55_35"]:
        raise ValueError("Sapriel (110) angle bound check failed")
    ang = bg["angle_110_arctan_sqrt2_deg"]
    if not (54.735 < ang["lo_float"] <= ang["hi_float"] < 54.736):
        raise ValueError("Invalid arctan(sqrt(2)) enclosure")

    # Theorem 1: Morozovska Table 1 audit & exact Poschl-Teller / TF identities
    t1 = certs["theorem1_lgd_audit_and_pt"]
    if t1["poschl_teller_ode_residual"] != "0":
        raise ValueError("Nonzero Poschl-Teller ODE residual")
    if t1["thomas_fermi_fourier_residual"] != "0":
        raise ValueError("Nonzero Thomas-Fermi Fourier residual")
    if not (3.51 < t1["s11_calc_1e12"]["lo_float"] < 3.53):
        raise ValueError("s11 mismatch")
    if not (0.881 < t1["R11_calc_1e19"]["lo_float"] < 0.883):
        raise ValueError("R11 mismatch")
    if not (-0.11 < t1["Q11_sq_vs_table"]["rel_diff"]["lo_float"] < -0.09):
        raise ValueError("Q11 discrepancy bound broken")
    if not (-0.17 < t1["Q12_sq_vs_table"]["rel_diff"]["lo_float"] < -0.14):
        raise ValueError("Q12 discrepancy bound broken")
    if not (5.63 < t1["phi0_cal_pm"]["lo_float"] < 5.65):
        raise ValueError("Calibrated Phi0 out of range")
    if not (17.8 < t1["phi0_raw_pm"]["lo_float"] < 17.9):
        raise ValueError("Raw Table 1 Phi0 out of range")
    if not (5.2e-4 < t1["ca_minus_1_cal"]["lo_float"] < 5.4e-4):
        raise ValueError("Calibrated c/a-1 out of range")
    if not (0.819 < t1["a11_sig_1e9"] < 0.821 and 1.395 < t1["a12_sig_conv1_1e9"] < 1.397):
        raise ValueError("Morozovska a11/a12^sig check failed")
    if not (0.932 < t1["b11_sig_1e50"] < 0.935 and 3.878 < t1["b12_sig_conv1_1e50"] < 3.880):
        raise ValueError("Morozovska b11/b12^sig check failed")

    # Theorem 2: SC-GL dilution bounds & exact inversion
    t2 = certs["theorem2_scgl_dilution"]
    if t2["sympy_inversion_residual"] != "0":
        raise ValueError("Nonzero SC-GL inversion residual")
    if not (t2["strictly_below_1pct_2nm"] and t2["strictly_below_1pct_8nm"]):
        raise ValueError("Bare twin-wall bound failed")
    if not (63.2 < t2["gamma_buzdin_10pct_nm"]["lo_float"] < 63.3):
        raise ValueError("Buzdin 10% Gamma bound mismatch")
    if not (69.0 < t2["gamma_exact_da1_10pct_nm"]["lo_float"] < 72.0):
        raise ValueError("Exact PT 10% Gamma bound mismatch")
    if not (0.099999 < t2["check_exact_inversion_dTc"]["lo_float"] <= t2["check_exact_inversion_dTc"]["hi_float"] < 0.100001):
        raise ValueError("Exact inversion round-trip check failed")

    # Theorem 3: Unified 3D/slab anisotropy, Fang-Howard, Eq. (5), SQUID
    t3 = certs["theorem3_interior_and_eq5"]
    if t3["fang_howard_z0_exponent_sympy"] != "1/3":
        raise ValueError("Fang-Howard exponent != 1/3")
    if not (0.439 < t3["eps_perp_Z_over_XY"]["lo_float"] <= t3["eps_perp_Z_over_XY"]["hi_float"] < 0.441):
        raise ValueError("eps_perp^Z / eps_perp^XY must equal eps_c/eps_a = 0.44")
    if not (0.760 < t3["fh_z0_Z_over_XY"]["lo_float"] <= t3["fh_z0_Z_over_XY"]["hi_float"] < 0.761):
        raise ValueError("Corrected Fang-Howard z0_Z/z0_XY must be (11/25)^(1/3) ~ 0.7606")
    if not (1.314 < t3["fh_n3D_eff_Z_over_XY"]["lo_float"] <= t3["fh_n3D_eff_Z_over_XY"]["hi_float"] < 1.316):
        raise ValueError("n3D_eff ratio mismatch")
    if not (0.663 < t3["lst_omega_Eu_over_A2u"]["lo_float"] < 0.664):
        raise ValueError("LST omega ratio mismatch")
    for k_res in ("to_trace_P2_sympy_residual", "to_trace_3d_spherical_residual", "slab_coulomb_integral_residual"):
        if t3[k_res] != "0":
            raise ValueError(f"Nonzero unified slab/3D residual {k_res}={t3[k_res]}")
    u_cross = t3["slab_to_P2_crossover_qd"]
    if not (2.821 < u_cross["lo_float"] <= u_cross["hi_float"] < 2.822):
        raise ValueError("Slab P2 crossover q*d root mismatch")
    if not (t3["eq5_naive_exceeds_LO1_21p3meV"] and t3["eq5_spectro_below_LO1_21p3meV"]):
        raise ValueError("Eq. (5) unit audit failed")
    if not t3["squid_contrast_below_0p003"]:
        raise ValueError("SQUID PSF contrast bound failed")
    sp0, sp1 = t3["eq6_t2g_k0_splittings_meV"]
    if not (4.0 < sp0 < 4.1 and 31.4 < sp1 < 31.6):
        raise ValueError(f"Eq. (6) t2g splittings unexpected: {sp0}, {sp1}")

    # C++17 numerical invariants & cross-checks against exact closed-form theorems
    if summary.get("standard") != "ISO C++17":
        raise ValueError("Bad C++ standard metadata")
    if "disloc_wall_dTc_SCGL" in summary:
        raise ValueError("Withdrawn unsupported claim disloc_wall_dTc_SCGL must not appear in sim_summary.json")
    if "mu_star_perp_dTc_rel_n1e20" in summary or "mu_star_par_geom_dTc_rel_n1e20" in summary:
        raise ValueError("Withdrawn split out-of-plane/in-plane mu* keys must not appear in sim_summary.json")
    if summary["max_pt_polar_rel_err"] >= 1.0e-3:
        raise ValueError(f"Polar PT error too large: {summary['max_pt_polar_rel_err']}")
    if summary["max_pt_scgl_rel_err"] >= 1.0e-2:
        raise ValueError(f"SC-GL PT error too large: {summary['max_pt_scgl_rel_err']}")
    if summary["max_wall_residual"] >= 1.0e-2:
        raise ValueError(f"Polar wall PDE residual too large: {summary['max_wall_residual']}")
    if summary["hh_softening_frac_thick_4K"] <= summary["hh_softening_frac_narrow_4K"]:
        raise ValueError("Thick Schiaffino-Stengel wall must soften polar mode more strongly than narrow wall")

    # Round 2 Theorem 1: exact apples-to-apples depolarization suppression & Eq. (5) hardening
    if not (4.4 < summary["hh_Pperp_unscr_4K_uC_cm2"] < 4.5):
        raise ValueError(f"Unexpected unscreened P_perp: {summary['hh_Pperp_unscr_4K_uC_cm2']}")
    if not (280.0 < summary["hh_depol_supp_ins_x"] < 292.0):
        raise ValueError(f"Apples-to-apples insulating depol suppression mismatch: {summary['hh_depol_supp_ins_x']}")
    if not (9.5 < summary["hh_depol_supp_met_x"] < 10.2):
        raise ValueError(f"Apples-to-apples metallic depol suppression mismatch: {summary['hh_depol_supp_met_x']}")
    if not (28.5 < summary["hh_tf_restore_met_x"] < 29.5):
        raise ValueError(f"TF restoration ratio mismatch: {summary['hh_tf_restore_met_x']}")
    if not (0.0 < summary["hh_Pperp_met_eq5_4K_uC_cm2"] < summary["hh_Pperp_met_4K_uC_cm2"]):
        raise ValueError("Eq. (5) doping hardening must reduce P_perp at n=1e20 relative to bare TF")
    if summary["hh_Pperp_met_4K_uC_cm2"] <= summary["hh_Pperp_ins_4K_uC_cm2"]:
        raise ValueError("Metallic screening must allow larger P_perp than insulating depolarization limit")

    # Cross-checks C++17 vs Arb
    if abs(summary["bare_wall_8nm_100pct_dTc"] - t2["dTc_8nm_da1_xiGL100"]["lo_float"]) > 1.0e-4:
        raise ValueError("C++17 vs Arb 8 nm bare-wall dTc mismatch")
    if abs(summary["bare_wall_2nm_100pct_dTc"] - t2["dTc_2nm_da1_xiGL100"]["lo_float"]) > 1.0e-4:
        raise ValueError("C++17 vs Arb 2 nm bare-wall dTc mismatch")
    if abs(summary["lst_omega_Eu_over_A2u"] - t3["lst_omega_Eu_over_A2u"]["lo_float"]) > 1.0e-6:
        raise ValueError("C++17 vs Arb LST ratio mismatch")
    if abs(summary["fh_z0_Z_over_XY"] - t3["fh_z0_Z_over_XY"]["lo_float"]) > 1.0e-6:
        raise ValueError("C++17 vs Arb Fang-Howard z0 ratio mismatch")
    if abs(summary["fh_n3D_eff_Z_over_XY"] - t3["fh_n3D_eff_Z_over_XY"]["lo_float"]) > 1.0e-6:
        raise ValueError("C++17 vs Arb Fang-Howard n3D_eff ratio mismatch")
    if abs(summary["squid_peak_ratio_wall_to_dom"] - t3["squid_8nm_to_20um_peak_ratio"]["lo_float"]) > 1.0e-6:
        raise ValueError("C++17 vs Arb SQUID contrast ratio mismatch")

    # Round 2 Theorem 3: exact zero 3D contrast & unified finite-layer slab crossover
    if summary["mu_3D_max_abs_diff"] >= 1.0e-12:
        raise ValueError(f"Full 3D anisotropic average must vanish by SO(3): {summary['mu_3D_max_abs_diff']}")
    if not (summary["slab_thin_dmu"] > 0.0 and summary["slab_thick_dmu"] < 0.0):
        raise ValueError("Unified slab Coulomb must reverse sign from thin (+, favors X/Y) to thick (-, favors Z)")
    if not (1.5 < summary["slab_coulomb_cross_kFd"] < 2.6):
        raise ValueError(f"Unexpected slab Coulomb crossover kFd: {summary['slab_coulomb_cross_kFd']}")
    if not (2.5 < summary["slab_to_cross_kFd"] < 3.6):
        raise ValueError(f"Unexpected slab TO crossover kFd: {summary['slab_to_cross_kFd']}")

    if summary["disloc_wall_period_area_a2"] >= 0.01 * summary["disloc_single_area_a2"]:
        raise ValueError("Converged wall per-period softened area must be distinct from single dislocation area")
    if summary["disloc_wall_conv_rmin_200nm"] <= 0.95:
        raise ValueError("Converged infinite-like dislocation wall must decay near r_min~1 by 200 nm")
    if summary["disloc_wall_patch17_rmin_200nm"] >= 0.70:
        raise ValueError("17-dipole patch truncation comparison broken")
    if summary["volcano_critical_dFE"] <= 0.0:
        raise ValueError("Missing positive volcano critical dFE crossover")

    # CSV row-count and finiteness checks
    expected_rows = {
        "twin_wall_profiles.csv": 500,
        "polar_screening_scan.csv": 144,
        "polar_softmode_spectrum.csv": 108,
        "sc_gl_phase_diagram.csv": 180,
        "dislocation_vs_twin_wall.csv": 5,
        "interior_mechanisms.csv": 15,
        "squid_psf_comparison.csv": 6,
    }
    str_cols = {"wall_type", "regime", "mode", "defect_type", "model_kind", "geometry"}
    for fname, min_rows in expected_rows.items():
        rows = load_csv(data_dir / fname)
        if len(rows) < min_rows:
            raise ValueError(f"Too few rows in {fname}: {len(rows)} < {min_rows}")
        for r in rows:
            for k, v in r.items():
                if k in str_cols:
                    continue
                val = float(v)
                if not math.isfinite(val):
                    raise ValueError(f"Non-finite value in {fname} col {k}: {v}")

    # Unified finite-layer slab checks in interior_mechanisms.csv
    im_rows = load_csv(data_dir / "interior_mechanisms.csv")
    im_rows.sort(key=lambda r: float(r["d_nm"]))
    for r in im_rows:
        if not (0.760 < float(r["z0_Z_over_XY"]) < 0.761):
            raise ValueError(f"Bad z0_Z_over_XY row value: {r['z0_Z_over_XY']}")
        if abs(float(r["mu_3D_Z_minus_X"])) >= 1.0e-12:
            raise ValueError("Nonzero 3D bulk anisotropic Coulomb contrast")
    if not (float(im_rows[0]["dmu_slab_Z_minus_XY"]) > 0.0 and float(im_rows[-1]["dmu_slab_Z_minus_XY"]) < 0.0):
        raise ValueError("Slab Coulomb sign flip across d missing")
    if not (float(im_rows[0]["Tchi_rel_Z_minus_XY"]) > 0.0 and float(im_rows[-1]["Tchi_rel_Z_minus_XY"]) < 0.0):
        raise ValueError("Slab transverse TO trace sign flip across d missing")

    # Dislocation CSV distinct-area & sensitivity checks
    dw_rows = {r["defect_type"]: r for r in load_csv(data_dir / "dislocation_vs_twin_wall.csv")}
    a_conv = float(dw_rows["dislocation_wall_h32_converged"]["soft_zone_area_a2"])
    a_p17 = float(dw_rows["dislocation_wall_h32_patch17"]["soft_zone_area_a2"])
    a_sng = float(dw_rows["single_edge_dislocation"]["soft_zone_area_a2"])
    if not (0.0 < a_conv < 0.2 * a_p17 < 0.01 * a_sng):
        raise ValueError("Dislocation softened-area hierarchy broken (wall_conv << patch17 << single)")
    if float(dw_rows["dislocation_wall_h32_patch17"]["sens_dTc_c025"]) >= 0.5 * float(dw_rows["dislocation_wall_h32_patch17"]["sens_dTc_c050"]):
        raise ValueError("Pairing-map coefficient sensitivity check failed")

    # Physical monotonicity & Eq. (5) hardening checks in polar_screening_scan.csv
    scr0 = [r for r in load_csv(data_dir / "polar_screening_scan.csv") if r["wall_type"] == "hard_HH" and int(r["eq5_hardening"]) == 0 and float(r["T_K"]) == 4.0]
    scr1 = [r for r in load_csv(data_dir / "polar_screening_scan.csv") if r["wall_type"] == "hard_HH" and int(r["eq5_hardening"]) == 1 and float(r["T_K"]) == 4.0]
    scr0.sort(key=lambda r: float(r["n_cm3"]))
    scr1.sort(key=lambda r: float(r["n_cm3"]))
    kappas = [float(r["kappa_TF_nm_inv"]) for r in scr0]
    if not all(kappas[i] < kappas[i + 1] for i in range(len(kappas) - 1)):
        raise ValueError("kappa_TF not strictly increasing with n")
    ffs = [float(r["fourier_TF_factor"]) for r in scr0]
    if not all(ffs[i] > ffs[i + 1] for i in range(len(ffs) - 1)):
        raise ValueError("fourier_TF_factor not strictly decreasing with n")
    hfacs = [float(r["alpha_hard_fac"]) for r in scr1]
    if not all(hfacs[i] < hfacs[i + 1] for i in range(len(hfacs) - 1)):
        raise ValueError("Eq. (5) alpha_hard_fac not strictly increasing with n")
    for r in scr0 + scr1:
        if not (0.0 < float(r["P_perp_over_unscr"]) <= 1.0 + 1e-9):
            raise ValueError(f"Invalid P_perp_over_unscr: {r['P_perp_over_unscr']}")

    # Domain width crossover monotonicity in sc_gl_phase_diagram.csv
    dw = [r for r in load_csv(data_dir / "sc_gl_phase_diagram.csv") if r["mode"] == "domain_width"]
    dw.sort(key=lambda r: float(r["Ld_over_xiGL"]))
    dtcs = [float(r["dTc_over_Tc_num"]) for r in dw]
    if not all(dtcs[i] <= dtcs[i + 1] + 1e-12 for i in range(len(dtcs) - 1)):
        raise ValueError("Domain-width dTc not monotonic")
    if dtcs[-1] < 0.0965 or dtcs[-1] > 0.0975:
        raise ValueError(f"Domain-width plateau mismatch: {dtcs[-1]}")

    # Volcano crossover sign change
    vol = [r for r in load_csv(data_dir / "sc_gl_phase_diagram.csv") if r["mode"] == "volcano_FE"]
    vol.sort(key=lambda r: float(r["delta_alpha_FE"]))
    if not (float(vol[0]["dTc_over_Tc_num"]) > 0.0 and float(vol[-1]["dTc_over_Tc_num"]) < 0.0):
        raise ValueError("Volcano crossover did not cross zero")

    return True


def run_tamper_suite():
    """Run 34 genuine mathematical, physical, code, schema, and manifest tamper tests."""
    cases = []

    def make_case(name, mutate_fn, mode="sci"):
        cases.append((name, mutate_fn, mode))

    def edit_json(tmp, fname, fn):
        p = tmp / fname
        d = json.loads(p.read_text(encoding="utf-8"))
        fn(d)
        p.write_text(json.dumps(d), encoding="utf-8")

    def edit_csv(tmp, fname, fn):
        p = tmp / fname
        rows = load_csv(p)
        fields = list(rows[0].keys())
        fn(rows)
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)

    # 1-4: Background Sapriel & angles
    make_case("t01_sapriel_ZX_nonzero", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["background_sapriel_and_noad_fig9"].__setitem__("sapriel_ZX_residual", "e")))
    make_case("t02_sapriel_XY_nonzero", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["background_sapriel_and_noad_fig9"].__setitem__("sapriel_XY_residual", "1")))
    make_case("t03_sapriel_angle_shift", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["background_sapriel_and_noad_fig9"]["angle_110_arctan_sqrt2_deg"].__setitem__("lo_float", 55.0)))
    make_case("t04_sapriel_fig3a_flag", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["background_sapriel_and_noad_fig9"].__setitem__("matches_2601_13654_fig3a_rounded_55_35", False)))

    # 5-10: Theorem 1 Morozovska Table 1 & PT/TF residuals
    make_case("t05_pt_ode_residual", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_lgd_audit_and_pt"].__setitem__("poschl_teller_ode_residual", "1")))
    make_case("t06_tf_fourier_residual", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_lgd_audit_and_pt"].__setitem__("thomas_fermi_fourier_residual", "k")))
    make_case("t07_Q11_mismatch_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_lgd_audit_and_pt"]["Q11_sq_vs_table"]["rel_diff"].__setitem__("lo_float", 0.0)))
    make_case("t08_phi0_cal_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_lgd_audit_and_pt"]["phi0_cal_pm"].__setitem__("lo_float", 17.8)))
    make_case("t09_a12_sig_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_lgd_audit_and_pt"].__setitem__("a12_sig_conv1_1e9", 1.576)))
    make_case("t10_ca_cal_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_lgd_audit_and_pt"]["ca_minus_1_cal"].__setitem__("lo_float", 5.3e-3)))

    # 11-14: Theorem 2 SC-GL dilution & exact inversion
    make_case("t11_scgl_inv_residual", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_scgl_dilution"].__setitem__("sympy_inversion_residual", "t")))
    make_case("t12_bare_wall_flag", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_scgl_dilution"].__setitem__("strictly_below_1pct_8nm", False)))
    make_case("t13_buzdin_gamma_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_scgl_dilution"]["gamma_buzdin_10pct_nm"].__setitem__("lo_float", 31.6)))
    make_case("t14_exact_inv_roundtrip", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_scgl_dilution"]["check_exact_inversion_dTc"].__setitem__("hi_float", 0.12)))

    # 15-18: Theorem 3 interior anisotropy, Eq. (5) unit audit, SQUID contrast
    make_case("t15_fh_exponent_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_interior_and_eq5"].__setitem__("fang_howard_z0_exponent_sympy", "1/2")))
    make_case("t16_eq5_unit_audit_flag", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_interior_and_eq5"].__setitem__("eq5_spectro_below_LO1_21p3meV", False)))
    make_case("t17_squid_contrast_flag", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_interior_and_eq5"].__setitem__("squid_contrast_below_0p003", False)))
    make_case("t18_eq6_split_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_interior_and_eq5"].__setitem__("eq6_t2g_k0_splittings_meV", [1.0, 50.0])))

    # 19-20: Primary sources audit schema & forbidden boolean
    make_case("t19_audit_hardcoded_verified", lambda t: edit_json(t, "primary_sources_audit.json", lambda d: d["manual_reading_only"][0].__setitem__("verified", True)))
    make_case("t20_audit_bad_schema", lambda t: edit_json(t, "primary_sources_audit.json", lambda d: d.__setitem__("schema", "bad/0")))

    # 21-25: C++17 summary & CSV physics tampering
    make_case("t21_cpp_pt_err_spike", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("max_pt_polar_rel_err", 0.5)))
    make_case("t22_cpp_arb_dTc_mismatch", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("bare_wall_8nm_100pct_dTc", 0.15)))
    make_case("t23_csv_nan_injection", lambda t: edit_csv(t, "interior_mechanisms.csv", lambda rows: rows[0].__setitem__("mu_slab_Z", "nan")))
    make_case("t24_csv_kappa_nonmono", lambda t: edit_csv(t, "polar_screening_scan.csv", lambda rows: [r for r in rows if r["wall_type"] == "hard_HH" and int(r["eq5_hardening"]) == 0 and float(r["T_K"]) == 4.0][1].__setitem__("kappa_TF_nm_inv", "99.0")))
    make_case("t25_domain_plateau_corrupt", lambda t: edit_csv(t, "sc_gl_phase_diagram.csv", lambda rows: [r for r in rows if r["mode"] == "domain_width"][-1].__setitem__("dTc_over_Tc_num", "0.02")))

    # 26-29: Revision 1 regression guards
    make_case("t26_fh_z0_swapped_1p147", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("fh_z0_Z_over_XY", 1.14663331)))
    make_case("t27_disloc_area_copypaste", lambda t: edit_csv(t, "dislocation_vs_twin_wall.csv", lambda rows: [r for r in rows if r["defect_type"] == "dislocation_wall_h32_converged"][0].__setitem__("soft_zone_area_a2", "2.102222e+06")))
    make_case("t28_reintroduce_withdrawn_claim", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("disloc_wall_dTc_SCGL", 0.24314095414)))
    make_case("t29_noad_credit_removed", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["background_sapriel_and_noad_fig9"].__setitem__("credited_orientation_argument", "anonymous")))

    # 30-33: Revision 2 regression guards
    make_case("t30_depol_57p5x_regression", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("hh_depol_supp_ins_x", 57.5)))
    make_case("t31_mu_3d_nonzero_contrast", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("mu_3D_max_abs_diff", 1.0e-3)))
    make_case("t32_to_p2_residual_nonzero", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_interior_and_eq5"].__setitem__("to_trace_P2_sympy_residual", "1")))
    make_case("t33_split_mu_key_reintroduced", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("mu_star_perp_dTc_rel_n1e20", -0.38)))

    def tamper_manifest(repo_tmp):
        p = repo_tmp / "README.md"
        if p.exists():
            p.write_text(p.read_text(encoding="utf-8") + "\nTAMPER\n", encoding="utf-8")
        else:
            (repo_tmp / "data" / "sim_summary.json").write_text("{}", encoding="utf-8")
    make_case("t34_manifest_sha256_tamper", tamper_manifest, mode="manifest")

    rejected = 0
    for name, fn, mode in cases:
        with tempfile.TemporaryDirectory() as td:
            tp = pathlib.Path(td)
            if mode == "sci":
                dst = tp / "data"
                shutil.copytree(DATA, dst)
                fn(dst)
                try:
                    verify_scientific_invariants(dst)
                    print(f"TAMPER_FAIL {name}: unexpectedly accepted", file=sys.stderr)
                    return rejected, len(cases)
                except Exception:
                    rejected += 1
            else:
                dst = tp / "repo"
                shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git"))
                fn(dst)
                try:
                    check_manifest(dst)
                    print(f"TAMPER_FAIL {name}: manifest unexpectedly accepted", file=sys.stderr)
                    return rejected, len(cases)
                except Exception:
                    rejected += 1
    return rejected, len(cases)


def main():
    run_tamper = "--run-tamper" in sys.argv[1:]
    if (ROOT / "manifest.json").exists():
        n_ok = check_manifest(ROOT)
        print(f"MANIFEST_SHA256_OK={n_ok}/{n_ok}")
    else:
        print("MANIFEST_SHA256_OK=SKIPPED_NO_MANIFEST")

    with tempfile.TemporaryDirectory() as td:
        r1 = pathlib.Path(td) / "r1"
        r2 = pathlib.Path(td) / "r2"
        subprocess.run([sys.executable, "-B", str(ROOT / "src" / "analytic_audit.py"), str(r1)], check=True, stdout=subprocess.DEVNULL)
        subprocess.run([sys.executable, "-B", str(ROOT / "src" / "analytic_audit.py"), str(r2)], check=True, stdout=subprocess.DEVNULL)
        b1 = (r1 / "analytic_certs.json").read_bytes()
        b2 = (r2 / "analytic_certs.json").read_bytes()
        p1 = (r1 / "primary_sources_audit.json").read_bytes()
        p2 = (r2 / "primary_sources_audit.json").read_bytes()
        if b1 != b2 or p1 != p2:
            raise RuntimeError("analytic_audit.py double-run not byte-identical")
        d_live = json.loads(b1.decode("utf-8"))
        d_disk = json.loads((DATA / "analytic_certs.json").read_text(encoding="utf-8"))
        if d_live["arb_backend"] == d_disk["arb_backend"]:
            if b1 != (DATA / "analytic_certs.json").read_bytes():
                raise RuntimeError("analytic_certs.json differs from regenerated output")
        else:
            for th in ("background_sapriel_and_noad_fig9", "theorem1_lgd_audit_and_pt", "theorem2_scgl_dilution", "theorem3_interior_and_eq5"):
                for k, v_live in d_live[th].items():
                    v_disk = d_disk[th][k]
                    if isinstance(v_live, dict) and "lo_float" in v_live:
                        if abs(v_live["lo_float"] - v_disk["lo_float"]) > 1e-12 * max(1.0, abs(v_disk["lo_float"])):
                            raise RuntimeError(f"Backend parity mismatch {th}.{k}")
                    elif v_live != v_disk:
                        raise RuntimeError(f"Backend parity mismatch {th}.{k}")
        if p1 != (DATA / "primary_sources_audit.json").read_bytes():
            raise RuntimeError("primary_sources_audit.json differs from regenerated output")
    print("CERTS_AND_AUDIT_DOUBLE_RUN=2/2_BYTE_IDENTICAL")

    verify_scientific_invariants(DATA)
    print("SCIENTIFIC_INVARIANTS=PASS")

    pyc_count, leak_hits = scan_pyc_and_leaks(ROOT)
    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    if pyc_count != 0 or leak_hits != 0:
        sys.exit(1)

    if run_tamper:
        rej, tot = run_tamper_suite()
        print(f"TAMPER_SUITE={rej}/{tot}_REJECTED")
        if rej != tot:
            sys.exit(1)

    print("VERIFY_PY_STATUS=ALL_PASS")


if __name__ == "__main__":
    main()
