#!/usr/bin/env python3
"""Strict reproducible verifier + 26-case tamper suite for PC-2234.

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
    re.compile(r"\b640\d{5}\b"),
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

    # Theorem 1: Sapriel compatibility exact residuals & angles
    t1 = certs["theorem1_sapriel"]
    for key in ("sapriel_ZX_residual", "sapriel_ZY_residual", "sapriel_XY_residual"):
        if t1[key] != "0":
            raise ValueError(f"Nonzero Sapriel residual {key}={t1[key]}")
    if not t1["matches_2601_13654_fig3a_rounded_55_35"]:
        raise ValueError("Sapriel (110) angle bound check failed")
    ang = t1["angle_110_arctan_sqrt2_deg"]
    if not (54.735 < ang["lo_float"] <= ang["hi_float"] < 54.736):
        raise ValueError("Invalid arctan(sqrt(2)) enclosure")

    # Theorem 2: Morozovska Table 1 audit & exact Poschl-Teller / TF identities
    t2 = certs["theorem2_morozovska_and_pt"]
    if t2["poschl_teller_ode_residual"] != "0":
        raise ValueError("Nonzero Poschl-Teller ODE residual")
    if t2["thomas_fermi_fourier_residual"] != "0":
        raise ValueError("Nonzero Thomas-Fermi Fourier residual")
    if not (3.51 < t2["s11_calc_1e12"]["lo_float"] < 3.53):
        raise ValueError("s11 mismatch")
    if not (0.881 < t2["R11_calc_1e19"]["lo_float"] < 0.883):
        raise ValueError("R11 mismatch")
    if not (-0.11 < t2["Q11_sq_vs_table"]["rel_diff"]["lo_float"] < -0.09):
        raise ValueError("Q11 discrepancy bound broken")
    if not (-0.17 < t2["Q12_sq_vs_table"]["rel_diff"]["lo_float"] < -0.14):
        raise ValueError("Q12 discrepancy bound broken")
    if not (5.63 < t2["phi0_cal_pm"]["lo_float"] < 5.65):
        raise ValueError("Calibrated Phi0 out of range")
    if not (17.8 < t2["phi0_raw_pm"]["lo_float"] < 17.9):
        raise ValueError("Raw Table 1 Phi0 out of range")
    if not (5.2e-4 < t2["ca_minus_1_cal"]["lo_float"] < 5.4e-4):
        raise ValueError("Calibrated c/a-1 out of range")
    if not (0.819 < t2["a11_sig_1e9"] < 0.821 and 1.395 < t2["a12_sig_conv1_1e9"] < 1.397):
        raise ValueError("Morozovska a11/a12^sig check failed")
    if not (0.932 < t2["b11_sig_1e50"] < 0.935 and 3.878 < t2["b12_sig_conv1_1e50"] < 3.880):
        raise ValueError("Morozovska b11/b12^sig check failed")

    # Theorem 3: SC-GL dilution bounds & exact inversion
    t3 = certs["theorem3_scgl_dilution"]
    if t3["sympy_inversion_residual"] != "0":
        raise ValueError("Nonzero SC-GL inversion residual")
    if not (t3["strictly_below_1pct_2nm"] and t3["strictly_below_1pct_8nm"]):
        raise ValueError("Bare twin-wall bound failed")
    if not (63.2 < t3["gamma_buzdin_10pct_nm"]["lo_float"] < 63.3):
        raise ValueError("Buzdin 10% Gamma bound mismatch")
    if not (69.0 < t3["gamma_exact_da1_10pct_nm"]["lo_float"] < 72.0):
        raise ValueError("Exact PT 10% Gamma bound mismatch")
    if not (0.099999 < t3["check_exact_inversion_dTc"]["lo_float"] <= t3["check_exact_inversion_dTc"]["hi_float"] < 0.100001):
        raise ValueError("Exact inversion round-trip check failed")

    # Theorem 4: Interior anisotropy, Eq. (5) unit audit, SQUID contrast
    t4 = certs["theorem4_interior_and_eq5"]
    if t4["fang_howard_z0_exponent_sympy"] != "1/3":
        raise ValueError("Fang-Howard exponent != 1/3")
    if not (0.663 < t4["lst_omega_Eu_over_A2u"]["lo_float"] < 0.664):
        raise ValueError("LST omega ratio mismatch")
    if not (t4["eq5_naive_exceeds_LO1_21p3meV"] and t4["eq5_spectro_below_LO1_21p3meV"]):
        raise ValueError("Eq. (5) unit audit failed")
    if not t4["squid_contrast_below_0p003"]:
        raise ValueError("SQUID PSF contrast bound failed")
    sp0, sp1 = t4["eq6_t2g_k0_splittings_meV"]
    if not (4.0 < sp0 < 4.1 and 31.4 < sp1 < 31.6):
        raise ValueError(f"Eq. (6) t2g splittings unexpected: {sp0}, {sp1}")

    # C++17 numerical invariants & cross-checks against exact closed-form theorems
    if summary.get("standard") != "ISO C++17":
        raise ValueError("Bad C++ standard metadata")
    if summary["max_pt_polar_rel_err"] >= 1.0e-3:
        raise ValueError(f"Polar PT error too large: {summary['max_pt_polar_rel_err']}")
    if summary["max_pt_scgl_rel_err"] >= 1.0e-2:
        raise ValueError(f"SC-GL PT error too large: {summary['max_pt_scgl_rel_err']}")
    if summary["max_wall_residual"] >= 1.0e-2:
        raise ValueError(f"Polar wall PDE residual too large: {summary['max_wall_residual']}")
    if summary["hh_softening_frac_thick_4K"] <= summary["hh_softening_frac_narrow_4K"]:
        raise ValueError("Thick Schiaffino-Stengel wall must soften polar mode more strongly than narrow wall")
    if abs(summary["bare_wall_8nm_100pct_dTc"] - t3["dTc_8nm_da1_xiGL100"]["lo_float"]) > 1.0e-4:
        raise ValueError("C++17 vs Arb 8 nm bare-wall dTc mismatch")
    if abs(summary["bare_wall_2nm_100pct_dTc"] - t3["dTc_2nm_da1_xiGL100"]["lo_float"]) > 1.0e-4:
        raise ValueError("C++17 vs Arb 2 nm bare-wall dTc mismatch")
    if abs(summary["lst_omega_Eu_over_A2u"] - t4["lst_omega_Eu_over_A2u"]["lo_float"]) > 1.0e-6:
        raise ValueError("C++17 vs Arb LST ratio mismatch")
    if abs(summary["fh_z0_Z_over_XY"] - t4["fh_z0_Z_over_XY_geom"]["lo_float"]) > 1.0e-6:
        raise ValueError("C++17 vs Arb Fang-Howard z0 ratio mismatch")
    if abs(summary["squid_peak_ratio_wall_to_dom"] - t4["squid_8nm_to_20um_peak_ratio"]["lo_float"]) > 1.0e-6:
        raise ValueError("C++17 vs Arb SQUID contrast ratio mismatch")
    if summary["hh_Pperp_met_4K_uC_cm2"] <= summary["hh_Pperp_ins_4K_uC_cm2"]:
        raise ValueError("Metallic screening must allow larger P_perp than insulating depolarization limit")
    if summary["disloc_wall_dTc_SCGL"] <= summary["bare_wall_8nm_100pct_dTc"]:
        raise ValueError("Long-range dislocation wall should exceed bare 8 nm twin wall dTc")
    if summary["volcano_critical_dFE"] <= 0.0:
        raise ValueError("Missing positive volcano critical dFE crossover")

    # CSV row-count and finiteness checks
    expected_rows = {
        "twin_wall_profiles.csv": 500,
        "polar_screening_scan.csv": 72,
        "polar_softmode_spectrum.csv": 108,
        "sc_gl_phase_diagram.csv": 180,
        "dislocation_vs_twin_wall.csv": 4,
        "interior_mechanisms.csv": 9,
        "squid_psf_comparison.csv": 6,
    }
    for fname, min_rows in expected_rows.items():
        rows = load_csv(data_dir / fname)
        if len(rows) < min_rows:
            raise ValueError(f"Too few rows in {fname}: {len(rows)} < {min_rows}")
        for r in rows:
            for k, v in r.items():
                if k in ("wall_type", "regime", "mode", "defect_type", "geometry"):
                    continue
                val = float(v)
                if not math.isfinite(val):
                    raise ValueError(f"Non-finite value in {fname} col {k}: {v}")

    # Physical monotonicity in polar_screening_scan.csv (hard_HH, T=4.0): kappa_TF strictly increases with n
    scr = [r for r in load_csv(data_dir / "polar_screening_scan.csv") if r["wall_type"] == "hard_HH" and float(r["T_K"]) == 4.0]
    scr.sort(key=lambda r: float(r["n_cm3"]))
    kappas = [float(r["kappa_TF_nm_inv"]) for r in scr]
    if not all(kappas[i] < kappas[i + 1] for i in range(len(kappas) - 1)):
        raise ValueError("kappa_TF not strictly increasing with n")
    # Fourier TF factor strictly decreases with n
    ffs = [float(r["fourier_TF_factor"]) for r in scr]
    if not all(ffs[i] > ffs[i + 1] for i in range(len(ffs) - 1)):
        raise ValueError("fourier_TF_factor not strictly decreasing with n")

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
    """Run 26 genuine mathematical, physical, code, schema, and manifest tamper tests."""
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

    # 1-4: Theorem 1 Sapriel & angles
    make_case("t01_sapriel_ZX_nonzero", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_sapriel"].__setitem__("sapriel_ZX_residual", "e")))
    make_case("t02_sapriel_XY_nonzero", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_sapriel"].__setitem__("sapriel_XY_residual", "1")))
    make_case("t03_sapriel_angle_shift", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_sapriel"]["angle_110_arctan_sqrt2_deg"].__setitem__("lo_float", 55.0)))
    make_case("t04_sapriel_fig3a_flag", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem1_sapriel"].__setitem__("matches_2601_13654_fig3a_rounded_55_35", False)))

    # 5-10: Theorem 2 Morozovska Table 1 & PT/TF residuals
    make_case("t05_pt_ode_residual", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_morozovska_and_pt"].__setitem__("poschl_teller_ode_residual", "1")))
    make_case("t06_tf_fourier_residual", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_morozovska_and_pt"].__setitem__("thomas_fermi_fourier_residual", "k")))
    make_case("t07_Q11_mismatch_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_morozovska_and_pt"]["Q11_sq_vs_table"]["rel_diff"].__setitem__("lo_float", 0.0)))
    make_case("t08_phi0_cal_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_morozovska_and_pt"]["phi0_cal_pm"].__setitem__("lo_float", 17.8)))
    make_case("t09_a12_sig_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_morozovska_and_pt"].__setitem__("a12_sig_conv1_1e9", 1.576)))
    make_case("t10_ca_cal_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem2_morozovska_and_pt"]["ca_minus_1_cal"].__setitem__("lo_float", 5.3e-3)))

    # 11-14: Theorem 3 SC-GL dilution & exact inversion
    make_case("t11_scgl_inv_residual", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_scgl_dilution"].__setitem__("sympy_inversion_residual", "t")))
    make_case("t12_bare_wall_flag", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_scgl_dilution"].__setitem__("strictly_below_1pct_8nm", False)))
    make_case("t13_buzdin_gamma_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_scgl_dilution"]["gamma_buzdin_10pct_nm"].__setitem__("lo_float", 31.6)))
    make_case("t14_exact_inv_roundtrip", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem3_scgl_dilution"]["check_exact_inversion_dTc"].__setitem__("hi_float", 0.12)))

    # 15-18: Theorem 4 interior anisotropy, Eq. (5) unit audit, SQUID contrast
    make_case("t15_fh_exponent_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem4_interior_and_eq5"].__setitem__("fang_howard_z0_exponent_sympy", "1/2")))
    make_case("t16_eq5_unit_audit_flag", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem4_interior_and_eq5"].__setitem__("eq5_spectro_below_LO1_21p3meV", False)))
    make_case("t17_squid_contrast_flag", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem4_interior_and_eq5"].__setitem__("squid_contrast_below_0p003", False)))
    make_case("t18_eq6_split_corrupt", lambda t: edit_json(t, "analytic_certs.json", lambda d: d["theorem4_interior_and_eq5"].__setitem__("eq6_t2g_k0_splittings_meV", [1.0, 50.0])))

    # 19-20: Primary sources audit schema & forbidden boolean
    make_case("t19_audit_hardcoded_verified", lambda t: edit_json(t, "primary_sources_audit.json", lambda d: d["manual_reading_only"][0].__setitem__("verified", True)))
    make_case("t20_audit_bad_schema", lambda t: edit_json(t, "primary_sources_audit.json", lambda d: d.__setitem__("schema", "bad/0")))

    # 21-24: C++17 summary & CSV physics tampering
    make_case("t21_cpp_pt_err_spike", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("max_pt_polar_rel_err", 0.5)))
    make_case("t22_cpp_arb_dTc_mismatch", lambda t: edit_json(t, "sim_summary.json", lambda d: d.__setitem__("bare_wall_8nm_100pct_dTc", 0.15)))
    make_case("t23_csv_nan_injection", lambda t: edit_csv(t, "interior_mechanisms.csv", lambda rows: rows[0].__setitem__("EF_meV", "nan")))
    make_case("t24_csv_kappa_nonmono", lambda t: edit_csv(t, "polar_screening_scan.csv", lambda rows: [r for r in rows if r["wall_type"] == "hard_HH" and float(r["T_K"]) == 4.0][1].__setitem__("kappa_TF_nm_inv", "99.0")))

    # 25: Domain-width plateau break
    make_case("t25_domain_plateau_corrupt", lambda t: edit_csv(t, "sc_gl_phase_diagram.csv", lambda rows: [r for r in rows if r["mode"] == "domain_width"][-1].__setitem__("dTc_over_Tc_num", "0.02")))

    # 26: Manifest SHA-256 tamper detection (full repo clone in temp dir)
    def tamper_manifest(repo_tmp):
        p = repo_tmp / "README.md"
        if p.exists():
            p.write_text(p.read_text(encoding="utf-8") + "\nTAMPER\n", encoding="utf-8")
        else:
            (repo_tmp / "data" / "sim_summary.json").write_text("{}", encoding="utf-8")
    make_case("t26_manifest_sha256_tamper", tamper_manifest, mode="manifest")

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
    # 1. Verify manifest if present
    if (ROOT / "manifest.json").exists():
        n_ok = check_manifest(ROOT)
        print(f"MANIFEST_SHA256_OK={n_ok}/{n_ok}")
    else:
        print("MANIFEST_SHA256_OK=SKIPPED_NO_MANIFEST")

    # 2. Verify analytic_audit.py double-run determinism (uses installed backend)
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
        # Also verify committed data matches (ignoring arb_backend label difference when flint absent)
        d_live = json.loads(b1.decode("utf-8"))
        d_disk = json.loads((DATA / "analytic_certs.json").read_text(encoding="utf-8"))
        if d_live["arb_backend"] == d_disk["arb_backend"]:
            if b1 != (DATA / "analytic_certs.json").read_bytes():
                raise RuntimeError("analytic_certs.json differs from regenerated output")
        else:
            # Verify numerical/symbolic equivalence across python-flint and mpmath.iv backends
            for th in ("theorem1_sapriel", "theorem2_morozovska_and_pt", "theorem3_scgl_dilution", "theorem4_interior_and_eq5"):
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

    # 3. Verify all scientific invariants
    verify_scientific_invariants(DATA)
    print("SCIENTIFIC_INVARIANTS=PASS")

    # 4. Hygiene checks
    pyc_count, leak_hits = scan_pyc_and_leaks(ROOT)
    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    if pyc_count != 0 or leak_hits != 0:
        sys.exit(1)

    # 5. Tamper suite
    if run_tamper:
        rej, tot = run_tamper_suite()
        print(f"TAMPER_SUITE={rej}/{tot}_REJECTED")
        if rej != tot:
            sys.exit(1)

    print("VERIFY_PY_STATUS=ALL_PASS")


if __name__ == "__main__":
    main()
