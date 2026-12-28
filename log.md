# Work Log — PC-2234

Chronological record of research, primary-source verification, catches, fixes, and validation for PC-2234 (*Role of antiferrodistortive tetragonal domains and domain walls in enhancing superconductivity in SrTiO3*).

## 1. Initialization & Collision Check
- Loaded PC-2234 (`PC-002234`) metadata from `queue_200.json`; card lists `arXiv:1912.01509` and `arXiv:2601.13654`, `has_checker: false`, `V6`.
- Live GitHub issue search on `OpenRSI-Foundation/physics-commons` (first hit a transient 30/min search API rate limit, retried after reset window) returned `acc=0, active=0` exact collisions for `PC-2234`, `PC-002234`, `1912.01509`, and `2601.13654` (issue `#2234` is an unrelated challenge on `PC-1744`; `#11694` and `#4346` cite `1912.01509` for `PC-2232` and `PC-2238`).

## 2. Primary-Source Retrieval & Reading
- Downloaded and extracted text (stored strictly privately, never redistributed) from 14 arXiv PDFs: `1912.01509v2`, `2601.13654v1`, `1605.08418v2`, `1805.08549v1`, `1707.01468`, `1704.07585`, `1409.2423`, `1108.0019`, `1803.11082`, `2005.00514`, `1808.03739`, `1909.04782`, `1703.01495`, and `2109.13207`.
- **Caught & removed wrong download:** `arXiv:1507.02267` turned out to be an unrelated qubit-bath paper rather than Edge-Kedem-Balatsky (2015); deleted immediately before extraction.
- **Verified `[145]` citation in `1912.01509v2` p. 19:** Opened `1409.2423` (Lin et al., PRB 90, 140508(R), 2014) pp. 4-5 directly and confirmed it genuinely proposes twin-boundary filamentary SC for zero resistivity above bulk $T_c$.
- **Caught journal citation typos before writing `analytic_audit.py`:** Corrected Herrera et al. (`1808.03739`) to `Phys. Rev. Materials 3, 124801 (2019)` and Russell et al. (`1909.04782`) to `Phys. Rev. Materials 3, 091401(R) (2019)`.

## 3. Primary-Source Algebraic & Unit Audits
- **Morozovska et al. (2012, `1108.0019`) Table 1 & Eq. (A.5):** Confirmed $s_{ij}$, $R_{ij}$, $\eta_{ij}^\sigma$, $a_{11}^\sigma$, $b_{11}^\sigma$; caught (1) $Q_{ij}$ vs. $s\,q_{ij}$ mismatch (`-10.1%`, `-15.6%`, `-4.3%`), (2) $a_{12}^\sigma, b_{12}^\sigma$ asymmetric `1*da12` quartic convention, and (3) $\beta_T/b_{11}^\sigma$ factor-of-10 mismatch giving $c/a-1 = 5.28\times 10^{-3}$ raw vs. $5.28\times 10^{-4}$ calibrated.
- **Gastiasoro et al. (2020, `1912.01509v2`) Eqs. (5)-(6):** Caught mixed-unit `gamma_n = 1.16e-17 cm` in Eq. (5) (`34.07 meV > LO1` naive vs. `4.34 meV` spectroscopic at $n=10^{20}\text{ cm}^{-3}$), and verified Eq. (6) $\mathbf{k}=0$ $t_{2g}$ splittings (`4.0429` and `31.5071 meV`, `4.51 meV` above quoted `27 meV` DFT upper splitting).
- **Ojha et al. (2026, `2601.13654v1`) Fig. 3a:** Verified exact $(110)$ cross-section trace angles `54.7356 deg` / `35.2644 deg` (rounded `55/125` and `35/145 deg`).

## 4. Caught & Fixed Code, API, and Numerical Bugs
- **C++17 compile checks (`-O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror`):** Fixed `-Werror=comment` multi-line slash on line 5, `M_E` macro collision with `<cmath>` (renamed `M_ELECTRON`), and `-Werror=unused-function` on `tridiag_eigenvector` (wired into eigenpair residual verification).
- **Python `analytic_audit.py` API & exponent checks:** Caught (1) `mp.iv` lacks `atan`/`erf`, (2) `mp.iv.pi` is not callable, (3) `mp.iv` endpoint strings require `_mpi_` extraction, (4) `mp.mp.dps = 80` (not `mp.dps = 80`), (5) `python-flint` `str(digits, radius=False)` formatting, and (6) `10**25` vs `10**26` exponent off-by-10 in `beta_raw`/`beta_cal` (caught immediately after inspecting `analytic_certs.json`!). Verified digit-for-digit 20-sig-fig parity between `python-flint 0.9.0` and `mpmath.iv 1.4.1`.
- **Physics & numerical fixes across Slurm compute iterations:**
  1. Initial compute run caught Dirichlet finite-box zero-point shift $+(\pi/16)^2 = +0.03855$ pushing weak SC-GL bound states negative, `y=0` exact dipole cancellation in the dislocation wall, Thomas-Fermi central-difference overshoot (`max_wall_residual = 2.66e11`), and `rp_coeff` 100x too large (`13.1` vs `0.89 uC/cm^2`).
  2. Replaced fixed-point `kappa` tail iteration (which oscillated by `+/-1.9e-4` on weak bound states) with monotonic bisection on `lambda_0(kappa) + xi_GL^2 kappa^2 = 0`, driving `max_pt_scgl_rel_err` from `227.6` -> `4.92` -> **`5.41e-6`**.
  3. Fixed `proof.md` mental `Ld_95` estimate (`11.98` -> exact Arb `38.0503`, grid bracketed `[30, 40]`), and tightened `verify.py` Eq. (6) upper splitting check (`25..31` -> `31.4..31.6`).

## 5. Verification & Hygiene
- Compute double-run (`8/8` C++17 + `2/2` analytic byte-identical) completed cleanly on CPU compute nodes.
- Final gate (`python3 -O`/`PYTHONOPTIMIZE=1` exit `2`, `verify.sh --run-tamper`, `26/26` tamper tests rejected, `mpmath.iv` fallback parity, `PYC_COUNT=0`, `LEAK_HITS=0`) and remote clean-clone byte-identical verification recorded in `check_output.txt`.
