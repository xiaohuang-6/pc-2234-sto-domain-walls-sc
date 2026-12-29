# PC-2234: Coupled AFD-Strain-Polar-Carrier-SC Theory of Tetragonal Domains and Twin Walls in SrTiO3

Independent **partial result** (Revision 2) toward [Physics Commons PC-2234](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2234) (*Role of antiferrodistortive tetragonal domains and domain walls in enhancing superconductivity in SrTiO3*).

## Revision History (Corrections & Withdrawals)

- **Revision 2:**
  1. **Theorem 1 apples-to-apples depolarization & Eq. (5) hardening:** Fixed the `57.5x` ratio (which previously divided $P_\perp$ by differently driven $P_\parallel$). Switching off **only** $E_{\rm dep}$ gives $P_\perp^{\rm unscr} = 4.4389\,\mu\text{C/cm}^2$ (`285.64×` suppression at $n=0$, `0.01554`; metallic $n=10^{20}\text{ cm}^{-3}$ at `0.45106` is `29.03×` above insulating **yet still `9.84×` below unscreened**). Added explicit `eq5_hardening` toggle (`0` vs `1`) wiring Eq. (5) doping hardening into the positive bulk stiffnesses $\alpha_{\rm bulk}(T, n)$, revealing a non-monotonic $P_\perp(n)$ dome peaking near $n = 10^{19}\text{ cm}^{-3}$ (`0.20244 uC/cm^2`, dropping to `0.14980` at $10^{20}$ and `0.03134` at $10^{21}$).
  2. **Theorem 3 unified 3D & finite-layer slab calculations:** Replaced split opposite-sign "out-of-plane" vs. "in-plane" static $\mu^*$ and LST domain tests with single unified calculations per domain where all tensor components act together. Full 3D spherical averaging gives exact zero contrast (`|mu_3D_Z - mu_3D_X| = 1.711e-19`; SymPy $P_2$ average `0`). In an embedded finite-layer $(001)$ slab of thickness $d$, Coulomb crosses over from favoring $X/Y$ (`+0.04733` at $0.05\text{ nm}$) to favoring $Z$ (`-0.00310` at $5.5\text{ nm}$) at `k_F2D * d = 2.0190`, while the transverse soft-TO trace $T_\chi = \mathrm{Tr}(\boldsymbol{\varepsilon}) - \langle\hat{\mathbf{q}}^\top\boldsymbol{\varepsilon}\hat{\mathbf{q}}\rangle_{\rm slab}$ crosses over oppositely at `k_F2D * d = 3.0659` (single-$q_\parallel$ exact Arb root `2.821439`).
- **Revision 1:** Corrected Fang–Howard `z0_Z/z0_XY = (11/25)^(1/3) = 0.7606` (replacing `1.147`/`1.116`); withdrew the `+24.31%` dislocation-wall claim and removed `disloc_wall_dTc_SCGL` (fixing copy-pasted area bug and documenting 17-dipole truncation vs. converged 401-dipole exponential screening + `c_map` sensitivity); credited the `[100]/[010]` vs. `±45°` orientation argument to Noad et al. (2016, Sec. III p. 5 & Fig. 9 p. 12) as background.

## Summary of New Findings Bearing on PC-2234

- **Theorem 1 — LGD polar soft-mode softening, Thomas–Fermi screening & Eq. (5) hardening:** Thick Schiaffino–Stengel $90^\circ$ HH walls ($2\xi_W=7.5\text{ nm}$) soften the localized polar eigenvalue by **67.7%** vs. **28.6%** narrow ($\xi_W=0.973\text{ nm}$; $T_C^{\rm wall}=0$). Insulating depolarization suppresses $P_\perp$ by `285.64×` (`4.4389 -> 0.01554 uC/cm^2`); bare TF restores it `29.03×` to `0.45106` (`9.84×` below unscreened); adding Eq. (5) hardening produces a non-monotonic dome peaking at `0.20244` ($n=10^{19}\text{ cm}^{-3}$).
- **Theorem 2 — SC-GL coherence-length dilution bounds & exact thresholds:** Bare twin walls ($2\xi_W=2\text{--}8\text{ nm}$, $\xi_{\rm GL}=100\text{ nm}$, $\delta\alpha_0=1$) give **0.010%--0.159%** $\Delta T_c/T_c$ (certified $<1\%$; C++17 matches Arb to `1.2e-6`, `5.41e-6` max across 144 pts); $10\%$ single-wall shift needs $\Gamma_{\rm eff}\ge 63.246\text{ nm}$ (Buzdin) / $70.273\text{ nm}$ (exact PT); domain interiors hit $95\%$ plateau at $L_d/\xi_{\rm GL}=38.0503$; volcano crossover at $\delta\alpha_{\rm FE}^{\rm crit}=2.4068$.
- **Theorem 3 — Unified anisotropic 3D & finite-layer domain calculations:** Zero 3D contrast (`1.711e-19`), slab Coulomb crossover `k_F2D * d = 2.0190`, slab transverse TO $P_2$ crossover `k_F2D * d = 3.0659` (`q*d = 2.821439` Arb), and Fang–Howard $z_0^Z/z_0^{XY}=0.7606$ ($n_{\rm 3D}^{\rm eff}$ ratio `1.3148`).
- **Theorem 4 — Scanning-SQUID Pearl-limit PSF contrast bound:** $8\text{ nm}$ twin wall broadens to `3.52 um` FWHM with peak contrast `2.1277e-3` ($<0.003$) vs. a $20\,\mu\text{m}$ domain interior.

## Repository Layout

- `proof.md` — Complete derivations separating background from Theorems 1–4 and Revision 1–2 corrections
- `src/pc2234_solver.cpp` — Zero-dependency ISO C++17 numerical PDE/spectral/quadrature engine
- `src/analytic_audit.py` — SymPy 1.14.0 + `python-flint` Arb 80-dps (automatic `mpmath.iv` 80-dps fallback)
- `data/` — Deterministic CSV/JSON datasets, `analytic_certs.json`, `primary_sources_audit.json`, `sim_summary.json`
- `verify.sh`, `verify.py` — Strict deterministic rebuild, cross-check, hygiene, and 34-case tamper suite (refuses `python3 -O` / `PYTHONOPTIMIZE=1`)
- `manifest.json` — SHA-256 hashes of every public file (excluding `manifest.json`)
- `trace/events.jsonl` — Redacted `pc-trace/1` research tool trajectory
- `check_output.txt` — Verbatim verification log
- `log.md` — Chronological research, bug-catch, Revision 1–2, and verification log

## Reproduction

```bash
bash verify.sh --run-tamper
```
