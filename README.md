# PC-2234: Coupled AFD-Strain-Polar-Carrier-SC Theory of Tetragonal Domains and Twin Walls in SrTiO3

Independent **partial result** (Revision 1) toward [Physics Commons PC-2234](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2234) (*Role of antiferrodistortive tetragonal domains and domain walls in enhancing superconductivity in SrTiO3*).

## Revision 1 Corrections & Withdrawals

1. **Corrected permittivity assignment:** For a $(001)$ layer, a $Z$ domain ($c\perp(001)$) has out-of-plane permittivity $\varepsilon_\perp^Z = \varepsilon_c \approx 11{,}000$ and in-plane $\varepsilon_\parallel^Z = \varepsilon_a \approx 25{,}000$, whereas an $X/Y$ domain ($c\parallel(001)$) has $\varepsilon_\perp^{XY} = \varepsilon_a \approx 25{,}000$ and in-plane $\varepsilon_\parallel^{XY} = \sqrt{\varepsilon_a\varepsilon_c}$ or $(\varepsilon_a+\varepsilon_c)/2$. Fang–Howard scaling now gives exact **`z0_Z/z0_XY = (11/25)^(1/3) = 0.7606`** (`n3D_eff` ratio `1.3148`), replacing the erroneous `1.147`/`1.116`. Static Morel–Anderson $\mu^*$ and LST soft-TO comparisons now separate out-of-plane (negative shift, favoring $X/Y$) from in-plane (positive shift, favoring $Z$).
2. **Withdrawn dislocation-wall enhancement claim:** The earlier `+24.31%` claim (and `disloc_wall_dTc_SCGL` summary key) is withdrawn. Recomputation fixes the copy-pasted area bug (`1.144e3 a_0^2` per period for the converged 401-dipole wall and `1.301e4 a_0^2` for the truncated 17-dipole patch vs. `2.102e6 a_0^2` for a single edge dislocation), confirms exponential screening of the converged wall (`r_min(200 nm) = 0.9894` vs. `0.5356` finite-patch artifact), and documents severe map-coefficient sensitivity (`c_map = 0.50 -> 0.25` shifts the 17-dipole patch from `+24.31%` to `+9.80%` and the single dislocation from `+24.41%` to `+7.31%`, while the converged wall flips negative: `-0.41%` / `-0.80%`).
3. **Credited Noad et al. (2016) Fig. 9 as background:** The `[100]/[010]` vs. `±45°` orientation argument (and its conclusion that the enhancement lies within domains) is explicitly credited to Noad et al. (2016, `arXiv:1605.08418v2`, Sec. III p. 5 & Fig. 9 p. 12) and presented as background verification rather than a new theorem.

## Summary of New Findings Bearing on PC-2234

- **Theorem 1 — LGD polar soft-mode softening & Thomas–Fermi screening:** Thick Schiaffino–Stengel $90^\circ$ HH walls ($2\xi_W=7.5\text{ nm}$) soften the localized polar eigenvalue by **67.7%** at $4\text{ K}$ vs. **28.6%** for narrow walls ($\xi_W=0.973\text{ nm}$), a $2.37\times$ boost, though proper biquadratic $P^2$ terms alone give $T_C^{\rm wall}=0$. Thomas–Fermi screening suppresses insulating $P_\perp$ by $57.5\times$ below unscreened $P_\parallel=0.893\,\mu\text{C/cm}^2$, restored $29.0\times$ to $0.451\,\mu\text{C/cm}^2$ at $n=10^{20}\text{ cm}^{-3}$.
- **Theorem 2 — SC-GL coherence-length dilution bounds & exact thresholds:** Exact Pöschl–Teller and Buzdin–Khlyustikov bounds prove bare twin walls ($2\xi_W=2\text{--}8\text{ nm}$, $\xi_{\rm GL}=100\text{ nm}$, $\delta\alpha_0=1$) give only **0.010%--0.159%** $\Delta T_c/T_c$ (certified $<1\%$; C++17 matches Arb to `1.2e-6` rel. err, `5.41e-6` max across 144 grid points). Reaching $\Delta T_c/T_c = 10\%$ requires $\Gamma_{\rm eff}\ge 63.246\text{ nm}$ (Buzdin) or $70.273\text{ nm}$ (exact PT at $\delta\alpha_0=1$). Flat domain interiors reach $95\%$ of their plateau at $L_d/\xi_{\rm GL} = 38.0503$ ($3.81\,\mu\text{m}$), and static FE core order triggers a volcano crossover at $\delta\alpha_{\rm FE}^{\rm crit}=2.4068$.
- **Theorem 3 — Opposite-sign domain-interior anisotropy predictions:** Exact Fang–Howard $z_0^Z/z_0^{XY} = 0.7606$ ($n_{\rm 3D}^{\rm eff}$ ratio `1.3148`), out-of-plane $\mu^*(\varepsilon_\perp)$ `-13.7%` to `-38.4%` (favors $X/Y$) vs. in-plane $\mu^*(\varepsilon_\parallel)$ `+4.8%` to `+21.7%` (favors $Z$) for $n=10^{17}\text{--}10^{20}\text{ cm}^{-3}$, and out-of-plane vs. in-plane LST soft-TO ratios (`-33.7%` / `+25.4%` linear; `-99.4%` / `+885%` undamped $\omega_{\rm TO}^{-2}$).
- **Theorem 4 — Scanning-SQUID Pearl-limit PSF contrast bound:** An $8\text{ nm}$ twin wall broadens to `3.52 um` FWHM with peak contrast `2.1277e-3` ($<0.003$) relative to a $20\,\mu\text{m}$ domain interior.
- **Supporting background audits:** Sapriel algebraic check (credited to Noad et al. 2016 Fig. 9 & `2601.13654v1` Fig. 3a), Morozovska et al. (2012) Table 1 / Eq. (A.5) discrepancies, Gastiasoro et al. (2020) Eqs. (5)–(6) unit/splitting audit, and Hameed et al. (2022) Methods Eqs. (2)–(3) dimensionless $r_{\min}$ field.

## Repository Layout

- `proof.md` — Complete derivations separating background from Theorems 1–4 and Revision 1 withdrawal notes
- `src/pc2234_solver.cpp` — Zero-dependency ISO C++17 numerical PDE/spectral engine
- `src/analytic_audit.py` — SymPy 1.14.0 + `python-flint` Arb 80-dps (automatic `mpmath.iv` 80-dps fallback)
- `data/` — Deterministic CSV/JSON datasets, `analytic_certs.json`, `primary_sources_audit.json`, `sim_summary.json`
- `verify.sh`, `verify.py` — Strict deterministic rebuild, cross-check, hygiene, and 30-case tamper suite (refuses `python3 -O` / `PYTHONOPTIMIZE=1`)
- `manifest.json` — SHA-256 hashes of every public file (excluding `manifest.json`)
- `trace/events.jsonl` — Redacted `pc-trace/1` research tool trajectory
- `check_output.txt` — Verbatim verification log
- `log.md` — Chronological research, bug-catch, Revision 1, and verification log

## Reproduction

```bash
bash verify.sh --run-tamper
```

Requires `g++` (ISO C++17), Python 3.11+, `sympy`, and `mpmath` (`python-flint` optional; automatically falls back to 80-dps `mpmath.iv` with verified numerical parity).
