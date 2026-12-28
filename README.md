# PC-2234: Coupled AFD-Strain-Polar-Carrier-SC Theory of Tetragonal Domains and Twin Walls in SrTiO3

Independent **partial result** toward [Physics Commons PC-2234](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2234) (*Role of antiferrodistortive tetragonal domains and domain walls in enhancing superconductivity in SrTiO3*).

## Summary of Findings

- **Exact symmetry selection rules (Theorem 1, SymPy + 80-dps Arb):** Sapriel compatibility residuals vanish identically; on $(001)$, $Z$--$X/Y$ boundaries lie strictly along $[100]/[010]$ while $X$--$Y$ boundaries lie along $\pm 45^\circ$, explaining why bulk dielectric anisotropy ($\varepsilon_a \approx 25{,}000$, $\varepsilon_c \approx 11{,}000$) produces $[100]/[010]$ patches in scanning SQUID (Noad et al. 2016). In $(110)$ cross-section, exact trace angles are $\arctan(\sqrt{2}) = 54.7356^\circ$ and $35.2644^\circ$, matching the rounded $55^\circ/35^\circ$ labels of `arXiv:2601.13654v1` Fig. 3a.
- **LGD parameter audit & polar soft-mode softening (Theorem 2):** Audited Morozovska et al. (2012, `arXiv:1108.0019`) Table 1 and Eq. (A.5): verified $s_{ij}, R_{ij}, \eta_{ij}^\sigma, a_{11}^\sigma, b_{11}^\sigma$, and caught three discrepancies ($Q_{ij}$ vs. $s\,q_{ij}$ off by $-10.1\%,-15.6\%,-4.3\%$; $a_{12}^\sigma, b_{12}^\sigma$ asymmetric $1\cdot\delta_{12}$ convention; raw $\beta_T/b_{11}^\sigma$ giving $10\times$ too large $c/a-1$). Thick Schiaffino-Stengel walls ($2\xi_W=7.5\text{ nm}$) soften the localized polar eigenvalue by **67.7%** at $4\text{ K}$ vs. **28.6%** for narrow walls ($\xi_W=0.973\text{ nm}$), though proper biquadratic $P^2$ terms alone yield $T_C^{\rm wall}=0$. Thomas-Fermi screening suppresses insulating $P_\perp$ by $57.5\times$ relative to unscreened $P_\parallel=0.893\,\mu\text{C/cm}^2$, restored $29.0\times$ to $0.451\,\mu\text{C/cm}^2$ at $n=10^{20}\text{ cm}^{-3}$.
- **SC-GL coherence-length dilution bounds (Theorem 3):** Exact Poeschl-Teller and Buzdin-Khlyustikov bounds prove bare twin walls ($2\xi_W=2\text{--}8\text{ nm}$) at $\xi_{\rm GL}=100\text{ nm}$ and $\delta\alpha_0=1$ give only **0.010%--0.159%** $\Delta T_c/T_c$ (certified $<1\%$, C++17 matches Arb to `1.2e-6` rel. err; max across 144 grid points `5.41e-6`). Reaching $\Delta T_c/T_c = 10\%$ requires $\Gamma_{\rm eff}\ge 63.25\text{ nm}$ (Buzdin) or $70.27\text{ nm}$ (exact PT at $\delta\alpha_0=1$). Long-range dislocation walls (Hameed et al. 2022) overcome dilution (`2.10e6 a^2` softened zone, `+24.3%` SC-GL boost, $152\times$ the bare $8\text{ nm}$ wall), while static FE core order triggers a volcano crossover to suppression at $\delta\alpha_{\rm FE}^{\rm crit}=2.4068$.
- **Interior anisotropy & `1912.01509v2` audit (Theorem 4):** LST splitting gives $\omega_{E_u}/\omega_{A_{2u}} = 0.6633$; Fang-Howard confinement gives $z_0^Z/z_0^{XY}=1.1466$ (geom.) / $1.1157$ (arith.). Audited `arXiv:1912.01509v2` Eq. (5) $\gamma_n = 1.16\times 10^{-17}\text{ cm}$ mixed-unit convention (`34.07 meV > LO1` naive vs. `4.34 meV` spectroscopic at $n=10^{20}\text{ cm}^{-3}$) and Eq. (6) $\mathbf{k}=0$ $t_{2g}$ splittings (`4.04` and `31.51 meV` from Table I).
- **Scanning-SQUID detectability (Theorem 5):** An $8\text{ nm}$ twin wall is broadened to `3.52 um` FWHM with peak contrast `2.1277e-3` ($<0.003$) relative to a $20\,\mu\text{m}$ domain interior.

## Repository Layout

- `proof.md` — Complete derivations of Theorems 1--5 and literature reconciliation table
- `src/pc2234_solver.cpp` — Zero-dependency ISO C++17 numerical PDE/spectral engine
- `src/analytic_audit.py` — SymPy 1.14.0 + `python-flint` Arb 80-dps (automatic `mpmath.iv` 80-dps fallback)
- `data/` — Deterministic CSV/JSON datasets, `analytic_certs.json`, `primary_sources_audit.json`, `sim_summary.json`
- `verify.sh`, `verify.py` — Strict deterministic rebuild, cross-check, hygiene, and 26-case tamper suite (refuses `python3 -O` / `PYTHONOPTIMIZE=1`)
- `manifest.json` — SHA-256 hashes of every public file (excluding `manifest.json`)
- `trace/events.jsonl` — Redacted `pc-trace/1` research tool trajectory
- `check_output.txt` — Verbatim verification log
- `log.md` — Chronological research, bug-catch, and verification log

## Reproduction

```bash
bash verify.sh --run-tamper
```

Requires `g++` (ISO C++17), Python 3.11+, `sympy`, and `mpmath` (`python-flint` optional; automatically falls back to 80-dps `mpmath.iv` with verified numerical parity).
