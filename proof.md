# Coupled AFD-Strain-Polar-Carrier-Superconductivity Theory of Tetragonal Domains and Twin Walls in Doped SrTiO3

**Problem:** [PC-2234](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2234) (*Role of antiferrodistortive tetragonal domains and domain walls in enhancing superconductivity in SrTiO3*)  
**Scope:** Strictly **partial result** (Revision 2). Clearly separates established background—the $[100]/[010]$ vs. $\pm 45^\circ$ orientation argument credited to Noad et al. (2016, Sec. III p. 5 & Fig. 9 p. 12)—from four new quantitative contributions bearing on PC-2234: (1) coupled 1D LGD–Thomas–Fermi screening (with exact apples-to-apples unscreened $P_\perp$ baseline **and** explicit Eq. (5) doping hardening) and exact Pöschl–Teller polar soft-mode softening, (2) exact Pöschl–Teller / SC-GL coherence-length dilution bounds, exact inversion, finite-domain plateau threshold, and static-FE volcano crossover, (3) exact unified anisotropic 3D and finite-layer $(001)$ slab Coulomb/soft-TO domain calculations (replacing the earlier split opposite-sign tests) plus Fang–Howard confinement scaling, and (4) a scanning-SQUID Pearl-limit PSF contrast bound. Supporting audits of Morozovska et al. (2012), Gastiasoro et al. (2020) Eqs. (5)–(6), and Hameed et al. (2022) Methods Eqs. (2)–(3) are separated clearly; the earlier `+24.3%` dislocation-wall claim remains **withdrawn** (Sec. 4.4). This work does **not** settle the microscopic pairing glue in bulk $\mathrm{SrTiO}_3$ or provide atomic-resolution simultaneous maps of local $T_c$, polarization, and strain.

---

## 1. Unified Physical Answer & What Is New in This Submission

Doped $\mathrm{SrTiO}_3$ undergoes a cubic-to-tetragonal antiferrodistortive (AFD) phase transition ($Pm\bar{3}m \to I4/mcm$) at $T_S \approx 105\text{ K}$, forming three ferroelastic domain variants ($X, Y, Z$) with elongated $c$-axes along $[100], [010], [001]$. Apparent conflicts across experiments arise because distinct probes, geometries, and defect types select **distinct regimes** of the same coupled free-energy functional:

- **Established background (not claimed as a new theorem):** Noad et al. (2016, `arXiv:1605.08418v2`, Sec. III p. 5 & Appendix F Fig. 9 p. 12) already established that $[100]/[010]$ borders separate $Z$ ($c\perp(001)$) from $X/Y$ ($c\parallel(001)$) domains whereas $\pm 45^\circ$ borders occur only between $X$ and $Y$ domains, and used this observation to conclude that the $T_c$ enhancement in $\delta$-doped $\mathrm{SrTiO}_3$ lies primarily within domains rather than at twin boundaries.
- **New results in this submission bearing directly on PC-2234:**
  1. **Theorem 1 (LGD polar soft-mode softening, apples-to-apples Thomas–Fermi screening, and Eq. (5) doping hardening):** Quantifies the $2.37\times$ deeper localized polar softening of thick Schiaffino–Stengel $90^\circ$ HH walls ($67.66\%$ at $4\text{ K}$, $2\xi_W=7.5\text{ nm}$) vs. narrow walls ($28.56\%$, $\xi_W=0.973\text{ nm}$; $T_C^{\rm wall}=0$ from proper biquadratic terms alone). Using the exact same flexo-roto drive with depolarization switched off ($P_\perp^{\rm unscr} = 4.4389\,\mu\text{C/cm}^2$), insulating depolarization suppresses $P_\perp$ by **$285.64\times$** to $0.0155\,\mu\text{C/cm}^2$; bare metallic Thomas–Fermi screening at $n = 10^{20}\text{ cm}^{-3}$ restores $P_\perp$ by **$29.03\times$** to $0.4511\,\mu\text{C/cm}^2$ (**still $9.84\times$ below unscreened**). Adding Eq. (5) soft-mode doping hardening to $\alpha_{\rm bulk}$ creates a **non-monotonic $P_\perp(n)$ dome** peaking near $n = 10^{19}\text{ cm}^{-3}$ ($0.2024\,\mu\text{C/cm}^2$) before dropping to $0.1498\,\mu\text{C/cm}^2$ at $10^{20}\text{ cm}^{-3}$ and $0.0313\,\mu\text{C/cm}^2$ at $10^{21}\text{ cm}^{-3}$.
  2. **Theorem 2 (SC-GL coherence-length dilution, exact inversion, domain-width plateau, and volcano crossover):** Proves bare AFD twin walls ($2\xi_W = 2\text{--}8\text{ nm}$, $\xi_{\rm GL} = 100\text{ nm}$, even at $\delta\alpha_0 = 1$) achieve only $\Delta T_c/T_c = 0.010\%\text{--}0.159\%$ (certified $<1\%$), sets the integrated-strength threshold $\Gamma_{\rm eff} \ge 63.246\text{ nm}$ (Buzdin) / $70.273\text{ nm}$ (exact PT at $\delta\alpha_0 = 1$) for a $10\%$ single-wall shift, computes the exact $95\%$ plateau root $L_d/\xi_{\rm GL} = 38.0503$ ($3.81\,\mu\text{m}$) for domain interiors, and locates the static-FE volcano crossover $\delta\alpha_{\rm FE}^{\rm crit} = 2.4068$.
  3. **Theorem 3 (Unified anisotropic 3D & finite-layer domain calculations + Fang–Howard confinement):** Replaces separate out-of-plane/in-plane tests with single unified calculations per domain where all tensor components act together. Proves exact zero $Z$ vs. $X/Y$ contrast in the full 3D spherical average (`|mu_3D_Z - mu_3D_X| = 1.71e-19`; SymPy $P_2$ average `0`). In an embedded single-subband $(001)$ slab of thickness $d$, the net sign reverses with $k_{F,\rm 2D} d$: Coulomb crosses over at $k_{F,\rm 2D} d = 2.0190$ (`+0.0473` favoring $X/Y$ at $0.05\text{ nm}$ $\to$ `-0.00310` favoring $Z$ at $5.5\text{ nm}$), while the transverse soft-TO trace $T_\chi = \mathrm{Tr}(\boldsymbol{\varepsilon}) - \langle\hat{\mathbf{q}}^\top\boldsymbol{\varepsilon}\hat{\mathbf{q}}\rangle_{\rm slab}$ crosses over with **opposite** thickness trend at $k_{F,\rm 2D} d = 3.0659$ (single-$q_\parallel$ exact root $q_\parallel d = 2.8214$; `+38.5%` favoring $Z$ at $0.05\text{ nm}$ $\to$ `-9.98%` favoring $X/Y$ at $5.5\text{ nm}$). Fang–Howard 1D confinement genuinely involves only $\varepsilon_\perp$ ($\varepsilon_\perp^Z=\varepsilon_c$, $\varepsilon_\perp^{XY}=\varepsilon_a$), giving exact $z_0^Z/z_0^{XY} = (\varepsilon_c/\varepsilon_a)^{1/3} = 0.7606$ ($n_{\rm 3D}^{\rm eff}$ ratio $1.3148$).
  4. **Theorem 4 (Scanning-SQUID Pearl-limit PSF contrast bound):** Certifies that an $8\text{ nm}$ twin wall broadens to $3.52\,\mu\text{m}$ FWHM with peak contrast $2.1277\times 10^{-3} < 0.003$ relative to a $20\,\mu\text{m}$ domain interior of equal intrinsic amplitude.
- **Supporting primary-source audits (background checks, not main theorems):** Algebraic/unit audits of Morozovska et al. (2012, `arXiv:1108.0019`) Table 1 / Eq. (A.5), Gastiasoro et al. (2020, `arXiv:1912.01509v2`) Eqs. (5)–(6), and Hameed et al. (2022, `arXiv:2005.00514`) Methods Eqs. (2)–(3) dimensionless $r_{\min}$ field (with the earlier quantitative `+24.3%` dislocation-wall claim withdrawn).

---

## 2. Background & Algebraic Verification — Orientation Argument (Noad et al. 2016, Fig. 9)

**Credit:** The $[100]/[010]$ versus $\sim 45^\circ$ orientation argument—and the conclusion that the enhanced-$T_c$ patches in $\delta$-doped $\mathrm{SrTiO}_3$ lie primarily inside tetragonal domains rather than at twin walls—is **due to Noad et al. (2016, `arXiv:1605.08418v2`, Sec. III p. 5 and Appendix F Fig. 9 p. 12)**, who also reported a single rare $-45^\circ$ feature (Fig. 10). It is presented here strictly as **background**, not as a new theorem.

As an algebraic consistency check on the standard $Pm\bar{3}m \to I4/mcm$ ferroelastic compatibility condition $\mathbf{x}^\top (\boldsymbol{\varepsilon}_i - \boldsymbol{\varepsilon}_j)\mathbf{x} = 0$ with trace-free spontaneous strain tensors $\boldsymbol{\varepsilon}_X = \mathrm{diag}(e, -e/2, -e/2)$, $\boldsymbol{\varepsilon}_Y = \mathrm{diag}(-e/2, e, -e/2)$, $\boldsymbol{\varepsilon}_Z = \mathrm{diag}(-e/2, -e/2, e)$, SymPy verifies zero residual for all three factorizations (`data/analytic_certs.json`, key `background_sapriel_and_noad_fig9`):
$$\mathbf{x}^\top(\boldsymbol{\varepsilon}_Z - \boldsymbol{\varepsilon}_X)\mathbf{x} = \frac{3}{2}e(z-x)(z+x) = 0,$$
$$\mathbf{x}^\top(\boldsymbol{\varepsilon}_Z - \boldsymbol{\varepsilon}_Y)\mathbf{x} = \frac{3}{2}e(z-y)(z+y) = 0,$$
$$\mathbf{x}^\top(\boldsymbol{\varepsilon}_X - \boldsymbol{\varepsilon}_Y)\mathbf{x} = \frac{3}{2}e(x-y)(x+y) = 0.$$

- **$(001)$ surface intersection (matching Noad et al. 2016 Fig. 9):** $Z$--$X$ and $Z$--$Y$ walls intersect $(001)$ along $[010]$ and $[100]$ ($0^\circ / 90^\circ$), inclined at $45^\circ$ to $(001)$; $X$--$Y$ walls intersect along $[110]$ and $[1\bar{1}0]$ ($\pm 45^\circ$, vertical to $(001)$).
- **$(110)$ cross-section angles (matching `arXiv:2601.13654v1` Fig. 3a p. 6):** In the orthonormal basis $\hat{\mathbf{u}} = (1,-1,0)/\sqrt{2}$, $\hat{\mathbf{v}} = (0,0,1)$ of $(1\bar{1}0)$, the plane $z - x = 0$ satisfies $v = u/\sqrt{2}$, yielding outward-rounded 80-dps Arb trace angles $\arctan(\sqrt{2}) = 54.7356^\circ$ (supplement $125.2644^\circ$) and complement $35.2644^\circ$ (supplement $144.7356^\circ$), matching the rounded $55^\circ/125^\circ$ and $35^\circ/145^\circ$ labels reproduced in `arXiv:2601.13654v1` Fig. 3a.

---

## 3. Theorem 1 — Exact Pöschl–Teller Polar Soft-Mode Spectrum, Apples-to-Apples Thomas–Fermi Screening & Eq. (5) Doping Hardening

### 3.1 Exact Pöschl–Teller Polar Soft-Mode Result

Across a 1D twin-wall profile $\Phi_r(s) = \Phi_s^{\rm wall}\tanh(s/\xi_W)$, the linearized soft-mode stiffness takes the Pöschl–Teller form
$$\bigl[-g_{\rm eff}\partial_s^2 + \alpha_{\rm bulk}(T) - V_0\,\mathrm{sech}^2(s/\xi_W)\bigr]\psi(s) = \lambda\,\psi(s).$$
Setting $s_{\rm PT} = \frac{1}{2}(-1 + \sqrt{1 + 4V_0\xi_W^2/g_{\rm eff}})$ and $\psi_0(s) = \mathrm{sech}^{s_{\rm PT}}(s/\xi_W)$, exact symbolic differentiation verifies the residual vanishes identically (`poschl_teller_ode_residual = 0`), with unique ground-state eigenvalue
$$\lambda_0 = \alpha_{\rm bulk}(T) - \frac{g_{\rm eff}}{\xi_W^2}s_{\rm PT}^2.$$
Thick Schiaffino–Stengel $90^\circ$ HH walls ($2\xi_W = 7.5\text{ nm}$, `arXiv:1803.11082` p. 4) soften the localized polar eigenvalue by **67.66%** at $4\text{ K}$ versus **28.56%** for narrow walls ($\xi_W = 0.973\text{ nm}$)—a **$2.37\times$** deeper softening—though proper biquadratic $P^2$ terms alone yield $T_C^{\rm wall} = 0$ (consistent with Schiaffino & Stengel 2017 p. 5).

### 3.2 Apples-to-Apples Thomas–Fermi Depolarization Screening & Eq. (5) Doping Hardening

For the normal polarization component $P_\perp(s)$, coupled Gauss and Thomas–Fermi equations give $\varphi'' - \kappa_{\rm TF}^2\varphi = (\varepsilon_0\varepsilon_b)^{-1}P_\perp'$, with $E_{\rm dep} = -\varphi'$. In Fourier space (SymPy `thomas_fermi_fourier_residual = 0`):
$$E_{\rm dep}(k) = -\frac{1}{\varepsilon_0\varepsilon_b}\frac{k^2}{k^2 + \kappa_{\rm TF}^2}P_\perp(k).$$

**Revision 2 correction:** Earlier revisions erroneously compared $P_\perp$ against the differently driven tangential component $P_\parallel = 0.8932\,\mu\text{C/cm}^2$ (reporting `57.5x`) and stated that the bare screening run included Eq. (5) doping hardening. Both are now corrected in `src/pc2234_solver.cpp` (`disable_depol` and `include_eq5_hardening` flags) and `data/polar_screening_scan.csv` (`144` rows, `max_wall_residual = 3.80e-3`):

- **Exact apples-to-apples unscreened reference (`disable_depol = true`, identical flexo-roto drive):** For the $90^\circ$ HH wall at $T = 4\text{ K}$ (`2*xi_W = 7.5 nm`, `eq5_hardening = 0`), switching off **only** $E_{\rm dep}$ yields $P_\perp^{\rm unscr} = 4.4389\,\mu\text{C/cm}^2$ (for comparison: `easy_HT` $5.3113$ vs. $0.00991\,\mu\text{C/cm}^2$, **`536.1×`**; `hard_APB` $7.9316$ vs. $0.02829\,\mu\text{C/cm}^2$, **`280.4×`**).
  - Insulating limit ($n = 0$, $E_{\rm dep}$ ON): $P_\perp = 0.01554\,\mu\text{C/cm}^2$ — **`285.64×` suppression** relative to $P_\perp^{\rm unscr} = 4.4389\,\mu\text{C/cm}^2$.
  - Bare metallic TF screening ($n = 10^{20}\text{ cm}^{-3}$, `eq5_hardening = 0`): $P_\perp = 0.45106\,\mu\text{C/cm}^2$ — **`29.03×` restoration** over insulating, **yet still `9.84×` below** $P_\perp^{\rm unscr} = 4.4389\,\mu\text{C/cm}^2$.
- **Adding Gastiasoro et al. (2020) Eq. (5) doping hardening (`eq5_hardening = 1`):** Scales the positive bulk stiffnesses $\alpha_{\rm bulk}(T, n) = \alpha_{\rm bulk}(T, 0)\cdot[\omega_{T,1}(n, T)/\omega_{T,1}(0, T)]^2$ (keeping background $\varepsilon_b = 43$ fixed; note we shift the positive $\alpha_{\rm bulk}$ directly rather than bare $\alpha_B(4\text{ K}) < 0$):

| $n$ ($\text{cm}^{-3}$) | `eq5=0` $P_\perp$ ($\mu\text{C/cm}^2$) | `eq5=0` $P_\perp/P_\perp^{\rm unscr}$ | $\alpha_{\rm hard}$ factor | `eq5=1` $P_\perp$ ($\mu\text{C/cm}^2$) | `eq5=1` $P_\perp^{\rm unscr}$ | `eq5=1` $P_\perp/P_\perp^{\rm unscr}$ | `eq5=1` $P_\parallel$ ($\mu\text{C/cm}^2$) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `0` | `0.01554` | `0.00350` | `1.000` | `0.01554` | `4.4389` | `0.00350` | `0.8932` |
| `1e17` | `0.07028` | `0.01583` | `1.017` | `0.07020` | `4.3938` | `0.01598` | `0.8510` |
| `1e18` | `0.13166` | `0.02966` | `1.168` | `0.12941` | `4.0155` | `0.03223` | `0.5935` |
| `1e19` | `0.24652` | `0.05554` | `2.677` | **`0.20244`** | `2.0241` | `0.10001` | `0.1434` |
| `1e20` | `0.45106` | `0.10162` | `17.767` | `0.14980` | `0.3214` | `0.46603` | `0.01651` |
| `1e21` | `0.78943` | `0.17784` | `168.669` | `0.03134` | `0.0341` | `0.91890` | `0.00167` |

Competition between TF screening (restoring $P_\perp/P_\perp^{\rm unscr}$ toward $1$) and Eq. (5) soft-mode hardening (suppressing $P_\perp^{\rm unscr}$ and $P_\parallel$) produces a **non-monotonic $P_\perp(n)$ dome** peaking near $n = 10^{19}\text{ cm}^{-3}$ ($0.2024\,\mu\text{C/cm}^2$).

### 3.3 Supporting Parameter Audit: Morozovska et al. (2012) Table 1 (`arXiv:1108.0019`, p. 11)

Using printed stiffnesses $(c_{11}, c_{12}, c_{44}) = (3.36, 1.07, 1.27)\times 10^{11}\text{ J/m}^3$, $(q_{11}, q_{12}, q_{44}) = (1.251, -0.108, 0.243)\times 10^{10}\text{ m/F}$, $(r_{11}, r_{12}, r_{44}) = (1.3, -2.5, -2.3)\times 10^{30}\text{ J/m}^5$, and clamped coefficients from Table 1, exact symbolic minimization yields:

1. **Exact matches:** $s_{ij} = (3.5173, -0.8495, 7.8740)\times 10^{-12}\text{ m}^3/\text{J}$ (printed: $3.52, -0.85, 7.87$); $R_{ij} = s\,r = (0.8820, -0.7774, -1.8110)\times 10^{19}\text{ m}^{-2}$ (printed: $0.882, -0.777, -1.811$); $\eta_{ij}^\sigma = (-2.0947, -0.8488, 5.8599)\times 10^{29}\text{ (F m)}^{-1}$ (printed: $-2.095, -0.849, 5.860$); $a_{11}^\sigma = 0.8198\times 10^9$ (printed: $0.820$); $b_{11}^\sigma = 0.9333\times 10^{50}$ (printed: $0.93$).
2. **Discrepancy 1 ($Q_{ij}$ vs. $s\,q_{ij}$):** $Q_{ij} = s\,q = (0.04584, -0.01351, 0.01913)\text{ m}^4/\text{C}^2$ deviates from printed $(0.051, -0.016, 0.020)$ by $-10.1\%$, $-15.6\%$, and $-4.3\%$.
3. **Discrepancy 2 ($a_{12}^\sigma, b_{12}^\sigma$ quartic convention):** Printed $a_{12}^\sigma = 1.396$ and $b_{12}^\sigma = 3.88$ match $u + 1\,\delta_{12}$ ($1.3957, 3.8790$) rather than $u + 2\,\delta_{12}$ ($1.5763, 3.7979$), identifying the asymmetric quartic normalization $\frac{1}{4}a_{11}\sum P_i^4 + a_{12}\sum_{i<j}P_i^2 P_j^2$.
4. **Discrepancy 3 ($\beta_T / b_{11}^\sigma$ $10\times$ mismatch):** Printed $\beta_T = 9.1\times 10^{26}$ and $b_{11}^\sigma = 0.93\times 10^{50}$ yield $\Phi_0 = 17.833\text{ pm}$ and $c/a-1 = 5.277\times 10^{-3}$ ($10\times$ above $\mathrm{SrTiO}_3$ $\approx 5.6\times 10^{-4}$). Calibrating $\beta_T^{\rm cal} = 9.1\times 10^{25}\text{ J/(m}^5\text{K)}$ gives $\Phi_0 = 5.639\text{ pm}$, $c/a-1 = 5.277\times 10^{-4}$, and $\xi_{11} = 0.973\text{ nm}$.

---

## 4. Theorem 2 — SC-GL Coherence-Length Dilution, Exact Thresholds, Volcano Crossover & Dislocation-Wall Audit

Consider the 1D linearized superconducting Ginzburg–Landau equation around a twin wall or domain interior:
$$\bigl[-\xi_{\rm GL}^2\partial_s^2 - \delta\alpha_{\rm loc}(s)\bigr]\Delta(s) = -\frac{\Delta T_c}{T_c^{\rm bulk}}\Delta(s).$$

### 4.1 Exact Pöschl–Teller Wall Bound & Inversion

For $\delta\alpha_{\rm loc}(s) = \delta\alpha_0\,\mathrm{sech}^2(s/\xi_W)$,
$$\frac{\Delta T_c^{\rm wall}}{T_c^{\rm bulk}} = \frac{\xi_{\rm GL}^2}{\xi_W^2}\left[\frac{-1 + \sqrt{1 + 4\delta\alpha_0\xi_W^2/\xi_{\rm GL}^2}}{2}\right]^2 \xrightarrow{\xi_W \ll \xi_{\rm GL}} \left(\frac{\Gamma_{\rm eff}}{2\xi_{\rm GL}}\right)^2, \quad \Gamma_{\rm eff} = 2\delta\alpha_0\xi_W.$$
Exact inversion for target shift $t = \Delta T_c/T_c^{\rm bulk}$ with $\delta\alpha_0 > t$ gives (SymPy residual `0`):
$$\xi_W = \frac{\xi_{\rm GL}\sqrt{t}}{\delta\alpha_0 - t}.$$
With $\xi_{\rm GL} = 100\text{ nm}$ (Noad 2016; Gastiasoro 2020) and $\delta\alpha_0 = 1$, outward-rounded 80-dps Arb encloses $\Delta T_c/T_c^{\rm bulk} < 0.01$ strictly for both $2\xi_W = 2\text{ nm}$ (`9.9980e-5`, `0.010%`) and $2\xi_W = 8\text{ nm}$ (`1.5949e-3`, `0.159%`), matching C++17 monotonic bisection to `1.2e-6` rel. error (`5.41e-6` max across 144 grid points). Reaching $\Delta T_c/T_c^{\rm bulk} = 10\%$ at a single wall requires $\Gamma_{\rm eff} \ge 2\sqrt{0.10}\,\xi_{\rm GL} = 63.246\text{ nm}$ (Buzdin thin-wall bound) or $70.273\text{ nm}$ (exact PT at $\delta\alpha_0 = 1$).

### 4.2 Domain-Interior Plateau Threshold

For a flat domain of width $L_d$ with $\delta\alpha_{\rm loc}(s) = \delta\alpha_{\rm int}\mathbf{1}_{|s|<L_d/2}$, the exact even bound state satisfies $k\tan(kL_d/2) = \kappa$ with $k = \sqrt{\delta\alpha_{\rm int}-t}/\xi_{\rm GL}$ and $\kappa = \sqrt{t}/\xi_{\rm GL}$. Reaching $95\%$ of the plateau ($\delta\alpha_{\rm int}=0.10$, $t=0.095$) requires exact root $L_d/\xi_{\rm GL} = 38.0503$ ($3.81\,\mu\text{m}$ for $\xi_{\rm GL}=100\text{ nm}$; C++17 grid brackets `[30, 40]`), easily satisfied by $10\text{--}100\,\mu\text{m}$ tetragonal domains.

### 4.3 Static-FE Volcano Crossover

Modeling $\delta\alpha(s) = \delta\alpha_{\rm QCP}\,\mathrm{sech}^2((|s|-s_0)/r_c) - \delta\alpha_{\rm FE}\,\mathrm{sech}^2(s/r_{\rm FE})$ yields a monotonic crossover from enhancement to net suppression at $\delta\alpha_{\rm FE}^{\rm crit} = 2.4068$ (`data/sc_gl_phase_diagram.csv`).

### 4.4 Dislocation-Wall Softening Audit (`arXiv:2005.00514`) & Withdrawal of Former `+24.3%` Claim

The earlier `+24.31%` dislocation-wall claim (`disloc_wall_dTc_SCGL`, `152x` bare wall) remains **explicitly withdrawn** (`data/dislocation_vs_twin_wall.csv`): each configuration computes its own softened area ($0 < r_{\min} \le 0.5$) from Hameed et al. (2022, Methods Eqs. (2)–(3)): single edge dislocation `2.1022e6 a_0^2` (`r_min(200 nm) = 0.4685`), converged 401-dipole wall per-period ($2h=64a_0$) **`1.1440e3 a_0^2`** (`w_eff = 17.875 a_0`, `1838x` smaller, `r_min(200 nm) = 0.9894`, converging as $O(1/N_{\rm pair})$: `0.9979` at `n_half=1000`, `0.9989` at `n_half=2000`), and truncated 17-dipole patch **`1.3010e4 a_0^2`** (`11.4x` truncation bias, `r_min(200 nm) = 0.5356`). Halving the underived map coefficient `0.50 -> 0.25` shifts `patch17` from `+24.31%` to `+9.80%` and single dislocation from `+24.41%` to `+7.31%`, while the converged wall flips negative (`-0.41%` / `-0.80%`); `sens_dTc_c025`/`c050` are diagnostic only.

---

## 5. Theorem 3 — Unified Anisotropic 3D & Finite-Layer Domain Calculations + `1912.01509v2` Audit

**Revision 2 correction:** Earlier split "out-of-plane" vs. "in-plane" static $\mu^*$ and LST domain tests are **withdrawn** as separate mechanisms and replaced by **single unified calculations per domain** in which **all** tensor components $(\varepsilon_a, \varepsilon_a, \varepsilon_c)$ or polar modes $(A_{2u}, E_u, E_u)$ act together (`data/interior_mechanisms.csv`, `data/analytic_certs.json`).

### 5.1 Exact Zero Contrast in 3D Bulk vs. Thickness-Dependent Sign Reversal in a Finite $(001)$ Layer

1. **Exact zero contrast in 3D bulk ($SO(3)$ symmetry):**
   - *Anisotropic screened Coulomb:* With $\varepsilon(\hat{\mathbf{q}}) = \hat{\mathbf{q}}^\top \boldsymbol{\varepsilon}\,\hat{\mathbf{q}}$, integrating analytically over $q = 2k_F u$ ($u \in [0, 1]$) gives
     $$\mu_{\rm 3D} = \frac{1}{4\pi}\int_{S^2} d\Omega_{\hat{\mathbf{q}}}\;\frac{q_{\rm TF,0}^2}{8k_F^2\varepsilon(\hat{\mathbf{q}})}\ln\!\left(1 + \frac{4k_F^2\varepsilon(\hat{\mathbf{q}})}{q_{\rm TF,0}^2}\right).$$
     Because $Z$, $X$, and $Y$ domains are related by $SO(3)$ permutations of principal axes, $\mu_{\rm 3D}^Z \equiv \mu_{\rm 3D}^X \equiv \mu_{\rm 3D}^Y$ identically. Direct 48×48 Gauss–Legendre / midpoint quadrature at $n = 10^{20}\text{ cm}^{-3}$ ($\varepsilon_a = 1327.52$, $\varepsilon_c = 584.11$ via Eq. (5)) confirms $\mu_{\rm 3D}^{Z,X,Y} = 0.03093312$ with **`mu_3D_max_abs_diff = 1.711e-19`** (80-bit machine epsilon).
   - *Anisotropic transverse soft-TO susceptibility trace:* For any wavevector $\mathbf{q}$, the basis-independent sum over the two transverse polarizations satisfies $T_\chi(\hat{\mathbf{q}}) = \mathrm{Tr}(\boldsymbol{\varepsilon}) - \hat{\mathbf{q}}^\top\boldsymbol{\varepsilon}\hat{\mathbf{q}}$. Averaging $X$ (or $Y$) over in-plane angle $\phi$ yields the exact Legendre identity (SymPy `to_trace_P2_sympy_residual = 0`):
     $$T_\chi^Z(\theta) - \langle T_\chi^X(\theta, \phi)\rangle_\phi = (\varepsilon_a - \varepsilon_c)\,P_2(\cos\theta), \qquad \int_{-1}^{1} P_2(u)\,du = 0 \quad (\text{SymPy residual } 0).$$
2. **Exact unified finite-layer $(001)$ slab kernel (single lowest subband, embedded uniform slab of thickness $d$):**
   For a $\delta$-doped layer embedded inside undoped $\mathrm{SrTiO}_3$ of the same domain tensor $\boldsymbol{\varepsilon}$ (no image-charge mismatch), integrating over $q_z$ with slab form factor $|\tilde{\rho}(q_z)|^2 = \mathrm{sinc}^2(q_z d/2)$ gives the exact closed-form kernel (SymPy `slab_coulomb_integral_residual = 0`):
   $$V_{\rm 2D}^{\rm bare}(q_\parallel, \phi; d) = \frac{e^2}{d\,\varepsilon_0 \varepsilon_\parallel(\phi)\,q_\parallel^2}\,f_s\!\bigl(\kappa_\parallel(\phi) d\bigr), \qquad f_s(u) = 1 - \frac{1-e^{-u}}{u}, \qquad \kappa_\parallel(\phi) = q_\parallel\sqrt{\frac{\varepsilon_\parallel(\phi)}{\varepsilon_{zz}}},$$
   where $\varepsilon_\parallel(\phi) = \varepsilon_{xx}\cos^2\phi + \varepsilon_{yy}\sin^2\phi$. Under 2D RPA screening ($V_{\rm 2D}^{\rm RPA} = V_{\rm 2D}^{\rm bare}/(1 + \nu_{\rm 2D} V_{\rm 2D}^{\rm bare})$, $n_{\rm 2D} = n_{\rm ref} d$ at $n_{\rm ref} = 10^{20}\text{ cm}^{-3}$), **both** $\varepsilon_\parallel$ and $\varepsilon_{zz}$ act simultaneously, and the same function $f_s(q_\parallel d)$ governs the slab-averaged transverse TO trace via $\langle q_\parallel^2/q^2\rangle_{\rm slab} = f_s(q_\parallel d)$:
   - **Thin-layer limit ($q_\parallel d \ll 1$):** $V_{\rm 2D}^{\rm bare} \to e^2 / (2\varepsilon_0 q_\parallel\sqrt{\varepsilon_{zz}\varepsilon_\parallel(\phi)})$. Because $\sqrt{\varepsilon_a(\varepsilon_c\cos^2\phi+\varepsilon_a\sin^2\phi)} \ge \sqrt{\varepsilon_c\varepsilon_a}$, Coulomb repulsion is **lower in $X/Y$** ($\Delta\mu_{\rm slab} = \mu_Z - \mu_{XY} = +0.04733$ at $d = 0.05\text{ nm}$, **favoring $X/Y$**), whereas $P_2 \to +1$ makes the transverse TO trace **stronger in $Z$** (`+38.5%`, **favoring $Z$**).
   - **Thick single-subband limit ($q_\parallel d \gg 1$, fixed $q_z \lesssim 1/d \ll q_\parallel$):** $V_{\rm 2D}^{\rm bare} \to e^2 / (d\varepsilon_0\varepsilon_\parallel(\phi)q_\parallel^2)$ favors **$Z$** ($\Delta\mu_{\rm slab} < 0$), whereas $P_2 \to -1/2$ makes the transverse TO trace **stronger in $X/Y$** (`-16.0%` at $d=60\text{ nm}$). *(Multi-subband occupation in truly thick layers restores the 3D zero-contrast limit.)*
   - **Exact crossovers:** At $n_{\rm ref} = 10^{20}\text{ cm}^{-3}$, 48×32 Gauss–Legendre quadrature finds the unified Coulomb sign reversal at **`k_F2D * d = 2.0190`** (between $d = 1.5\text{ nm}$ and $2.0\text{ nm}$) and the unified transverse TO trace sign reversal at **`k_F2D * d = 3.0659`** (matching the exact 80-dps Arb single-$q_\parallel$ root of $(1-e^{-u})/u = 1/3$, $u^* = 2.82143937$):

| $d$ (nm) | $k_{F,\rm 2D} d$ | $\mu_{\rm slab}^Z$ | $\mu_{\rm slab}^{XY}$ | $\Delta\mu = \mu_Z - \mu_{XY}$ | Coulomb favors | $\Delta T_\chi / T_\chi^{XY}$ | TO trace favors |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `0.05` | `0.0089` | `0.45265` | `0.40532` | **`+0.04733`** | $X/Y$ | **`+38.52%`** | $Z$ |
| `1.50` | `1.4562` | `0.11437` | `0.11231` | `+0.00205` | $X/Y$ | `+8.70%` | $Z$ |
| `2.00` | `2.2420` | `0.09246` | `0.09328` | `-0.00081` | $Z$ | `+2.91%` | $Z$ |
| `3.00` | `4.1188` | `0.06698` | `0.06974` | `-0.00276` | $Z$ | `-3.71%` | $X/Y$ |
| **`5.50`** | `10.224` | `0.04007` | `0.04317` | **`-0.00310`** | $Z$ | **`-9.98%`** | $X/Y$ |
| **`36.90`** | `177.68` | `0.00704` | `0.00811` | **`-0.00107`** | $Z$ (multi-subband $\to 0$) | **`-15.69%`** | $X/Y$ (multi-subband $\to 0$) |

   Thus, static dielectric anisotropy alone **does not yield a thickness-independent domain sign**: its net sign depends on $k_{F,\rm 2D} d$, and in Noad et al.'s $d = 5.5\text{ nm}$ sample ($\Delta\mu \approx -0.0031$ in the single-subband estimate) the static-Coulomb shift is tiny while the transverse TO trace differs by `-10.0%`—and opposite-sign relative to Coulomb!
3. **Fang–Howard 1D vertical confinement (genuinely $\varepsilon_\perp$-only):** Minimizing $E(b) = \hbar^2 b^2/(8m^*) + 3e^2 n/(4\varepsilon_0\varepsilon_\perp b)$ gives exact scaling $z_0 \propto \varepsilon_\perp^{1/3}$ (SymPy exponent `1/3`). With $\varepsilon_\perp^Z = \varepsilon_c = 11{,}000$ and $\varepsilon_\perp^{XY} = \varepsilon_a = 25{,}000$, outward-rounded Arb certifies $z_0^Z/z_0^{XY} = 0.76059049$, $n_{\rm 3D}^{\mathrm{eff},Z}/n_{\rm 3D}^{\mathrm{eff},XY} = 1.31476795$, and $E_0^Z/E_0^{XY} = 1.72861475$ (sign reverses across the superconducting dome peak; near peak, density shifts alone lower $T_c$ either way).

### 5.2 Supporting Equation Audit: `arXiv:1912.01509v2` Eqs. (5)–(6)

- **Eq. (5) (p. 7) mixed-unit audit:** `gamma_n = 1.16e-17 cm` uses wavenumber-squared units ($\text{cm}^{-2}/\text{cm}^{-3}$): converting via $(8.06554\text{ cm}^{-1}/\text{meV})^2$ yields $\omega_{T,1} = 4.3395\text{ meV} < \omega_{L,1} = 21.3\text{ meV}$ at $n = 10^{20}\text{ cm}^{-3}$, whereas naive $\text{meV}^2\text{cm}^3$ yields $34.0735\text{ meV} > \omega_{L,1}$.
- **Eq. (6) (p. 8) $t_{2g}$ audit:** Using Table I ($\xi = 19.3\text{ meV}$, $\Delta = -2.2\text{ meV}$), exact $\mathbf{k}=0$ eigenvalues are $(-11.8500, -7.8071, +19.6571)\text{ meV}$, giving splittings of $4.0429$ and $31.5071\text{ meV}$ ($4.51\text{ meV}$ above the approximate $27\text{ meV}$ DFT splitting quoted in Sec. II.B).

---

## 6. Theorem 4 — Percolative Transport vs. Scanning-SQUID Pearl-Limit Detectability

Convolving a uniform top-hat region of width $w$ with a Gaussian-regularized pickup-loop PSF ($\sigma_{\rm PSF} = 1.5\,\mu\text{m}$, matching the $3\,\mu\text{m}$ SQUID loop diameter in Noad et al. 2016) gives peak signal $\mathrm{erf}(w/(2\sqrt{2}\sigma_{\rm PSF}))$. For an $8\text{ nm}$ twin wall vs. a $20\,\mu\text{m}$ domain interior of equal intrinsic amplitude, outward-rounded Arb certifies peak contrast ratio **`2.1277e-3 < 0.003`** and apparent FWHM **`3.52 um`** vs. **`20.00 um`**. Thus scanning SQUID selectively resolves micron-wide domain interiors, whereas percolative 1D transport (Lin et al. 2014, `arXiv:1409.2423` pp. 4–5; Pai et al. 2018, `arXiv:1707.01468`) detects narrow spanning filaments with filling fraction $f_{\rm wall} \sim 2\xi_W/L_d \ll 1$.

---

## 7. Numerical Cross-Checks (ISO C++17 Engine)

All values generated by `src/pc2234_solver.cpp` (`-O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, 80-bit `long double`, deterministic `8/8` byte-identical double-run) and cross-checked against `python-flint 0.9.0` Arb (80 dps) are recorded verbatim in `data/sim_summary.json` and `check_output.txt`:

| Quantity | C++17 numerical | Analytic / Arb (80 dps) | Rel. error / note |
| --- | --- | --- | --- |
| Bare $2\text{ nm}$ wall $\Delta T_c/T_c$ ($\delta\alpha_0=1, \xi_{\rm GL}=100\text{ nm}$) | `9.99801289e-5` | `9.99800050e-5` | `1.24e-6` |
| Bare $8\text{ nm}$ wall $\Delta T_c/T_c$ ($\delta\alpha_0=1, \xi_{\rm GL}=100\text{ nm}$) | `1.59490235e-3` | `1.59490039e-3` | `1.23e-6` |
| Max SC-GL Pöschl–Teller rel. error (all 144 grid pts) | `5.408835e-6` | exact PT | monotonic bisection tail BC |
| Max polar Hessian Pöschl–Teller rel. error (108 pts) | `3.280213e-4` | exact PT | `N=1201` grid |
| $95\%$ domain-interior plateau $L_d/\xi_{\rm GL}$ ($\delta\alpha_{\rm int}=0.10$) | `40.000` (grid) | `38.0503` (exact root) | bracketed `[30, 40]` |
| $90^\circ$ HH $P_\perp^{\rm unscr}(4\text{ K}, E_{\rm dep}=0)$ | `4.4389 uC/cm^2` | same $E_{\rm FR}$ drive | apples-to-apples baseline |
| $90^\circ$ HH $P_\perp(4\text{ K}, n=0)$ (`eq5=0`) | `0.01554 uC/cm^2` | `285.64x` suppression | vs. `P_perp^unscr` |
| $90^\circ$ HH $P_\perp(4\text{ K}, n=10^{20})$ (`eq5=0`) | `0.45106 uC/cm^2` | `9.84x` below unscr. | `29.03x` above insulating |
| $90^\circ$ HH $P_\perp(4\text{ K}, n=10^{20})$ (`eq5=1`) | `0.14980 uC/cm^2` | dome peak `0.2024` at `1e19` | Eq. (5) $\alpha_{\rm hard}=17.77\times$ |
| $90^\circ$ HH polar softening $1-\lambda_0/\alpha_{\rm bulk}$ ($4\text{ K}$) | `28.56%` (narrow) / `67.66%` (thick) | $2.37\times$ deeper thick wall | $T_C^{\rm wall}=0$ (proper $P^2$ alone) |
| Volcano static-FE crossover $\delta\alpha_{\rm FE}^{\rm crit}$ | `2.4068` | sign flip in `[2.40, 2.55]` | enhancement $\to$ suppression |
| Single edge dislocation softened area ($0 < r_{\min} \le 0.5$) | `2.1022e6 a_0^2` | $1/r$ decay | `r_min(200 nm) = 0.4685` |
| Converged 401-dipole wall softened area / period ($2h=64a_0$) | `1.1440e3 a_0^2` | $w_{\rm eff}=17.875 a_0$ | `r_min(200 nm) = 0.9894` |
| Truncated 17-dipole patch softened area / period (diag.) | `1.3010e4 a_0^2` | $11.4\times$ truncation bias | `r_min(200 nm) = 0.5356` |
| Full 3D anisotropic Coulomb `|mu_Z - mu_X|`, `|mu_Z - mu_Y|` | `1.711e-19` | `0` (exact $SO(3)$) | 48×48 quadrature |
| Slab Coulomb crossover $k_{F,\rm 2D} d$ | `2.0190` | `+0.0473` $\to$ `-0.00074` | `d=5.5 nm`: `-0.00310` |
| Slab transverse TO $P_2$ crossover ($k_{F,\rm 2D} d$ / single $q_\parallel d$) | `3.0659` | `2.821439` (Arb Wien root) | `d=5.5 nm`: `-9.98%` |
| Fang–Howard $z_0^Z/z_0^{XY} = (\varepsilon_c/\varepsilon_a)^{1/3}$ | `0.76059049` | `0.76059049` | $n_{\rm 3D}^{\rm eff}$ ratio `1.314768` |
| SQUID $8\text{ nm}$ wall vs. $20\,\mu\text{m}$ domain peak ratio | `2.127690e-3` | `2.127690e-3` | `< 0.003` certified |
| SQUID apparent FWHM ($20\,\mu\text{m}$ domain vs. $8\text{ nm}$ wall) | `20.0000` vs. `3.5200 um` | PSF `sigma=1.5 um` | resolution-broadened wall |

---

## 8. Reconciliation of Experimental Studies & Open Conditions

| Study | Geometry / Probe | Observed $T_c$ effect | Role / regime in unified model |
| --- | --- | --- | --- |
| Lin et al. (2014) `1409.2423` | Bulk Nb-STO, transport | $R=0$ above bulk $T_c$ | Percolative 1D twin-wall filament |
| Noad et al. (2016) `1605.08418` | $\delta$-doped Nb-STO, SQUID | $\gtrsim 10\%$ higher in $[100]/[010]$ patches | Background orientation argument (Fig. 9); thickness-dependent unified slab sign (Coulomb vs. TO trace) + Fang–Howard $z_0^Z/z_0^{XY}=0.7606$ |
| Wissberg & Kalisky (2017) `1704.07585` | External SC film on STO, SQUID | $0.05\text{--}2.86\%$ modulation, also $>T_c$ | Substrate-imprinted strain/normal-$R$ modulation |
| Pai et al. (2018) `1707.01468` | LAO/STO c-AFM nanowires | Width-independent $I_c\approx 10\text{ nA}$, $T_c\approx 250\text{--}300\text{ mK}$ | Quasi-1D twin-wall channel ($\sim 50\text{--}100\text{ nm}$) |
| Noad et al. (2019) `1805.08549` | LAO/STO, SQUID (Samples A vs. B) | Thin polar-catastrophe A more sensitive to narrow features | Thin-2DEG electrostatic susceptibility to polar walls |
| Herrera et al. (2019) `1808.03739` | Uniaxially strained Nb-STO | Strong $T_c$ rise under tension ($\sim 0.8\text{ K}$ onset); drop under compression | Long-range strain softening of TO mode |
| Russell et al. (2019) `1909.04782` | Compressively strained STO film | Out-of-plane $P_z$ onset ($92.4, 39.1\text{ K}$) tied to $\rho(T)$ anomaly | Static FE order + strain-tuned polar transition |
| Hameed et al. (2022) `2005.00514` | Plastically deformed STO | $\sim 2\times$ $T_c$ boost near dislocations | $r_{\min}$ field reproduced; quantitative $\Delta T_c/T_c$ not derived (former `+24.3%` claim withdrawn) |

**Remaining open problems (why this is strictly a partial result):** (1) Direct nanoscale imaging of $T_c(\mathbf{r})$ simultaneously with local polarization $P(\mathbf{r})$, strain $\varepsilon(\mathbf{r})$, domain orientation ($Z$ vs. $X/Y$), and carrier density $n(\mathbf{r})$ at $<10\text{ nm}$ resolution; (2) full multi-subband self-consistent Schrödinger–Poisson–Eliashberg calculations in $\delta$-doped $\mathrm{SrTiO}_3$ combining anisotropic $\boldsymbol{\varepsilon}$, polar phonons, and Rashba/LO/plasmon pairing (and deriving $\Delta T_c(r_{\min})$ near a ferroelectric QCP); (3) measuring the exact superconducting coherence length inside quasi-1D twin-wall channels versus bulk $\delta$-doped layers; (4) mapping exact domain-wall free-carrier segregation and oxygen-vacancy pinning energies.
