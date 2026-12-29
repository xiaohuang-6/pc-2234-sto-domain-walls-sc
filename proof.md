# Coupled AFD-Strain-Polar-Carrier-Superconductivity Theory of Tetragonal Domains and Twin Walls in Doped SrTiO3

**Problem:** [PC-2234](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2234) (*Role of antiferrodistortive tetragonal domains and domain walls in enhancing superconductivity in SrTiO3*)  
**Scope:** Strictly **partial result** (Revision 1). This document clearly separates established background—specifically the $[100]/[010]$ vs. $\pm 45^\circ$ orientation argument credited to Noad et al. (2016, Sec. III p. 5 & Fig. 9 p. 12)—from four new quantitative contributions bearing on PC-2234: (1) coupled 1D LGD polar soft-mode spectrum and Thomas–Fermi screening across $90^\circ$/$180^\circ$ walls, (2) exact Pöschl–Teller / SC-GL coherence-length dilution bounds, exact inversion, finite-domain plateau threshold, and static-FE volcano crossover, (3) corrected opposite-sign domain-interior predictions separating out-of-plane $\varepsilon_\perp$ from in-plane $\varepsilon_\parallel$, and (4) a scanning-SQUID Pearl-limit PSF contrast bound. Supporting primary-source audits of Morozovska et al. (2012), Gastiasoro et al. (2020), and Hameed et al. (2022) are separated clearly; the earlier quantitative `+24.3%` dislocation-wall $\Delta T_c/T_c$ claim is **explicitly withdrawn** (see Sec. 4.4). This work does **not** settle the microscopic pairing glue in bulk $\mathrm{SrTiO}_3$ or provide atomic-resolution simultaneous maps of local $T_c$, polarization, and strain.

---

## 1. Unified Physical Answer & What Is New in This Submission

Doped $\mathrm{SrTiO}_3$ undergoes a cubic-to-tetragonal antiferrodistortive (AFD) phase transition ($Pm\bar{3}m \to I4/mcm$) at $T_S \approx 105\text{ K}$, forming three ferroelastic domain variants ($X, Y, Z$) with elongated $c$-axes along $[100], [010], [001]$. Apparent conflicts across experiments arise because distinct probes, geometries, and defect types select **distinct regimes** of the same coupled free-energy functional:

- **Established background (not claimed as a new theorem):** Noad et al. (2016, `arXiv:1605.08418v2`, Sec. III p. 5 & Appendix F Fig. 9 p. 12) already established that $[100]/[010]$ borders separate $Z$ ($c\perp(001)$) from $X/Y$ ($c\parallel(001)$) domains whereas $\pm 45^\circ$ borders occur only between $X$ and $Y$ domains, and used this observation to conclude that the $T_c$ enhancement in $\delta$-doped $\mathrm{SrTiO}_3$ lies primarily within domains rather than at twin boundaries.
- **New results in this submission bearing directly on PC-2234:**
  1. **Theorem 1 (LGD polar soft-mode softening & Thomas–Fermi screening):** Quantifies the $2.37\times$ deeper localized polar softening of thick Schiaffino–Stengel $90^\circ$ HH walls ($67.66\%$ at $4\text{ K}$, $2\xi_W=7.5\text{ nm}$) vs. narrow walls ($28.56\%$, $\xi_W=0.973\text{ nm}$) while confirming $T_C^{\rm wall}=0$ from proper biquadratic terms alone, and solves the coupled 1D LGD–Thomas–Fermi system showing $57.5\times$ depolarization suppression of $P_\perp$ at $n=0$ vs. $29.0\times$ metallic restoration at $n=10^{20}\text{ cm}^{-3}$.
  2. **Theorem 2 (SC-GL coherence-length dilution, exact inversion, domain-width plateau, and volcano crossover):** Proves that bare AFD twin walls ($2\xi_W = 2\text{--}8\text{ nm}$, $\xi_{\rm GL} = 100\text{ nm}$, even at $\delta\alpha_0 = 1$) achieve only $\Delta T_c/T_c = 0.010\%\text{--}0.159\%$ (certified $<1\%$), sets the exact integrated-strength threshold $\Gamma_{\rm eff} \ge 63.246\text{ nm}$ (Buzdin) / $70.273\text{ nm}$ (exact PT at $\delta\alpha_0 = 1$) for a $10\%$ single-wall shift, computes the exact $95\%$ plateau root $L_d/\xi_{\rm GL} = 38.0503$ ($3.81\,\mu\text{m}$) for domain interiors, and locates the static-FE volcano crossover $\delta\alpha_{\rm FE}^{\rm crit} = 2.4068$.
  3. **Theorem 3 (Corrected opposite-sign domain-interior predictions):** Fixes the out-of-plane vs. in-plane permittivity assignment for $(001)$ layers ($\varepsilon_\perp^Z = \varepsilon_c \approx 11{,}000$, $\varepsilon_\perp^{XY} = \varepsilon_a \approx 25{,}000$, distinct from in-plane $\varepsilon_\parallel^Z = \varepsilon_a$, $\varepsilon_\parallel^{XY} = \sqrt{\varepsilon_a\varepsilon_c}$ or $(\varepsilon_a+\varepsilon_c)/2$), yielding exact Fang–Howard ratio $z_0^Z/z_0^{XY} = (\varepsilon_c/\varepsilon_a)^{1/3} = 0.7606$ ($n_{\rm 3D}^{\rm eff,Z}/n_{\rm 3D}^{\rm eff,XY} = 1.3148$) and demonstrating that **out-of-plane** mechanisms ($\mu^*(\varepsilon_\perp)$ and out-of-plane TO mode) favor **$X/Y$** domains whereas **in-plane** mechanisms ($\mu^*(\varepsilon_\parallel)$ and in-plane TO average) favor **$Z$** domains—turning Noad et al.'s qualitative dielectric hypothesis into sharp, falsifiable sign tests.
  4. **Theorem 4 (Scanning-SQUID Pearl-limit PSF contrast bound):** Certifies that an $8\text{ nm}$ twin wall broadens to $3.52\,\mu\text{m}$ FWHM with peak contrast $2.1277\times 10^{-3} < 0.003$ relative to a $20\,\mu\text{m}$ domain interior of equal intrinsic amplitude, quantitatively explaining why scanning SQUID resolves micron-wide domains while percolative transport detects narrow spanning filaments.
- **Supporting primary-source audits (background checks, not main theorems):** Algebraic/unit audits of Morozovska et al. (2012, `arXiv:1108.0019`) Table 1 / Eq. (A.5), Gastiasoro et al. (2020, `arXiv:1912.01509v2`) Eqs. (5)–(6), and Hameed et al. (2022, `arXiv:2005.00514`) Methods Eqs. (2)–(3) dimensionless softening field $r_{\min}$ (with the earlier quantitative `+24.3%` dislocation-wall $\Delta T_c/T_c$ claim withdrawn).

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

## 3. Theorem 1 — Exact Pöschl–Teller Polar Soft-Mode Spectrum & Thomas–Fermi Screening

### 3.1 Exact Pöschl–Teller Polar Soft-Mode Result

Across a 1D twin-wall profile $\Phi_r(s) = \Phi_s^{\rm wall}\tanh(s/\xi_W)$, the linearized soft-mode stiffness takes the Pöschl–Teller form
$$\bigl[-g_{\rm eff}\partial_s^2 + \alpha_{\rm bulk}(T) - V_0\,\mathrm{sech}^2(s/\xi_W)\bigr]\psi(s) = \lambda\,\psi(s).$$
Setting $s_{\rm PT} = \frac{1}{2}(-1 + \sqrt{1 + 4V_0\xi_W^2/g_{\rm eff}})$ and $\psi_0(s) = \mathrm{sech}^{s_{\rm PT}}(s/\xi_W)$, exact symbolic differentiation verifies the residual vanishes identically (`poschl_teller_ode_residual = 0`), with unique ground-state eigenvalue
$$\lambda_0 = \alpha_{\rm bulk}(T) - \frac{g_{\rm eff}}{\xi_W^2}s_{\rm PT}^2.$$
Because $s_{\rm PT}^2 / \xi_W^2$ increases monotonically with $\xi_W$ at fixed $V_0$ (approaching $V_0/g_{\rm eff}$ as $\xi_W \to \infty$), thick Schiaffino–Stengel $90^\circ$ HH walls ($2\xi_W = 7.5\text{ nm}$, `arXiv:1803.11082` p. 4) soften the localized polar eigenvalue by **67.66%** at $4\text{ K}$ versus **28.56%** for narrow walls ($\xi_W = 0.973\text{ nm}$)—a **$2.37\times$** deeper softening—though proper biquadratic $P^2$ terms alone yield $T_C^{\rm wall} = 0$ (consistent with Schiaffino & Stengel 2017 p. 5).

### 3.2 Exact Thomas–Fermi Depolarization Screening

For the normal polarization component $P_\perp(s)$, coupled Gauss and Thomas–Fermi equations give $\varphi'' - \kappa_{\rm TF}^2\varphi = (\varepsilon_0\varepsilon_b)^{-1}P_\perp'$, with $E_{\rm dep} = -\varphi'$. In Fourier space (SymPy `thomas_fermi_fourier_residual = 0`):
$$E_{\rm dep}(k) = -\frac{1}{\varepsilon_0\varepsilon_b}\frac{k^2}{k^2 + \kappa_{\rm TF}^2}P_\perp(k).$$
Solving the coupled 1D nonlinear LGD–Thomas–Fermi system (`src/pc2234_solver.cpp` Module 1, `max_wall_residual = 3.80e-3`), insulating depolarization ($n=0$) suppresses $P_\perp$ to $0.0155\,\mu\text{C/cm}^2$—**$57.5\times$** below unscreened tangential $P_\parallel = 0.8932\,\mu\text{C/cm}^2$—while metallic screening at $n = 10^{20}\text{ cm}^{-3}$ restores $P_\perp$ by **$29.0\times$** to $0.4511\,\mu\text{C/cm}^2$ (even while bulk doping hardens $\omega_{T,1}$ via Eq. (5) of `1912.01509v2`).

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

When a twin wall or defect core becomes statically ferroelectric ($P_0 \ne 0$), local polar fluctuations harden and suppress pairing inside radius $r_{\rm FE}$, flanked by QCP-softened lobes. Modeling $\delta\alpha(s) = \delta\alpha_{\rm QCP}\,\mathrm{sech}^2((|s|-s_0)/r_c) - \delta\alpha_{\rm FE}\,\mathrm{sech}^2(s/r_{\rm FE})$ yields a monotonic crossover from enhancement to net suppression at $\delta\alpha_{\rm FE}^{\rm crit} = 2.4068$ (`data/sc_gl_phase_diagram.csv`).

### 4.4 Dislocation-Wall Softening Audit (`arXiv:2005.00514`) & Withdrawal of Former `+24.3%` Claim

**Explicit withdrawal (Revision 1):** The earlier submission claimed $\Delta T_c/T_c = +24.31\%$ across a 17-dipole dislocation-wall patch ($152\times$ the bare $8\text{ nm}$ twin wall) and repeated the single-dislocation softened area (`2.10e6 a^2`) on the wall row. We **withdraw that quantitative enhancement claim completely** for three reasons confirmed directly in code and recomputation (`data/dislocation_vs_twin_wall.csv`):

1. **Copy-pasted softened area fixed:** Each configuration now computes its own distinct softened area ($0 < r_{\min} \le 0.5$) from Hameed et al. (2022, `arXiv:2005.00514`, Methods Eqs. (2)–(3), $\lambda_1 = -5\times 10^3\text{ meV}^2$, $\lambda_2 = -2\times 10^4\text{ meV}^2$, $\omega_T = 2\text{ meV}$, $\sigma = 0.24$):
   - **Single edge dislocation** ($b = (1,1)a_0$, polynomial $1/r$ decay): full-plane softened area **`2.1022e6 a_0^2`** (`r_min(50 nm) = -1.126`, `r_min(200 nm) = 0.468`).
   - **Converged dislocation wall** ($h = 32a_0$, $b=(2,2)a_0$, $b'=(2,-2)a_0$, $n = -200\dots 200$, 401 dipole pairs): its **own** per-period ($y \in [-h, h]$, $2h = 64a_0$) softened area is only **`1.1440e3 a_0^2`** (effective sheet width `17.875 a_0` $\approx 7.0\text{ nm}$)—**$1{,}838\times$ smaller** than the single-dislocation area—and its field along $y_{\rm cut} = 0.25 h$ decays rapidly to **`r_min(50 nm) = 0.9895`**, **`r_min(200 nm) = 0.9894`** (residual `~1%` finite-wall end effect from $L_{\rm wall} = 12{,}800\,a_0$), confirming the exponential screening $\varepsilon \sim e^{-r/|b|}$ noted in Hameed et al. Methods p. 18.
   - **Finite 17-dipole patch** ($n = -8\dots 8$, diagnostic only): per-period area **`1.3010e4 a_0^2`** (**$11.4\times$** inflated by finite-wall truncation!) with artificial long-range tail `r_min(50 nm) = 0.7662`, `r_min(200 nm) = 0.5356`.
2. **No wall-over-single enhancement:** Under the same illustrative ansatz, the old 17-dipole patch gave `+24.31%` versus `+24.41%` for a single edge dislocation—no wall advantage at all—while the **converged** 401-dipole wall actually flips to **net suppression** (`-0.41%` at `c_map = 0.50`, `-0.80%` at `c_map = 0.25`) because the FE-ordered core dominates over the exponentially screened softened sheet.
3. **Underived pairing-map sensitivity:** Hameed et al. (2022, Methods p. 18) explicitly state that converting $r_{\min}$ to $\Delta T_c/T_c$ is model-dependent and unknown at the QCP. Halving the arbitrary coefficient `c_map` in $\delta\alpha = \min(1.5, c_{\rm map}(1/\max(r_{\min}, 0.1) - 1))$ from `0.50` to `0.25` slashes the 17-dipole patch value from **`+24.31%` to `+9.80%`** and the single-dislocation value from **`+24.41%` to `+7.31%`**. Accordingly, `sens_dTc_c025` and `sens_dTc_c050` are retained solely as non-predictive sensitivity diagnostics; `disloc_wall_dTc_SCGL` has been removed from `data/sim_summary.json`.

---

## 5. Theorem 3 — Corrected Domain-Interior Dielectric-Anisotropy Predictions & `1912.01509v2` Audit

For a quasi-2D electron layer in the $(001)$ plane of tetragonal $\mathrm{SrTiO}_3$ ($\varepsilon_a \approx 25{,}000$, $\varepsilon_c \approx 11{,}000$; Sakudo & Unoki 1971, cited in `arXiv:1605.08418v2` p. 6), **out-of-plane** and **in-plane** dielectric components must be assigned strictly separately:

| Domain | $c$-axis vs. $(001)$ layer | Out-of-plane $\varepsilon_\perp$ | In-plane $\varepsilon_\parallel$ | Out-of-plane TO mode | In-plane TO modes |
| --- | --- | --- | --- | --- | --- |
| **$Z$ (`a-a`)** | $c \perp (001)$ | **$\varepsilon_c \approx 11{,}000$** | $\varepsilon_a \approx 25{,}000$ | $A_{2u}$ (hard) | $E_u, E_u$ (both soft) |
| **$X$ or $Y$ (`a-c`)** | $c \parallel (001)$ | **$\varepsilon_a \approx 25{,}000$** | $\sqrt{\varepsilon_a\varepsilon_c} \approx 16{,}583$ (geom.) / $18{,}000$ (arith.) | $E_u$ (soft) | $E_u, A_{2u}$ (mixed) |

*(Note: in an isotropic 3D bulk crystal without a distinguished layer normal, all three domain variants share the same trace $(2\varepsilon_a+\varepsilon_c)/3$, so bulk dielectric contrast vanishes identically.)*

### 5.1 Opposite-Sign Predictions: Out-of-Plane $\varepsilon_\perp$ vs. In-Plane $\varepsilon_\parallel$

All relative shifts below are defined as $(T_c^Z - T_c^{XY})/T_c^{XY}$ (so **negative favors $X/Y$** and **positive favors $Z$**; `data/interior_mechanisms.csv`, `data/analytic_certs.json`):

1. **Fang–Howard 2D vertical confinement (out-of-plane $\varepsilon_\perp$):** Minimizing $E(b) = \hbar^2 b^2/(8m^*) + 3e^2 n/(4\varepsilon_0\varepsilon_\perp b)$ gives exact scaling $z_0 \propto \varepsilon_\perp^{1/3}$ (SymPy exponent `1/3`). Because $\varepsilon_\perp^Z = \varepsilon_c \approx 11{,}000 < \varepsilon_a = \varepsilon_\perp^{XY} \approx 25{,}000$, outward-rounded 80-dps Arb certifies (with zero geom./arith. ambiguity):
   $$\frac{z_0^Z}{z_0^{XY}} = \left(\frac{\varepsilon_c}{\varepsilon_a}\right)^{1/3} = \left(\frac{11{,}000}{25{,}000}\right)^{1/3} = 0.76059049, \qquad \frac{n_{\rm 3D}^{\mathrm{eff},Z}}{n_{\rm 3D}^{\mathrm{eff},XY}} = \left(\frac{\varepsilon_a}{\varepsilon_c}\right)^{1/3} = 1.31476795, \qquad \frac{E_0^Z}{E_0^{XY}} = 1.72861475.$$
   Thus electrons in **$Z$ domains are $23.9\%$ more tightly confined** along $z$, yielding a **$31.5\%$ higher** effective 3D density $n_{\rm 3D}^{\rm eff} \sim n_{\rm 2D}/z_0$ (reversing our earlier erroneous `1.147`/`1.116` values!). On the **underdoped** side of the dome higher $n_{\rm 3D}^{\rm eff}$ raises $T_c^Z$, whereas on the **overdoped** side it raises $T_c^{XY}$; near the bulk dome peak (Noad et al. 2016 p. 7 note $1\text{ at.}\%\text{ Nb}$ sits near peak), a density shift alone would lower $T_c$ in either direction.
2. **Static Morel–Anderson $\mu^*$ (exact $s$-wave RPA angular average $\mu = \frac{k_{\rm TF}^2}{8k_F^2}\ln(1 + 4k_F^2/k_{\rm TF}^2)$, Eq. (5)-damped $\varepsilon(n)$, two-point BCS factor $\exp[-1/(\lambda_0-\mu_Z^*) + 1/(\lambda_0-\mu_{XY}^*)] - 1$ at $\lambda_0 = 0.25$):**
   - **Out-of-plane $\varepsilon_\perp$** ($\varepsilon_\perp^Z = \varepsilon_c < \varepsilon_\perp^{XY} = \varepsilon_a$): $\mu_Z > \mu_{XY}$ everywhere, yielding **negative** shifts **`-13.7%` to `-38.4%`** across $n = 10^{17}\text{--}10^{20}\text{ cm}^{-3}$ (`-62.3%` at $3\times 10^{20}$, `-92.1%` at $10^{21}\text{ cm}^{-3}$ where $\mu_Z^* = 0.130$ approaches $\lambda_0 = 0.25$ and the single-term estimate becomes strongly $\lambda_0$-sensitive)—**favoring $X/Y$ domains**.
   - **In-plane $\varepsilon_\parallel$** (Noad et al. 2016 p. 7 geometry, $\varepsilon_\parallel^Z = \varepsilon_a > \varepsilon_\parallel^{XY}$): $\mu_Z < \mu_{XY}$ everywhere, yielding **positive** shifts **`+6.3%` to `+21.7%`** (geometric mean) and **`+4.8%` to `+16.3%`** (arithmetic mean) across $n = 10^{17}\text{--}10^{20}\text{ cm}^{-3}$ (up to `+151%`/`+101%` at $10^{21}\text{ cm}^{-3}$ with the same $\lambda_0 = 0.25$ sensitivity caveat)—**favoring $Z$ domains**.
   - **High-frequency $\varepsilon_\infty = 5.5$ control:** yields `0.0%` domain contrast.
3. **LST soft-TO splitting (`1912.01509v2` Eq. (4)):** $\omega_{E_u}/\omega_{A_{2u}} = \sqrt{\varepsilon_c/\varepsilon_a} = 0.663325$.
   - **Out-of-plane TO mode** ($Z$: $A_{2u}$ hard; $X/Y$: $E_u$ soft): linear scaling gives **`-33.7%`**, while undamped $\lambda \propto \omega_{\rm TO}^{-2}$ gives **`-99.4%`** (**favoring $X/Y$**).
   - **In-plane TO average** ($Z$: two $E_u$; $X/Y$: one $E_u$ + one $A_{2u}$): linear scaling gives **`+25.4%`**, while undamped $\lambda \propto \omega_{\rm TO}^{-2}$ gives **`+885%`** (**favoring $Z$**).
   - Both undamped single-TO $\omega_{\rm TO}^{-2}$ estimates vastly exceed Noad et al.'s observed $9\text{--}19\%$ variation, ruling out unmoderated single-TO $\omega_{\rm TO}^{-2}$ anisotropy.
4. **Sharp conclusion about domain interiors:** Correcting $\varepsilon_\perp$ reverses our prior Fang–Howard and out-of-plane $\mu^*$ conclusions: **out-of-plane** electrostatic screening and TO softening favor **$X/Y$ (`a-c`)** domains, **in-plane** screening and TO softening favor **$Z$ (`a-a`)** domains, and tighter vertical confinement in **$Z$** domains shifts $n_{\rm 3D}^{\rm eff}$ upward by $31.5\%$ (sign-changing across the dome peak). Identifying whether the bright patches in Noad et al. (2016) are $Z$ or $X/Y$ domains directly distinguishes these mechanisms.

### 5.2 Supporting Equation Audit: `arXiv:1912.01509v2` Eqs. (5)–(6)

- **Eq. (5) (p. 7) mixed-unit audit:** `gamma_n = 1.16e-17 cm` uses wavenumber-squared units ($\text{cm}^{-2}/\text{cm}^{-3}$): converting via $(8.06554\text{ cm}^{-1}/\text{meV})^2$ yields $\omega_{T,1} = 4.3395\text{ meV} < \omega_{L,1} = 21.3\text{ meV}$ at $n = 10^{20}\text{ cm}^{-3}$, whereas treating it naively as $\text{meV}^2\text{cm}^3$ yields $34.0735\text{ meV} > \omega_{L,1}$ (violating LST).
- **Eq. (6) (p. 8) $t_{2g}$ audit:** Using Table I ($\xi = 19.3\text{ meV}$, $\Delta = -2.2\text{ meV}$), exact $\mathbf{k}=0$ eigenvalues are $(-11.8500, -7.8071, +19.6571)\text{ meV}$, giving splittings of $4.0429$ and $31.5071\text{ meV}$ ($4.51\text{ meV}$ above the approximate $27\text{ meV}$ DFT upper splitting quoted in Sec. II.B).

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
| $90^\circ$ HH $P_\parallel(4\text{ K}, n=0)$ | `0.8932 uC/cm^2` | unscreened | Schiaffino–Stengel scale |
| $90^\circ$ HH $P_\perp(4\text{ K}, n=0 \to 10^{20}\text{ cm}^{-3})$ | `0.0155 -> 0.4511 uC/cm^2` | $29.0\times$ TF restoration | `max_wall_residual = 3.80e-3` |
| $90^\circ$ HH polar softening $1-\lambda_0/\alpha_{\rm bulk}$ ($4\text{ K}$) | `28.56%` (narrow) / `67.66%` (thick) | $2.37\times$ deeper thick wall | $T_C^{\rm wall}=0$ (proper $P^2$ alone) |
| Volcano static-FE crossover $\delta\alpha_{\rm FE}^{\rm crit}$ | `2.4068` | sign flip in `[2.40, 2.55]` | enhancement $\to$ suppression |
| Single edge dislocation softened area ($0 < r_{\min} \le 0.5$) | `2.1022e6 a_0^2` | $1/r$ decay | `r_min(200 nm) = 0.4685` |
| Converged 401-dipole wall softened area / period ($2h=64a_0$) | `1.1440e3 a_0^2` | $w_{\rm eff}=17.875 a_0$ | `r_min(200 nm) = 0.9894` |
| Truncated 17-dipole patch softened area / period (diag.) | `1.3010e4 a_0^2` | $11.4\times$ truncation bias | `r_min(200 nm) = 0.5356` |
| LST $\omega_{E_u}/\omega_{A_{2u}}$ | `0.66332496` | `0.66332496` | exact match |
| Fang–Howard $z_0^Z/z_0^{XY} = (\varepsilon_c/\varepsilon_a)^{1/3}$ | `0.76059049` | `0.76059049` | corrected ($\varepsilon_\perp^Z=\varepsilon_c, \varepsilon_\perp^{XY}=\varepsilon_a$) |
| Fang–Howard $n_{\rm 3D}^{\mathrm{eff},Z}/n_{\rm 3D}^{\mathrm{eff},XY}$ | `1.31476795` | `1.31476795` | $+31.5\%$ denser in $Z$ |
| Static $\mu^*(\varepsilon_\perp)$ shift ($n=10^{20}\text{ cm}^{-3}$) | `-38.42%` | negative (favors $X/Y$) | `-13.7%` to `-38.4%` ($10^{17}\text{--}10^{20}$) |
| Static $\mu^*(\varepsilon_\parallel)$ shift ($n=10^{20}\text{ cm}^{-3}$) | `+21.69%` / `+16.29%` | geom. / arith. (favors $Z$) | `+4.8%` to `+21.7%` ($10^{17}\text{--}10^{20}$) |
| SQUID $8\text{ nm}$ wall vs. $20\,\mu\text{m}$ domain peak ratio | `2.127690e-3` | `2.127690e-3` | `< 0.003` certified |
| SQUID apparent FWHM ($20\,\mu\text{m}$ domain vs. $8\text{ nm}$ wall) | `20.0000` vs. `3.5200 um` | PSF `sigma=1.5 um` | resolution-broadened wall |

---

## 8. Reconciliation of Experimental Studies & Open Conditions

| Study | Geometry / Probe | Observed $T_c$ effect | Role / regime in unified model |
| --- | --- | --- | --- |
| Lin et al. (2014) `1409.2423` | Bulk Nb-STO, transport | $R=0$ above bulk $T_c$ | Percolative 1D twin-wall filament |
| Noad et al. (2016) `1605.08418` | $\delta$-doped Nb-STO, SQUID | $\gtrsim 10\%$ higher in $[100]/[010]$ patches | Background orientation argument (Fig. 9); tests $\varepsilon_\perp$ (favors $X/Y$, narrower $z_0^Z$) vs. $\varepsilon_\parallel$ (favors $Z$) |
| Wissberg & Kalisky (2017) `1704.07585` | External SC film on STO, SQUID | $0.05\text{--}2.86\%$ modulation, also $>T_c$ | Substrate-imprinted strain/normal-$R$ modulation |
| Pai et al. (2018) `1707.01468` | LAO/STO c-AFM nanowires | Width-independent $I_c\approx 10\text{ nA}$, $T_c\approx 250\text{--}300\text{ mK}$ | Quasi-1D twin-wall channel ($\sim 50\text{--}100\text{ nm}$) |
| Noad et al. (2019) `1805.08549` | LAO/STO, SQUID (Samples A vs. B) | Thin polar-catastrophe A more sensitive to narrow features | Thin-2DEG electrostatic susceptibility to polar walls |
| Herrera et al. (2019) `1808.03739` | Uniaxially strained Nb-STO | Strong $T_c$ rise under tension ($\sim 0.8\text{ K}$ onset); drop under compression | Long-range strain softening of TO mode |
| Russell et al. (2019) `1909.04782` | Compressively strained STO film | Out-of-plane $P_z$ onset ($92.4, 39.1\text{ K}$) tied to $\rho(T)$ anomaly | Static FE order + strain-tuned polar transition |
| Hameed et al. (2022) `2005.00514` | Plastically deformed STO | $\sim 2\times$ $T_c$ boost near dislocations | $r_{\min}$ field reproduced (exponential wall decay vs. $1/r$ single dislocation); quantitative $\Delta T_c/T_c$ not derived (former `+24.3%` claim withdrawn) |

**Remaining open problems (why this is strictly a partial result):** (1) Direct nanoscale imaging of $T_c(\mathbf{r})$ simultaneously with local polarization $P(\mathbf{r})$, strain $\varepsilon(\mathbf{r})$, domain orientation ($Z$ vs. $X/Y$), and carrier density $n(\mathbf{r})$ at $<10\text{ nm}$ resolution; (2) discriminating microscopic single-TO, two-TO/Rashba, LO, plasmon, and local-defect pairing glues quantitatively (including deriving $\Delta T_c(r_{\min})$ near a ferroelectric QCP); (3) measuring the exact superconducting coherence length inside quasi-1D twin-wall channels versus bulk $\delta$-doped layers; (4) mapping exact domain-wall free-carrier segregation and oxygen-vacancy pinning energies.
