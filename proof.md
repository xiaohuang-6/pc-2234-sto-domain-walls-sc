# Coupled AFD-Strain-Polar-Carrier-Superconductivity Theory of Tetragonal Domains and Twin Walls in Doped SrTiO3

**Problem:** [PC-2234](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2234) (*Role of antiferrodistortive tetragonal domains and domain walls in enhancing superconductivity in SrTiO3*)  
**Scope:** Strictly **partial result**. This document establishes exact symmetry selection rules, a certified Landau-Ginzburg-Devonshire (LGD) parameter audit, closed-form Poeschl-Teller and Buzdin-Khlyustikov bounds on twin-wall vs. domain-interior $T_c$ enhancement, Thomas-Fermi electrostatic screening limits, a quantitative comparison of bulk domain-interior anisotropy mechanisms, a scanning-SQUID Pearl-limit PSF contrast bound, and a dislocation-wall comparison. It does **not** settle the microscopic pairing glue in bulk $\mathrm{SrTiO}_3$ or provide atomic-resolution simultaneous maps of local $T_c$, polarization, and strain.

---

## 1. Unified Physical Answer to PC-2234

Doped $\mathrm{SrTiO}_3$ undergoes a cubic-to-tetragonal antiferrodistortive (AFD) phase transition ($Pm\bar{3}m \to I4/mcm$) at $T_S \approx 105\text{ K}$, forming three ferroelastic domain variants ($X, Y, Z$) with elongated $c$-axes along $[100], [010], [001]$. Literature claims appear conflicting only because different experimental probes, geometries, and defect types select **distinct regimes** of the same coupled free-energy functional:

1. **Domain-interior enhancement** dominates when the domain width satisfies $L_d \gg \xi_{\rm GL}$ ($\xi_{\rm GL} \approx 100\text{ nm}$; experimental domains are $L_d \sim 10\text{--}100\,\mu\text{m}$), in quasi-2D geometries with a broken out-of-plane direction ($\delta$-doped STO, thin films), and is observed by area-sensitive diamagnetic imaging (scanning SQUID). It requires **zero coherence-length dilution** ($\Delta T_c^{\rm int}/T_c^{\rm bulk} = \delta\alpha_{\rm int}$) and obeys the exact $[100]/[010]$-only boundary selection rule (Theorem 1).
2. **Isolated bare AFD twin-wall enhancement** suffers severe **coherence-length dilution** $(\xi_W / \xi_{\rm GL})^2$ because the bare wall half-width $\xi_W \approx 0.97\text{--}3.75\text{ nm}$ is $27\text{--}100\times$ smaller than $\xi_{\rm GL} \approx 100\text{ nm}$ (Theorem 3). Reaching $\Delta T_c^{\rm wall}/T_c^{\rm bulk} \ge 10\%$ at a single wall requires integrated pairing strength $\Gamma_{\rm eff} = \int \delta\alpha_{\rm loc}(s)\,ds \gtrsim 63.25\text{ nm}$ in the Buzdin thin-wall bound ($\approx 70.2\text{ nm}$ exact Poeschl-Teller at $\delta\alpha_0 = 1$). Bare atomic twin walls can still trigger **zero-resistance onset** $T_c^{R=0} > T_c^{\rm bulk}$ in percolative transport (Lin et al. 2014; Pai et al. 2018) even when $\Delta T_c^{\rm wall}/T_c^{\rm bulk}$ is modest, while remaining invisible to a $3\,\mu\text{m}$ scanning-SQUID pickup loop (contrast $< 0.003$; Theorem 5).
3. **Extended strain / polar-criticality enhancement** (e.g., dislocation walls in plastically deformed STO, Hameed et al. 2022, or jammed/strained multi-domain crystals, Herrera et al. 2019) overcomes the $(\xi_W/\xi_{\rm GL})^2$ penalty through long-range $1/r$ elastic strain fields ($\sim 10^6 a^2$ softened zones around edge dislocations), whereas **static ferroelectric order** at an over-critical wall or dislocation core hardens local polar fluctuations and suppresses $T_c$ at the center, yielding a **volcano (double-peak)** profile flanked by QCP-softened lobes (Theorem 3 + Module 3).

---

## 2. Theorem 1 — Exact Sapriel Compatibility & Orientation Selection Rules

For the $Pm\bar{3}m \to I4/mcm$ transition with spontaneous tetragonal distortion $e = (2/3)(c/a - 1) > 0$, the trace-free spontaneous strain tensors of the three domain variants are
$$\boldsymbol{\varepsilon}_X = \mathrm{diag}(e, -e/2, -e/2), \qquad \boldsymbol{\varepsilon}_Y = \mathrm{diag}(-e/2, e, -e/2), \qquad \boldsymbol{\varepsilon}_Z = \mathrm{diag}(-e/2, -e/2, e).$$
By Sapriel's mechanical compatibility condition $\mathbf{x}^\top (\boldsymbol{\varepsilon}_i - \boldsymbol{\varepsilon}_j)\mathbf{x} = 0$:
$$\mathbf{x}^\top(\boldsymbol{\varepsilon}_Z - \boldsymbol{\varepsilon}_X)\mathbf{x} = \frac{3}{2}e(z-x)(z+x) = 0,$$
$$\mathbf{x}^\top(\boldsymbol{\varepsilon}_Z - \boldsymbol{\varepsilon}_Y)\mathbf{x} = \frac{3}{2}e(z-y)(z+y) = 0,$$
$$\mathbf{x}^\top(\boldsymbol{\varepsilon}_X - \boldsymbol{\varepsilon}_Y)\mathbf{x} = \frac{3}{2}e(x-y)(x+y) = 0.$$
All three polynomial residuals vanish identically in SymPy (`data/analytic_certs.json`).

**Corollaries verified in outward-rounded Arb (80 dps):**
- **$(001)$ surface intersection:** $Z$--$X$ and $Z$--$Y$ walls intersect $(001)$ along $[010]$ and $[100]$ ($0^\circ / 90^\circ$), inclined at $45^\circ$ to $(001)$. $X$--$Y$ walls intersect $(001)$ along $[110]$ and $[1\bar{1}0]$ ($\pm 45^\circ$, vertical to $(001)$).
- **$(110)$ cross-section angles:** In the orthonormal basis $\hat{\mathbf{u}} = (1,-1,0)/\sqrt{2}$, $\hat{\mathbf{v}} = (0,0,1)$ of the $(1\bar{1}0)$ plane, the plane $z - x = 0$ satisfies $v = u/\sqrt{2}$, yielding exact trace angles $\arctan(\sqrt{2}) = 54.7356^\circ$ (supplement $125.2644^\circ$) and complement $35.2644^\circ$ (supplement $144.7356^\circ$), matching the rounded $55^\circ/125^\circ$ and $35^\circ/145^\circ$ labels in `arXiv:2601.13654v1` Fig. 3a (p. 6).
- **Selection rule:** Any mechanism driven by bulk tetragonal anisotropy ($\varepsilon_a \ne \varepsilon_c$) separates $Z$ ($c\perp(001)$) from $X/Y$ ($c\parallel(001)$) domains and therefore produces borders strictly along $[100]/[010]$—never along $\pm 45^\circ$. Conversely, twin-wall-core mechanisms act at all three wall families ($0^\circ, 90^\circ, \pm 45^\circ$). This directly explains why Noad et al. (2016) overwhelmingly observed $[100]/[010]$-oriented wide rectangles alongside only a single $-45^\circ$ feature (Fig. 10).

---

## 3. Theorem 2 — LGD Parameter Audit, Exact Poeschl-Teller Soft-Mode Spectrum, and Thomas-Fermi Screening

### 3.1 SymPy & Arb Audit of Morozovska et al. (2012) Table 1 (`arXiv:1108.0019`, p. 11)

Using the printed stiffnesses $(c_{11}, c_{12}, c_{44}) = (3.36, 1.07, 1.27)\times 10^{11}\text{ J/m}^3$, electrostrictive stress coefficients $(q_{11}, q_{12}, q_{44}) = (1.251, -0.108, 0.243)\times 10^{10}\text{ m/F}$, rotostrictive stress coefficients $(r_{11}, r_{12}, r_{44}) = (1.3, -2.5, -2.3)\times 10^{30}\text{ J/m}^5$, and clamped coefficients from Table 1, exact symbolic minimization of the elastic energy $\frac{1}{2}c_{ijkl}e_{ij}e_{kl} - (q_{ijkl}P_k P_l + r_{ijkl}\Phi_k\Phi_l)e_{ij}$ yields:

1. **Exact matches:** Compliance $s_{ij} = (3.5173, -0.8495, 7.8740)\times 10^{-12}\text{ m}^3/\text{J}$ (printed: $3.52, -0.85, 7.87$); rotostriction $R_{ij} = s\,r = (0.8820, -0.7774, -1.8110)\times 10^{19}\text{ m}^{-2}$ (printed: $0.882, -0.777, -1.811$); biquadratic $\eta_{ij}^\sigma = (-2.0947, -0.8488, 5.8599)\times 10^{29}\text{ (F m)}^{-1}$ (printed: $-2.095, -0.849, 5.860$); diagonal quartics $a_{11}^\sigma = 0.8198\times 10^9$ (printed: $0.820$) and $b_{11}^\sigma = 0.9333\times 10^{50}$ (printed: $0.93$).
2. **Discrepancy 1 ($Q_{ij}$ vs. $s\,q_{ij}$):** Computing $Q_{ij} = s\,q$ from Table 1's own $q_{ij}$ and $s_{ij}$ gives $(0.04584, -0.01351, 0.01913)\text{ m}^4/\text{C}^2$, deviating from the printed $(0.051, -0.016, 0.020)$ by $-10.1\%$, $-15.6\%$, and $-4.3\%$, respectively (reflecting mixed literature inputs from Refs. [20] and [43] of `1108.0019`).
3. **Discrepancy 2 ($a_{12}^\sigma, b_{12}^\sigma$ quartic convention):** Table 1's printed $a_{12}^\sigma = 1.396$ and $b_{12}^\sigma = 3.88$ match $u + 1\,\delta_{12}$ ($1.3957, 3.8790$) rather than $u + 2\,\delta_{12}$ ($1.5763, 3.7979$), fixing the asymmetric quartic normalization $\frac{1}{4}a_{11}\sum P_i^4 + a_{12}\sum_{i<j}P_i^2 P_j^2$ (and likewise for $b_{ij}$).
4. **Discrepancy 3 ($\beta_T / b_{11}^\sigma$ factor-of-10 mismatch):** Table 1 prints $\beta_T = 9.1\times 10^{26}\text{ J/(m}^5\text{K)}$ and $b_{11}^\sigma = 0.93\times 10^{50}\text{ J/m}^7$ with $T_S = 105\text{ K}$ and $T_q^\Phi = 145\text{ K}$. At $T \to 0$, $\Phi_0 = \sqrt{\beta_T(T_S - T_q^\Phi/2)/b_{11}^\sigma} = 17.833\text{ pm}$ ($\approx 5.23^\circ$ tilt), giving $c/a - 1 = (R_{11}-R_{12})\Phi_0^2 = 5.276\times 10^{-3}$—**$10\times$ larger** than experimental $\mathrm{SrTiO}_3$ ($c/a - 1 \approx 5.6\times 10^{-4}$). Scaling $\beta_T^{\rm cal} = 9.1\times 10^{25}\text{ J/(m}^5\text{K)}$ (with $b_{11}^\sigma = 0.93\times 10^{50}$) yields $\Phi_0 = 5.639\text{ pm}$, $c/a - 1 = 5.276\times 10^{-4}$, and Tagantsev/Morozovska wall half-width $\xi_{11} = \sqrt{v_{11}/(\beta_T^{\rm cal}\Delta T)} = 0.973\text{ nm}$. We also evaluate the first-principles thick-wall regime $2\xi_W = 7.5\text{ nm}$ ($\xi_W = 3.75\text{ nm}$) from Schiaffino & Stengel (2017, `arXiv:1803.11082`, p. 4).

### 3.2 Exact Poeschl-Teller Polar Soft-Mode Theorem

Across a 1D twin-wall profile $\Phi_r(s) = \Phi_s^{\rm wall}\tanh(s/\xi_W)$, the linearized soft-mode stiffness takes the Poeschl-Teller form
$$\bigl[-g_{\rm eff}\partial_s^2 + \alpha_{\rm bulk}(T) - V_0\,\mathrm{sech}^2(s/\xi_W)\bigr]\psi(s) = \lambda\,\psi(s).$$
Setting $s_{\rm PT} = \frac{1}{2}(-1 + \sqrt{1 + 4V_0\xi_W^2/g_{\rm eff}})$ and $\psi_0(s) = \mathrm{sech}^{s_{\rm PT}}(s/\xi_W)$, exact symbolic differentiation verifies the residual vanishes identically (`poschl_teller_ode_residual = 0`), with unique ground-state eigenvalue
$$\lambda_0 = \alpha_{\rm bulk}(T) - \frac{g_{\rm eff}}{\xi_W^2}s_{\rm PT}^2.$$
Because $s_{\rm PT}^2 / \xi_W^2$ increases monotonically with $\xi_W$ at fixed $V_0$ (approaching $V_0/g_{\rm eff}$ as $\xi_W \to \infty$), thicker walls (Schiaffino & Stengel, $2\xi_W \approx 7\text{--}8\text{ nm}$) soften the localized polar mode **far more strongly** than narrow walls ($2\xi_W \approx 2\text{ nm}$), raising $T_C^{\rm wall}$.

### 3.3 Exact Thomas-Fermi Depolarization Screening

For the normal polarization component $P_\perp(s)$, coupled Gauss and Thomas-Fermi equations give $\varphi'' - \kappa_{\rm TF}^2\varphi = (\varepsilon_0\varepsilon_b)^{-1}P_\perp'$, with $E_{\rm dep} = -\varphi'$. In Fourier space (verified identically by SymPy, `thomas_fermi_fourier_residual = 0`):
$$E_{\rm dep}(k) = -\frac{1}{\varepsilon_0\varepsilon_b}\frac{k^2}{k^2 + \kappa_{\rm TF}^2}P_\perp(k).$$
Thus in the insulating limit ($\kappa_{\rm TF}\to 0$), $E_{\rm dep} = -P_\perp/(\varepsilon_0\varepsilon_b)$ suppresses $P_\perp$ by $\sim 10^3\times$ while leaving the tangential component $P_\parallel$ (present at $90^\circ$ hard/HH walls) **unscreened**. Metallic doping ($\kappa_{\rm TF}\xi_W \gg 1$) screens out the depolarization field for $P_\perp$ even while hardening the bulk soft mode via Eq. (5) of `1912.01509v2`.

---

## 4. Theorem 3 — SC-GL Coherence-Length Dilution, Volcano Crossover, and Exact Thresholds

Consider the 1D linearized superconducting Ginzburg-Landau equation around a twin wall or domain interior:
$$\bigl[-\xi_{\rm GL}^2\partial_s^2 - \delta\alpha_{\rm loc}(s)\bigr]\Delta(s) = -\frac{\Delta T_c}{T_c^{\rm bulk}}\Delta(s).$$

1. **Exact Poeschl-Teller wall bound:** For $\delta\alpha_{\rm loc}(s) = \delta\alpha_0\,\mathrm{sech}^2(s/\xi_W)$,
   $$\frac{\Delta T_c^{\rm wall}}{T_c^{\rm bulk}} = \frac{\xi_{\rm GL}^2}{\xi_W^2}\left[\frac{-1 + \sqrt{1 + 4\delta\alpha_0\xi_W^2/\xi_{\rm GL}^2}}{2}\right]^2 \xrightarrow{\xi_W \ll \xi_{\rm GL}} \left(\frac{\Gamma_{\rm eff}}{2\xi_{\rm GL}}\right)^2, \quad \Gamma_{\rm eff} = 2\delta\alpha_0\xi_W.$$
   Exact inversion for target shift $t = \Delta T_c/T_c^{\rm bulk}$ with $\delta\alpha_0 > t$ gives (SymPy residual `0`):
   $$\xi_W = \frac{\xi_{\rm GL}\sqrt{t}}{\delta\alpha_0 - t}.$$
   With $\xi_{\rm GL} = 100\text{ nm}$ (Noad 2016; Gastiasoro 2020) and $\delta\alpha_0 = 1$ (a 100% doubling of the local pairing parameter inside the wall), outward-rounded Arb encloses $\Delta T_c/T_c^{\rm bulk} < 0.01$ strictly for both $2\xi_W = 2\text{ nm}$ and $2\xi_W = 8\text{ nm}$ (`strictly_below_1pct_2nm = true`, `strictly_below_1pct_8nm = true`). Achieving $\Delta T_c/T_c^{\rm bulk} = 10\%$ requires $\Gamma_{\rm eff} \ge 2\sqrt{0.10}\,\xi_{\rm GL} \approx 63.246\text{ nm}$ in the Buzdin thin-wall limit (and $\Gamma_{\rm eff} \approx 70.27\text{ nm}$ / $2\xi_W \approx 70.27\text{ nm}$ exactly at $\delta\alpha_0 = 1$).
2. **Domain-interior plateau:** For a flat domain of width $L_d$ with $\delta\alpha_{\rm loc}(s) = \delta\alpha_{\rm int}\mathbf{1}_{|s|<L_d/2}$, the exact even bound state satisfies $k\tan(kL_d/2) = \kappa$ with $k = \sqrt{\delta\alpha_{\rm int}-t}/\xi_{\rm GL}$ and $\kappa = \sqrt{t}/\xi_{\rm GL}$. Reaching $95\%$ of the plateau ($\delta\alpha_{\rm int}=0.10$, $t=0.095$) requires $L_d/\xi_{\rm GL} = \frac{2}{k\xi_{\rm GL}}\arctan(\kappa/k) \approx 38.05$ (i.e., $L_d \approx 3.81\,\mu\text{m}$ for $\xi_{\rm GL}=100\text{ nm}$), still comfortably satisfied by experimental $10\text{--}100\,\mu\text{m}$ tetragonal domains.
3. **Volcano (static-FE suppression) crossover:** When a twin wall or dislocation core becomes statically ferroelectric ($P_0 \ne 0$), the polar fluctuation mode hardens and suppresses pairing inside radius $r_{\rm FE}$, while flanking regions retain $r_{\rm min}\to 0^+$. Modeling $\delta\alpha(s) = \delta\alpha_{\rm QCP}\,\mathrm{sech}^2((|s|-s_0)/r_c) - \delta\alpha_{\rm FE}\,\mathrm{sech}^2(s/r_{\rm FE})$ yields a monotonic crossover from wall enhancement to net wall suppression above critical $\delta\alpha_{\rm FE}^{\rm crit}$ (`sim_summary.json`).

---

## 5. Theorem 4 — Bulk Domain-Interior Anisotropy Mechanisms & `1912.01509v2` Eq. (5) Unit Audit

Comparing $Z$ domains ($\varepsilon_\perp = \varepsilon_a \approx 25{,}000$) against $X/Y$ domains ($\varepsilon_\perp = \sqrt{\varepsilon_a\varepsilon_c} \approx 16{,}583$ or $(\varepsilon_a+\varepsilon_c)/2 = 18{,}000$; Sakudo & Unoki 1971 cited in `arXiv:1605.08418v2` p. 6):

1. **Lyddane-Sachs-Teller soft-TO splitting:** From `1912.01509v2` Eq. (4), $\omega_{E_u}/\omega_{A_{2u}} = \sqrt{\varepsilon_c/\varepsilon_a} \approx 0.6633$, directly providing an $O(1)$ anisotropy in soft-mode pairing (in contrast to the lattice-constant anisotropy $|c-a|/a \approx 5.6\times 10^{-4}$).
2. **Fang-Howard 2D confinement:** Minimizing $E(b) = \hbar^2 b^2/(8m^*) + 3e^2 n/(4\varepsilon_0\varepsilon_\perp b)$ gives exact scaling $z_0 \propto \varepsilon_\perp^{1/3}$ (SymPy exponent `1/3`), yielding $z_0^Z/z_0^{XY} = 1.1466$ (geometric mean) or $1.1157$ (arithmetic mean)—an $11.6\text{--}14.7\%$ modulation of quantum-well thickness and effective 3D density $n_{\rm 3D}^{\rm eff} \propto \varepsilon_\perp^{-1/3}$ whose sign reverses across the superconducting dome peak!
3. **Static Morel-Anderson $\mu^*$:** Evaluated numerically in Module 4 (`interior_mechanisms.csv`) using the exact $s$-wave RPA angular average $\mu = \frac{k_{\rm TF}^2}{8k_F^2}\ln(1 + 4k_F^2/k_{\rm TF}^2)$.
4. **Mixed-unit audit of `arXiv:1912.01509v2` Eq. (5) (p. 7):** $\omega_{T,1}^2 = \omega_0^2 + (c_T q)^2 + (\gamma_T T)^2 + (\gamma_E E)^2 + \gamma_n n$ quotes the first four terms in $\text{meV}^2$ while printing $\gamma_n \approx 1.16\times 10^{-17}\text{ cm}$ (spectroscopic wavenumber-squared units $\text{cm}^{-2}/\text{cm}^{-3}$). Treated naively as $\text{meV}^2\text{cm}^3$, at $n=10^{20}\text{ cm}^{-3}$ it yields $\omega_{T,1} = 34.07\text{ meV} > \omega_{L,1} = 21.3\text{ meV}$ (breaking LST). Converting via $(8.06554\text{ cm}^{-1}/\text{meV})^2$ yields $\omega_{T,1} = 4.34\text{ meV} < \omega_{L,1}$, explaining why doping suppresses $\varepsilon_0(n)$ and weakens twin-wall polar criticality at high $n$.
5. **SymPy check of `arXiv:1912.01509v2` Eq. (6) (p. 8):** Using Table I ($\xi = 19.3\text{ meV}$, $\Delta = -2.2\text{ meV}$), the $\mathbf{k}=0$ $t_{2g}$ eigenvalues are $(-11.8500, -7.8071, +19.6571)\text{ meV}$, giving exact splittings of $4.0429\text{ meV}$ and $31.5071\text{ meV}$ ($4.51\text{ meV}$ above the approximate $27\text{ meV}$ DFT splitting quoted in Sec. II.B).

---

## 6. Theorem 5 — Percolative Transport vs. Scanning-SQUID Pearl-Limit Detectability

Convolving a uniform top-hat region of width $w$ with a Gaussian-regularized pickup-loop PSF ($\sigma_{\rm PSF} = 1.5\,\mu\text{m}$, matching the $3\,\mu\text{m}$ SQUID loop diameter in Noad et al. 2016 Appendix D) gives peak signal $\mathrm{erf}(w/(2\sqrt{2}\sigma_{\rm PSF}))$. For an $8\text{ nm}$ twin wall vs. a $20\,\mu\text{m}$ domain interior of equal intrinsic amplitude, outward-rounded Arb certifies peak contrast ratio $0.00213 < 0.003$. Hence scanning SQUID naturally resolves micron-wide domain interiors, whereas percolative 1D transport (Lin et al. 2014; Pai et al. 2018) detects narrow spanning filaments with filling fraction $f_{\rm wall} \sim 2\xi_W/L_d \ll 1$.

---

## 7. Numerical Cross-Checks (ISO C++17 Engine)

All numerical values generated by `src/pc2234_solver.cpp` (`-O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, 80-bit `long double`, deterministic `8/8` byte-identical double-run) and cross-checked against closed-form theorems (`python-flint 0.9.0` Arb, 80 dps) are recorded verbatim in `data/sim_summary.json` and `check_output.txt`:

| Quantity | C++17 numerical | Analytic / Arb (80 dps) | Rel. error / note |
| --- | --- | --- | --- |
| Bare $2\text{ nm}$ wall $\Delta T_c/T_c$ ($\delta\alpha_0=1, \xi_{\rm GL}=100\text{ nm}$) | `9.99801289e-5` | `9.99800050e-5` | `1.24e-6` |
| Bare $8\text{ nm}$ wall $\Delta T_c/T_c$ ($\delta\alpha_0=1, \xi_{\rm GL}=100\text{ nm}$) | `1.59490235e-3` | `1.59490039e-3` | `1.23e-6` |
| Max SC-GL Poeschl-Teller rel. error (all 144 grid pts) | `5.408835e-6` | exact PT | monotonic bisection tail BC |
| Max polar Hessian Poeschl-Teller rel. error (108 pts) | `3.280213e-4` | exact PT | `N=1201` grid |
| $95\%$ domain-interior plateau $L_d/\xi_{\rm GL}$ ($\delta\alpha_{\rm int}=0.10$) | `40.000` (grid) | `38.0503` (exact root) | bracketed `[30, 40]` |
| $90^\circ$ HH $P_\parallel(4\text{ K}, n=0)$ | `0.8932 uC/cm^2` | unscreened | Schiaffino-Stengel scale |
| $90^\circ$ HH $P_\perp(4\text{ K}, n=0 \to 10^{20}\text{ cm}^{-3})$ | `0.0155 -> 0.4511 uC/cm^2` | $29.0\times$ TF restoration | `max_wall_residual = 3.80e-3` |
| $90^\circ$ HH polar softening $1-\lambda_0/\alpha_{\rm bulk}$ ($4\text{ K}$) | `28.56%` (narrow) / `67.66%` (thick) | $2.37\times$ deeper thick wall | $T_C^{\rm wall}=0$ (proper $P^2$ alone) |
| Edge-dislocation softened area ($0 < r_{\min} \le 0.5$) | `2.102e6 a^2` | Hameed `~1e6 a^2` | Methods Eqs. (1)-(3) |
| Dislocation-wall patch SC-GL $\Delta T_c/T_c$ ($h=32a_0$) | `+0.2431` (`+24.3%`) | $\Gamma_{\rm eff}=349.9\text{ nm}$ | $152\times$ bare $8\text{ nm}$ wall |
| Volcano static-FE crossover $\delta\alpha_{\rm FE}^{\rm crit}$ | `2.4068` | sign flip in `[2.40, 2.55]` | enhancement $\to$ suppression |
| LST $\omega_{E_u}/\omega_{A_{2u}}$ | `0.66332496` | `0.66332496` | exact match |
| Fang-Howard $z_0^Z/z_0^{XY}$ (geom. mean) | `1.14663331` | `1.14663331` | `1.1157` (arith. mean) |
| SQUID $8\text{ nm}$ wall vs. $20\,\mu\text{m}$ domain peak ratio | `2.127690e-3` | `2.127690e-3` | `< 0.003` certified |
| SQUID apparent FWHM ($20\,\mu\text{m}$ domain vs. $8\text{ nm}$ wall) | `20.0000` vs. `3.5200 um` | PSF `sigma=1.5 um` | resolution-broadened wall |

_(Note: `dislocation_vs_twin_wall.csv` evaluates a 17-dipole patch at transverse cut $y = 0.25 h$ off the exact $y=0$ dipole cancellation plane; `single_edge_dislocation` reaches $\Delta T_c/T_c = +24.4\%$ via its outer $1/r$ softened wings despite negative core $\Gamma_{\rm eff} = -242.5\text{ nm}$ — a classic halo/volcano bound state. Static Morel-Anderson $\mu^*$ gives $+6.1\%\text{ to }+19.6\%$ across $n=10^{17}\text{--}10^{20}\text{ cm}^{-3}$, and linear LST scaling gives $+25.4\%$ while naive $\lambda \propto \omega_{\rm TO}^{-2}$ yields $+885\%$, ruling out undamped single-TO $\omega_{\rm TO}^{-2}$ anisotropy.)_

---

## 8. Reconciliation of Experimental Studies & Open Conditions

| Study | Geometry / Probe | Observed $T_c$ effect | Dominant regime in unified model |
| --- | --- | --- | --- |
| Lin et al. (2014) `1409.2423` | Bulk Nb-STO, transport | $R=0$ above bulk $T_c$ | Percolative 1D twin-wall filament |
| Noad et al. (2016) `1605.08418` | $\delta$-doped Nb-STO, SQUID | $\gtrsim 10\%$ higher in $[100]/[010]$ patches | Domain-interior $\varepsilon_a$ vs. $\varepsilon_c$ / LST + $z_0$ |
| Wissberg & Kalisky (2017) `1704.07585` | External SC film on STO, SQUID | $0.05\text{--}2.86\%$ modulation, also $>T_c$ | Substrate-imprinted strain/normal-$R$ modulation |
| Pai et al. (2018) `1707.01468` | LAO/STO c-AFM nanowires | Width-independent $I_c\approx 10\text{ nA}$, $T_c\approx 250\text{--}300\text{ mK}$ | Quasi-1D twin-wall channel ($\sim 50\text{--}100\text{ nm}$) |
| Noad et al. (2019) `1805.08549` | LAO/STO, SQUID (Samples A vs. B) | Thin polar-catastrophe A more sensitive to narrow features | Thin-2DEG electrostatic susceptibility to polar walls |
| Herrera et al. (2019) `1808.03739` | Uniaxially strained Nb-STO | Strong $T_c$ rise under tension ($\sim 0.8\text{ K}$ onset); drop under compression | Long-range strain softening of TO mode |
| Russell et al. (2019) `1909.04782` | Compressively strained STO film | Out-of-plane $P_z$ onset ($92.4, 39.1\text{ K}$) tied to $\rho(T)$ anomaly | Static FE order + strain-tuned polar transition |
| Hameed et al. (2022) `2005.00514` | Plastically deformed STO | $\sim 2\times$ $T_c$ boost near dislocation walls | Long-range $1/r$ strain ($\sim 10^6 a^2$ softened zone) |

**Remaining open problems (why this is strictly a partial result):** (1) Direct nanoscale imaging of $T_c(\mathbf{r})$ simultaneously with local polarization $P(\mathbf{r})$, strain $\varepsilon(\mathbf{r})$, and carrier density $n(\mathbf{r})$ at $<10\text{ nm}$ resolution; (2) discriminating microscopic single-TO, two-TO/Rashba, LO, plasmon, and local-defect pairing glues quantitatively; (3) measuring the exact superconducting coherence length inside quasi-1D twin-wall channels versus bulk $\delta$-doped layers; (4) mapping exact domain-wall free-carrier segregation and oxygen-vacancy pinning energies.
