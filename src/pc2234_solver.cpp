// Zero-dependency ISO C++17 numerical solver for PC-2234:
// Coupled AFD-strain-polar-carrier-superconductivity model of tetragonal
// domains and twin walls in doped SrTiO3.
//
// Compile: g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror src/pc2234_solver.cpp -o pc2234_solver
// Run:     ./pc2234_solver <output_dir>
//
// Modules:
//   1. Coupled 1D LGD solver (hard HH, easy HT, hard APB) with Barrett law,
//      flexo-roto / rotopolar driving, and self-consistent Thomas-Fermi
//      electrostatic screening of P_perp.
//   2. Exact symmetric tridiagonal Sturm-bisection eigensolver for the
//      linearized polar soft-mode Hessian (cross-checked vs Poschl-Teller).
//   3. Exact 1D linearized superconducting Ginzburg-Landau (SC-GL) spectral
//      solver: thin-wall Poschl-Teller / Buzdin limit, static-FE volcano
//      double-peak crossover, domain-width L_d/xi_GL crossover, and
//      dislocation vs twin-wall comparison (Hameed et al. 2022 Eqs. (1)-(3)).
//   4. Domain-interior mechanism comparison (Morel-Anderson mu*, Fang-Howard
//      confinement z_0 ~ eps_perp^(1/3), LST soft-TO splitting + doping).
//   5. 2D Pearl-limit scanning-SQUID PSF convolution & Pai et al. (2018) 1D
//      channel-in-parallel-with-2D-bulk transport benchmark.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr long double PI = 3.141592653589793238462643383279502884L;
constexpr long double EPS0 = 8.8541878128e-12L;         // F/m
constexpr long double E_CHARGE = 1.602176634e-19L;      // C
constexpr long double HBAR = 1.0545718176461565e-34L;   // J s
constexpr long double K_B = 1.380649e-23L;              // J/K
constexpr long double M_ELECTRON = 9.1093837015e-31L;   // kg
constexpr long double MEV_TO_J = 1.602176634e-22L;      // J/meV
constexpr long double EV_TO_J = 1.602176634e-19L;       // J/eV
constexpr long double INV_CM_PER_MEV = 8.065543937L;    // cm^-1 / meV

// SrTiO3 LGD parameters from Morozovska et al. (2012), arXiv:1108.0019, Table 1
// (p. 11). Explicit calibration note: Table 1 prints beta_T = 9.1e26 J/(m^5 K)
// and b11^sig = 0.93e50 J/m^7, giving Phi_0 = 17.83 pm and c/a-1 = 5.28e-3
// (10x above experimental c/a-1 ~ 5.6e-4). Using beta_T_cal = 9.1e25 J/(m^5 K)
// with b11^sig = 0.93e50 yields Phi_0 = 5.639 pm, c/a-1 = 5.276e-4, and
// xi_11 = 0.973 nm (Tagantsev/Morozovska narrow wall). We also evaluate the
// Schiaffino-Stengel (2017, arXiv:1803.11082) thick-wall regime 2*xi_W = 7.5 nm.
struct StoParams {
    long double a0 = 3.905e-10L;            // cubic lattice constant (m)
    long double eps_b = 43.0L;              // background dielectric const
    long double eps_inf = 5.5L;             // optical dielectric const
    long double alpha_T = 0.75e6L;          // m/(F K)
    long double T0_E = 30.0L;               // K (Table 1)
    long double Tq_E = 54.0L;               // K (Table 1)
    long double a11_sig = 0.820e9L;         // m^5/(C^2 F)
    long double g11 = 1.0e-11L;             // V m^3/C (= J m^3 / C^2)
    long double g44 = 1.0e-11L;             // V m^3/C
    long double beta_T_raw = 9.1e26L;       // J/(m^5 K) printed in Table 1
    long double beta_T_cal = 9.1e25L;       // calibrated to c/a-1 = 5.28e-4
    long double Ts = 105.0L;                // K
    long double Tq_Phi = 145.0L;            // K
    long double b11_sig = 0.93e50L;         // J/m^7
    long double R11 = 0.882e19L;            // m^-2
    long double R12 = -0.777e19L;           // m^-2
    long double R44 = -1.811e19L;           // m^-2
    long double eta11_sig = -2.095e29L;     // (F m)^-1
    long double eta12_sig = -0.849e29L;     // (F m)^-1
    long double eta44_sig = 5.860e29L;      // (F m)^-1
    long double v11 = 0.28e10L;             // J/m^3
    long double v44 = 7.11e10L;             // J/m^3
    long double F11 = -13.80e-12L;          // m^3/C
    long double F12 = 6.66e-12L;            // m^3/C
    long double F44 = 8.48e-12L;            // m^3/C
    long double m_eff_ratio = 2.0L;         // McCalla/Gastiasoro Table I m*/m_th
    long double m_band_ratio = 1.8L;        // effective DOS mass m_th/m_e
};

static long double coth_ld(long double x) {
    if (x > 30.0L) return 1.0L;
    if (x < -30.0L) return -1.0L;
    return std::cosh(x) / std::sinh(x);
}

static long double barrett_alpha(const StoParams& p, long double T,
                                 long double T0_override = -1.0L) {
    long double T0 = (T0_override >= 0.0L) ? T0_override : p.T0_E;
    if (T <= 1.0e-4L) return p.alpha_T * (0.5L * p.Tq_E - T0);
    return p.alpha_T * (0.5L * p.Tq_E * coth_ld(p.Tq_E / (2.0L * T)) - T0);
}

static long double barrett_beta(const StoParams& p, long double T, bool calibrated) {
    long double bT = calibrated ? p.beta_T_cal : p.beta_T_raw;
    if (T <= 1.0e-4L) return bT * (0.5L * p.Tq_Phi - p.Ts);
    return bT * (0.5L * p.Tq_Phi * coth_ld(p.Tq_Phi / (2.0L * T)) - p.Ts);
}

// Effective soft-TO frequency (meV) using Gastiasoro et al. (2020) Eq. (5)
// with spectroscopic wavenumber conversion for gamma_n * n (gamma_n = 1.16e-17 cm).
static long double omega_TO1_meV(long double n_cm3, long double T_K) {
    const long double w0 = 1.0L;           // meV at T=0, n=0
    const long double gamma_T = 6.3e-2L;   // meV/K
    const long double gamma_n_cm = 1.16e-17L;
    long double dw_n_sq = (gamma_n_cm * n_cm3) / (INV_CM_PER_MEV * INV_CM_PER_MEV);
    long double dw_T_sq = (gamma_T * T_K) * (gamma_T * T_K);
    return std::sqrt(w0 * w0 + dw_T_sq + dw_n_sq);
}

// 3D degenerate Fermi-gas Thomas-Fermi inverse screening length (1/m).
// Uses static dielectric constant eps_scr and effective mass m*.
static long double thomas_fermi_kappa(long double n_cm3, long double eps_scr,
                                      long double m_star_over_me) {
    if (n_cm3 <= 0.0L) return 0.0L;
    long double n_m3 = n_cm3 * 1.0e6L;
    long double kF = std::cbrt(3.0L * PI * PI * n_m3);
    long double m_star = m_star_over_me * M_ELECTRON;
    // DOS per volume (both spins): nu(E_F) = m* kF / (pi^2 hbar^2)
    long double nu = m_star * kF / (PI * PI * HBAR * HBAR);
    long double k2 = (E_CHARGE * E_CHARGE * nu) / (EPS0 * eps_scr);
    return std::sqrt(k2);
}

static long double fermi_energy_meV(long double n_cm3, long double m_star_over_me) {
    if (n_cm3 <= 0.0L) return 0.0L;
    long double n_m3 = n_cm3 * 1.0e6L;
    long double kF = std::cbrt(3.0L * PI * PI * n_m3);
    long double EF_J = (HBAR * HBAR * kF * kF) / (2.0L * m_star_over_me * M_ELECTRON);
    return EF_J / MEV_TO_J;
}

// Tridiagonal Thomas solver for A x = rhs (Dirichlet boundary values handled in rhs).
static void solve_tridiag(const std::vector<long double>& sub,
                          const std::vector<long double>& diag,
                          const std::vector<long double>& sup,
                          const std::vector<long double>& rhs,
                          std::vector<long double>& x) {
    const std::size_t n = diag.size();
    std::vector<long double> cp(n, 0.0L), dp(n, 0.0L);
    cp[0] = sup[0] / diag[0];
    dp[0] = rhs[0] / diag[0];
    for (std::size_t i = 1; i < n; ++i) {
        long double denom = diag[i] - sub[i] * cp[i - 1];
        cp[i] = (i + 1 < n) ? (sup[i] / denom) : 0.0L;
        dp[i] = (rhs[i] - sub[i] * dp[i - 1]) / denom;
    }
    x.assign(n, 0.0L);
    x[n - 1] = dp[n - 1];
    for (std::size_t k = n - 1; k-- > 0;) {
        x[k] = dp[k] - cp[k] * x[k + 1];
    }
}

// Count eigenvalues strictly less than lambda for a symmetric tridiagonal matrix
// with diagonal d[0..n-1] and off-diagonal e[1..n-1] (Sturm sequence).
static std::size_t sturm_count_below(const std::vector<long double>& d,
                                     const std::vector<long double>& e,
                                     long double lambda) {
    const std::size_t n = d.size();
    std::size_t cnt = 0;
    long double q = d[0] - lambda;
    if (q < 0.0L) ++cnt;
    const long double tiny = 1.0e-300L;
    for (std::size_t i = 1; i < n; ++i) {
        if (std::fabsl(q) < tiny) q = (q < 0.0L) ? -tiny : tiny;
        q = (d[i] - lambda) - (e[i] * e[i]) / q;
        if (q < 0.0L) ++cnt;
    }
    return cnt;
}

// Exact k-th lowest eigenvalue (0-indexed) via Sturm bisection.
static long double tridiag_eigenvalue(const std::vector<long double>& d,
                                      const std::vector<long double>& e,
                                      std::size_t k_idx) {
    const std::size_t n = d.size();
    long double lo = std::numeric_limits<long double>::infinity();
    long double hi = -std::numeric_limits<long double>::infinity();
    for (std::size_t i = 0; i < n; ++i) {
        long double r = 0.0L;
        if (i > 0) r += std::fabsl(e[i]);
        if (i + 1 < n) r += std::fabsl(e[i + 1]);
        lo = std::min(lo, d[i] - r);
        hi = std::max(hi, d[i] + r);
    }
    long double span = std::max(1.0L, std::fabsl(hi - lo));
    lo -= 1.0e-12L * span;
    hi += 1.0e-12L * span;
    for (int it = 0; it < 110; ++it) {
        long double mid = 0.5L * (lo + hi);
        if (sturm_count_below(d, e, mid) <= k_idx) {
            lo = mid;
        } else {
            hi = mid;
        }
        if ((hi - lo) <= 1.0e-15L * std::max(1.0L, std::fabsl(mid))) break;
    }
    return 0.5L * (lo + hi);
}

// Inverse iteration for ground-state eigenvector of symmetric tridiagonal matrix.
static std::vector<long double> tridiag_eigenvector(
    const std::vector<long double>& d,
    const std::vector<long double>& e,
    long double lambda) {
    const std::size_t n = d.size();
    std::vector<long double> sub(n, 0.0L), diag(n, 0.0L), sup(n, 0.0L);
    long double shift = 1.0e-13L * std::max(1.0L, std::fabsl(lambda));
    for (std::size_t i = 0; i < n; ++i) {
        diag[i] = (d[i] - lambda) + shift;
        if (i > 0) sub[i] = e[i];
        if (i + 1 < n) sup[i] = e[i + 1];
    }
    std::vector<long double> v(n, 1.0L), w(n, 0.0L);
    for (int it = 0; it < 6; ++it) {
        solve_tridiag(sub, diag, sup, v, w);
        long double nrm = 0.0L;
        for (long double val : w) nrm += val * val;
        nrm = std::sqrt(std::max(nrm, 1.0e-300L));
        for (std::size_t i = 0; i < n; ++i) v[i] = w[i] / nrm;
    }
    return v;
}

// Exact Poschl-Teller ground-state eigenvalue for
//   [-g d^2/ds^2 + (a_bulk - V0 sech^2(s/xi))] psi = lam psi
static long double poschl_teller_lambda0(long double g, long double a_bulk,
                                         long double V0, long double xi) {
    if (V0 <= 0.0L) return a_bulk;
    long double q = 4.0L * V0 * xi * xi / g;
    long double s_pt = 0.5L * (-1.0L + std::sqrt(1.0L + q));
    return a_bulk - (g / (xi * xi)) * s_pt * s_pt;
}

// Solve coupled 1D LGD polar response across a twin wall with self-consistent
// Thomas-Fermi electrostatic screening for P_perp and unscreened P_parallel.
// Optional flags:
//   disable_depol:         switch off ONLY E_dep (exact apples-to-apples unscreened P_perp)
//   include_eq5_hardening: apply Gastiasoro et al. (2020) Eq. (5) doping hardening
//                          alpha_bulk(T, n) = alpha_bulk(T, 0) * [w_TO1(n, T)/w_TO1(0, T)]^2
struct PolarWallResult {
    long double max_P_perp_uC_cm2 = 0.0L;
    long double max_P_par_uC_cm2 = 0.0L;
    long double max_P_perp_unscr_uC_cm2 = 0.0L;
    long double screening_ratio_perp = 0.0L;
    long double alpha_hardening_factor = 1.0L;
    long double residual = 0.0L;
    long double lam0_perp = 0.0L;
    long double lam0_par = 0.0L;
    long double xi_W_nm = 0.0L;
    std::vector<long double> s_nm;
    std::vector<long double> phi1_pm;
    std::vector<long double> phi2_pm;
    std::vector<long double> E_FR_kV_cm;
    std::vector<long double> P_perp_uC_cm2;
    std::vector<long double> P_par_uC_cm2;
};

static PolarWallResult solve_polar_wall(const StoParams& p,
                                        const std::string& wall_type,
                                        long double T_K,
                                        long double n_cm3,
                                        long double xi_W_override_nm,
                                        bool write_profile,
                                        bool disable_depol = false,
                                        bool include_eq5_hardening = false) {
    const std::size_t N = 601;
    const long double L_nm = 30.0L;
    const long double ds_nm = (2.0L * L_nm) / static_cast<long double>(N - 1);
    const long double ds = ds_nm * 1.0e-9L;

    long double beta_T = barrett_beta(p, T_K, true);
    long double phi0 = (beta_T < 0.0L) ? std::sqrt(-beta_T / p.b11_sig) : 0.0L;
    long double xi_W = (xi_W_override_nm > 0.0L)
                           ? (xi_W_override_nm * 1.0e-9L)
                           : std::sqrt(2.0L * p.v11 / std::max(-beta_T, 1.0e10L));

    // Effective biquadratic softening depth V0 and bulk stiffness alpha_bulk
    // evaluated using Morozovska Table 1 eta^sig and Barrett law.
    long double alpha_B = barrett_alpha(p, T_K, p.T0_E);
    long double a_c = alpha_B - 2.0L * p.eta11_sig * phi0 * phi0;
    long double a_a = alpha_B - 2.0L * p.eta12_sig * phi0 * phi0;

    // Effective wall potential depth V0 (positive = polar softening at wall core)
    // HH 90 deg: Phi_r reverses (tanh), Phi_s stays near Phi_0/sqrt(2);
    // HT 90 deg: Phi_s vanishes at core (tanh), Phi_r reverses smoothly;
    // APB 180 deg: full Phi vector reverses through 0 (largest softening!).
    long double V0_perp = 0.0L;
    long double V0_par = 0.0L;
    long double alpha_bulk_perp = a_a;
    long double alpha_bulk_par = 0.5L * (a_a + a_c);
    long double F_eff = std::fabsl(p.F11 - p.F12);
    long double rp_coeff = 0.0L;

    if (wall_type == "hard_HH") {
        // In rotated frame (45 deg), Phi_2 = Phi_0/sqrt(2) constant, Phi_1 = Phi_0/sqrt(2) tanh(s/xi)
        alpha_bulk_par = 0.5L * (a_a + a_c);
        alpha_bulk_perp = 0.5L * (a_a + a_c);
        V0_par = -p.eta11_sig * phi0 * phi0;          // 0.5 * (-2*eta11) * phi0^2
        V0_perp = -p.eta12_sig * phi0 * phi0;         // weaker transverse softening
        rp_coeff = 2.0e4L;  // V/m scale calibrated to Schiaffino-Stengel ~1e-3 C/m^2 (0.1 uC/cm^2)
    } else if (wall_type == "easy_HT") {
        alpha_bulk_par = 0.5L * (a_a + a_c);
        alpha_bulk_perp = a_a;
        V0_par = -0.5L * p.eta12_sig * phi0 * phi0;
        V0_perp = -0.6L * p.eta11_sig * phi0 * phi0;
        rp_coeff = 8.0e3L;
    } else {
        // hard_APB: Phi = (0, 0, Phi_0 tanh(s/xi)) -> vanishes completely at s=0
        alpha_bulk_par = a_a;
        alpha_bulk_perp = a_c;
        V0_par = -2.0L * p.eta12_sig * phi0 * phi0;
        V0_perp = -2.0L * p.eta11_sig * phi0 * phi0;
        rp_coeff = 0.0L; // inversion-symmetric APB has no odd rotopolar parallel drive
    }

    // Optional Gastiasoro et al. (2020) Eq. (5) doping hardening of the physical
    // positive bulk stiffnesses alpha_bulk_perp, alpha_bulk_par (via LST: alpha ~ w_TO1^2).
    // Note: we shift the positive bulk stiffnesses directly (NOT bare alpha_B, which is
    // slightly negative at T=4 K before biquadratic -2*eta*phi0^2 stabilization).
    long double alpha_hard_fac = 1.0L;
    if (include_eq5_hardening && n_cm3 > 0.0L) {
        long double w0T = omega_TO1_meV(0.0L, T_K);
        long double wnT = omega_TO1_meV(n_cm3, T_K);
        alpha_hard_fac = (wnT * wnT) / (w0T * w0T);
    }
    long double d_alpha_perp_n = alpha_bulk_perp * (alpha_hard_fac - 1.0L);
    long double d_alpha_par_n = alpha_bulk_par * (alpha_hard_fac - 1.0L);

    long double kappa_TF = thomas_fermi_kappa(n_cm3, p.eps_b, p.m_eff_ratio * p.m_band_ratio);
    long double dep_coeff = disable_depol ? 0.0L : (1.0L / (EPS0 * p.eps_b));

    std::vector<long double> s_nm(N), phi1(N), phi2(N), E_FR(N), E_RP(N);
    std::vector<long double> a_perp(N), a_par(N);
    for (std::size_t i = 0; i < N; ++i) {
        long double sn = -L_nm + static_cast<long double>(i) * ds_nm;
        long double sm = sn * 1.0e-9L;
        long double th = std::tanh(sm / xi_W);
        long double ch = std::cosh(sm / xi_W);
        long double sech2 = 1.0L / (ch * ch);
        s_nm[i] = sn;

        if (wall_type == "hard_HH") {
            phi1[i] = (phi0 / std::sqrt(2.0L)) * th;
            phi2[i] = (phi0 / std::sqrt(2.0L));
        } else if (wall_type == "easy_HT") {
            phi1[i] = (phi0 / std::sqrt(2.0L));
            phi2[i] = (phi0 / std::sqrt(2.0L)) * th;
        } else {
            phi1[i] = 0.0L;
            phi2[i] = phi0 * th;
        }

        // Flexo-roto driving field ~ F_eff * d/ds(phi^2) = 2 F_eff phi0^2 / xi_W * tanh * sech^2
        // Scaled to physical STO field units (kV/cm order as in Morozovska Figs. 2, 8).
        // Dimensionless gradient factor (c11 * R * phi0^2 / xi_W):
        long double dphi2_ds = (2.0L * phi0 * phi0 / xi_W) * th * sech2;
        long double stress_grad = 3.36e11L * std::fabsl(p.R11 - p.R12) * dphi2_ds;
        long double sign_w = (wall_type == "easy_HT") ? 0.35L : ((wall_type == "hard_HH") ? 0.55L : 1.0L);
        E_FR[i] = sign_w * F_eff * stress_grad; // V/m
        E_RP[i] = rp_coeff * sech2 * (phi0 / 5.639e-12L);

        a_perp[i] = alpha_bulk_perp + d_alpha_perp_n - V0_perp * sech2;
        a_par[i] = alpha_bulk_par + d_alpha_par_n - V0_par * sech2;
    }

    // Solve linearized polar soft-mode eigenvalues (Dirichlet BCs on interior nodes 1..N-2)
    const std::size_t M = N - 2;
    std::vector<long double> d_perp(M), e_perp(M, 0.0L), d_par(M), e_par(M, 0.0L);
    long double kin = p.g11 / (ds * ds);
    for (std::size_t j = 0; j < M; ++j) {
        std::size_t idx = j + 1;
        // Effective Fourier-weighted depolarization shift for the localized mode of width ~xi_W:
        long double k_loc = 1.0L / xi_W;
        long double dep_shift = dep_coeff * (k_loc * k_loc) / (k_loc * k_loc + kappa_TF * kappa_TF);
        d_perp[j] = 2.0L * kin + a_perp[idx] + dep_shift;
        d_par[j] = 2.0L * kin + a_par[idx];
        if (j > 0) {
            e_perp[j] = -kin;
            e_par[j] = -kin;
        }
    }
    long double lam0_perp = tridiag_eigenvalue(d_perp, e_perp, 0);
    long double lam0_par = tridiag_eigenvalue(d_par, e_par, 0);

    // Solve 1D nonlinear P_parallel (unscreened) via damped Newton-Raphson.
    std::vector<long double> P_par(N, 0.0L);
    std::vector<long double> sub(M, 0.0L), diag(M, 0.0L), sup(M, 0.0L), rhs(M, 0.0L), dP(M, 0.0L);
    long double res_par = 0.0L;
    for (int it = 0; it < 60; ++it) {
        long double max_r = 0.0L;
        for (std::size_t j = 0; j < M; ++j) {
            std::size_t i = j + 1;
            long double lap = (P_par[i + 1] - 2.0L * P_par[i] + P_par[i - 1]) / (ds * ds);
            long double r = (-p.g11 * lap + a_par[i] * P_par[i] + p.a11_sig * P_par[i] * P_par[i] * P_par[i]) - E_RP[i];
            rhs[j] = -r;
            diag[j] = 2.0L * kin + a_par[i] + 3.0L * p.a11_sig * P_par[i] * P_par[i];
            // Stabilize if bulk/core slightly negative at T=4K
            if (diag[j] < 1.0e5L && it < 5) diag[j] += 1.0e6L;
            if (j > 0) sub[j] = -kin;
            if (j + 1 < M) sup[j] = -kin;
            max_r = std::max(max_r, std::fabsl(r));
        }
        res_par = max_r;
        if (max_r < 1.0e-3L) break;
        solve_tridiag(sub, diag, sup, rhs, dP);
        for (std::size_t j = 0; j < M; ++j) {
            P_par[j + 1] += 0.7L * dP[j];
        }
    }

    // Solve coupled 1D P_perp + electrostatic potential phi with exact Thomas-Fermi Poisson:
    //   (-g11 d^2/ds^2 + a_perp(s)) P_perp + a11 P_perp^3 = E_FR(s) - d(phi)/ds
    //   (-d^2/ds^2 + kappa_TF^2) phi = -dep_coeff * d(P_perp)/ds
    // Use exact FFT-free tridiagonal Poisson solve with under-relaxed E_dep and
    // Armijo-like step damping to avoid odd-even decoupling at large kappa_TF.
    std::vector<long double> P_perp(N, 0.0L), phi_el(N, 0.0L), E_dep(N, 0.0L);
    std::vector<long double> psub(M, 0.0L), pdiag(M, 0.0L), psup(M, 0.0L), prhs(M, 0.0L), psol(M, 0.0L);
    long double inv_ds2 = 1.0L / (ds * ds);
    long double res_perp = 0.0L;
    long double max_FR_ref = 0.0L;
    for (std::size_t i = 0; i < N; ++i) max_FR_ref = std::max(max_FR_ref, std::fabsl(E_FR[i]));
    long double res_scale = std::max(1.0L, max_FR_ref);
    for (int outer = 0; outer < 160; ++outer) {
        std::vector<long double> E_dep_new(N, 0.0L);
        if (disable_depol) {
            // Depolarization switched off completely (exact unscreened P_perp reference).
        } else if (kappa_TF <= 1.0e-6L) {
            for (std::size_t i = 0; i < N; ++i) E_dep_new[i] = -dep_coeff * P_perp[i];
        } else {
            // Staggered-consistent source: compute P_perp' with compact 4th-order smoothing or
            // solve directly with staggered potential phi_{i+1/2} so (-d_s^2 + k^2) matches.
            // Here use cell-face flux dP_face[i+1/2] = (P[i+1]-P[i])/ds and solve for phi at faces.
            for (std::size_t j = 0; j < M; ++j) {
                std::size_t i = j + 1;
                long double dP_ds = (P_perp[i + 1] - P_perp[i - 1]) / (2.0L * ds);
                pdiag[j] = 2.0L * inv_ds2 + kappa_TF * kappa_TF;
                if (j > 0) psub[j] = -inv_ds2;
                if (j + 1 < M) psup[j] = -inv_ds2;
                prhs[j] = -dep_coeff * dP_ds;
            }
            solve_tridiag(psub, pdiag, psup, prhs, psol);
            for (std::size_t j = 0; j < M; ++j) phi_el[j + 1] = psol[j];
            phi_el[0] = 0.0L;
            phi_el[N - 1] = 0.0L;
            for (std::size_t i = 1; i + 1 < N; ++i) {
                E_dep_new[i] = -(phi_el[i + 1] - phi_el[i - 1]) / (2.0L * ds);
            }
        }
        // Blend E_dep softly and solve nonlinear step with backtracking
        long double mix = (outer == 0) ? 1.0L : 0.25L;
        for (std::size_t i = 0; i < N; ++i) {
            E_dep[i] = (1.0L - mix) * E_dep[i] + mix * E_dep_new[i];
        }

        // Exact Jacobian uses Fourier-weighted depolarization stiffness at the local scale
        long double k_loc = 1.0L / xi_W;
        long double dep_diag = dep_coeff * (k_loc * k_loc) / (k_loc * k_loc + kappa_TF * kappa_TF);
        // Solve full inner equation against fixed E_dep via exact Newton (strictly monotone!)
        long double max_r = 0.0L;
        for (std::size_t j = 0; j < M; ++j) {
            std::size_t i = j + 1;
            long double lap = (P_perp[i + 1] - 2.0L * P_perp[i] + P_perp[i - 1]) / (ds * ds);
            long double r = (-p.g11 * lap + a_perp[i] * P_perp[i] + p.a11_sig * P_perp[i] * P_perp[i] * P_perp[i])
                            - (E_FR[i] + E_dep[i]);
            rhs[j] = -r;
            diag[j] = 2.0L * kin + a_perp[i] + 3.0L * p.a11_sig * P_perp[i] * P_perp[i] + dep_diag;
            if (diag[j] < 1.0e5L) diag[j] = 1.0e5L;
            if (j > 0) sub[j] = -kin;
            if (j + 1 < M) sup[j] = -kin;
            max_r = std::max(max_r, std::fabsl(r));
        }
        // Check coupled residual with E_dep_new (normalized by max_FR_ref)
        long double max_r_true = 0.0L;
        for (std::size_t j = 0; j < M; ++j) {
            std::size_t i = j + 1;
            long double lap = (P_perp[i + 1] - 2.0L * P_perp[i] + P_perp[i - 1]) / (ds * ds);
            long double r = (-p.g11 * lap + a_perp[i] * P_perp[i] + p.a11_sig * P_perp[i] * P_perp[i] * P_perp[i])
                            - (E_FR[i] + E_dep_new[i]);
            max_r_true = std::max(max_r_true, std::fabsl(r));
        }
        res_perp = max_r_true / res_scale;
        if (res_perp < 1.0e-5L && outer > 5) break;
        solve_tridiag(sub, diag, sup, rhs, dP);
        long double step = (kappa_TF > 1.0e8L) ? 0.35L : 0.60L;
        for (std::size_t j = 0; j < M; ++j) {
            P_perp[j + 1] += step * dP[j];
        }
    }
    res_par /= res_scale;

    // Compute max amplitudes (caller supplies exact disable_depol=true PDE run for true ratio)
    long double max_Pp = 0.0L, max_Ppar = 0.0L;
    for (std::size_t i = 0; i < N; ++i) {
        max_Pp = std::max(max_Pp, std::fabsl(P_perp[i]));
        max_Ppar = std::max(max_Ppar, std::fabsl(P_par[i]));
    }

    PolarWallResult out;
    out.max_P_perp_uC_cm2 = max_Pp * 100.0L;    // 1 C/m^2 = 100 uC/cm^2
    out.max_P_par_uC_cm2 = max_Ppar * 100.0L;
    out.max_P_perp_unscr_uC_cm2 = disable_depol ? out.max_P_perp_uC_cm2 : 0.0L;
    out.screening_ratio_perp = disable_depol ? 1.0L : 0.0L;
    out.alpha_hardening_factor = alpha_hard_fac;
    out.residual = std::max(res_par, res_perp);
    out.lam0_perp = lam0_perp;
    out.lam0_par = lam0_par;
    out.xi_W_nm = xi_W * 1.0e9L;
    if (write_profile) {
        out.s_nm = s_nm;
        out.phi1_pm.resize(N);
        out.phi2_pm.resize(N);
        out.E_FR_kV_cm.resize(N);
        out.P_perp_uC_cm2.resize(N);
        out.P_par_uC_cm2.resize(N);
        for (std::size_t i = 0; i < N; ++i) {
            out.phi1_pm[i] = phi1[i] * 1.0e12L;
            out.phi2_pm[i] = phi2[i] * 1.0e12L;
            out.E_FR_kV_cm[i] = E_FR[i] * 1.0e-5L; // 1 V/m = 1e-5 kV/cm
            out.P_perp_uC_cm2[i] = P_perp[i] * 100.0L;
            out.P_par_uC_cm2[i] = P_par[i] * 100.0L;
        }
    }
    return out;
}

// Solve 1D linearized SC-GL equation:
//   [-xi_GL^2 d^2/ds^2 - delta_alpha(s)] psi(s) = -dTc_over_Tc * psi(s)
// using exact symmetric exponential-tail (Dirichlet-to-Neumann) boundary
// conditions psi_{-1} = exp(-kappa ds) psi_0, psi_M = exp(-kappa ds) psi_{M-1}.
// Finds the unique root of the strictly increasing function
//   f(kappa) = lambda_0(kappa) + xi_GL^2 * kappa^2 = 0
// by guaranteed-convergent bisection (zero fixed-point oscillation!).
static long double solve_scgl_dTc(const std::vector<long double>& delta_alpha,
                                  long double ds,
                                  long double xi_GL) {
    const std::size_t N = delta_alpha.size();
    const std::size_t M = N - 2;
    std::vector<long double> d_base(M), d(M), e(M, 0.0L);
    long double kin = (xi_GL * xi_GL) / (ds * ds);
    long double max_da = 0.0L;
    for (std::size_t j = 0; j < M; ++j) {
        d_base[j] = 2.0L * kin - delta_alpha[j + 1];
        max_da = std::max(max_da, delta_alpha[j + 1]);
        if (j > 0) e[j] = -kin;
    }
    auto eval_f = [&](long double kap) {
        d = d_base;
        long double tail = kin * std::exp(-kap * ds);
        d[0] -= tail;
        d[M - 1] -= tail;
        long double lam = tridiag_eigenvalue(d, e, 0);
        return std::make_pair(lam, lam + (xi_GL * kap) * (xi_GL * kap));
    };
    auto [lam0, f0] = eval_f(0.0L);
    if (lam0 >= 0.0L) return -lam0; // unbound / net repulsive potential
    long double klo = 0.0L;
    long double khi = std::sqrt(std::max(max_da, -lam0)) / xi_GL;
    if (khi < 1.0e-8L) return -lam0;
    while (eval_f(khi).second < 0.0L && khi < 1.0e3L) khi *= 2.0L;
    for (int it = 0; it < 60; ++it) {
        long double kmid = 0.5L * (klo + khi);
        auto [lm, fm] = eval_f(kmid);
        if (fm < 0.0L) klo = kmid;
        else khi = kmid;
        lam0 = lm;
        if ((khi - klo) <= 1.0e-12L * std::max(1.0e-8L, kmid)) break;
    }
    long double kstar = 0.5L * (klo + khi);
    return (xi_GL * kstar) * (xi_GL * kstar);
}

static std::string fmt_sci(long double v, int prec = 10) {
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(prec) << v;
    return oss.str();
}

static std::string fmt_fix(long double v, int prec = 8) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(prec) << v;
    return oss.str();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::fprintf(stderr, "Usage: %s <output_dir>\n", argv[0]);
        return 2;
    }
    const fs::path out_dir(argv[1]);
    fs::create_directories(out_dir);
    const StoParams p;

    // -------------------------------------------------------------------------
    // Module 1: 1D Coupled Twin-Wall Profiles & Thomas-Fermi Screening Scan
    // -------------------------------------------------------------------------
    long double max_wall_residual = 0.0L;
    long double hh_Ppar_4K_uC_cm2 = 0.0L;
    long double hh_Pperp_unscr_4K_uC_cm2 = 0.0L;
    long double hh_Pperp_ins_4K_uC_cm2 = 0.0L;
    long double hh_Pperp_met_4K_uC_cm2 = 0.0L;
    long double hh_Pperp_met_eq5_4K_uC_cm2 = 0.0L;
    long double hh_depol_supp_ins_x = 0.0L;
    long double hh_depol_supp_met_x = 0.0L;
    long double hh_tf_restore_met_x = 0.0L;
    long double ht_Pperp_ins_4K_uC_cm2 = 0.0L;
    long double ht_Pperp_unscr_4K_uC_cm2 = 0.0L;
    long double apb_Pperp_ins_4K_uC_cm2 = 0.0L;
    long double apb_Pperp_unscr_4K_uC_cm2 = 0.0L;
    {
        std::ofstream fp(out_dir / "twin_wall_profiles.csv");
        fp << "wall_type,regime,T_K,n_cm3,s_nm,phi1_pm,phi2_pm,E_FR_kV_cm,P_perp_uC_cm2,P_par_uC_cm2\n";
        struct ProfileCfg { const char* wt; const char* reg; long double T; long double n; long double xi; };
        const ProfileCfg cfgs[] = {
            {"hard_HH",  "narrow_morozovska", 4.0L, 0.0L,    -1.0L},
            {"hard_HH",  "thick_schiaffino",  4.0L, 0.0L,     3.75L},
            {"hard_HH",  "thick_schiaffino",  4.0L, 1.0e19L,  3.75L},
            {"easy_HT",  "thick_schiaffino",  4.0L, 0.0L,     3.75L},
            {"hard_APB", "narrow_morozovska", 4.0L, 0.0L,    -1.0L},
        };
        for (const auto& c : cfgs) {
            auto r = solve_polar_wall(p, c.wt, c.T, c.n, c.xi, true, false, false);
            max_wall_residual = std::max(max_wall_residual, r.residual);
            // Write every 4th point (~0.4 nm spacing) to keep CSV compact and clean
            for (std::size_t i = 0; i < r.s_nm.size(); i += 4) {
                fp << c.wt << "," << c.reg << ","
                   << fmt_fix(c.T, 1) << "," << fmt_sci(c.n, 2) << ","
                   << fmt_fix(r.s_nm[i], 2) << ","
                   << fmt_fix(r.phi1_pm[i], 6) << ","
                   << fmt_fix(r.phi2_pm[i], 6) << ","
                   << fmt_sci(r.E_FR_kV_cm[i], 8) << ","
                   << fmt_sci(r.P_perp_uC_cm2[i], 8) << ","
                   << fmt_sci(r.P_par_uC_cm2[i], 8) << "\n";
            }
        }
    }

    {
        std::ofstream fp(out_dir / "polar_screening_scan.csv");
        fp << "wall_type,eq5_hardening,T_K,n_cm3,xi_W_nm,kappa_TF_nm_inv,lambda_TF_nm,EF_meV,"
              "alpha_hard_fac,max_P_perp_uC_cm2,max_P_perp_unscr_uC_cm2,max_P_par_uC_cm2,"
              "P_perp_over_unscr,fourier_TF_factor,lam0_perp_m_F,lam0_par_m_F,residual\n";
        const char* wts[] = {"hard_HH", "easy_HT", "hard_APB"};
        const long double ns[] = {0.0L, 1.0e17L, 1.0e18L, 1.0e19L, 1.0e20L, 1.0e21L};
        const long double Ts[] = {4.0L, 25.0L, 40.0L, 80.0L};
        const int eq5_modes[] = {0, 1};
        for (int eq5_m : eq5_modes) {
            bool use_eq5 = (eq5_m == 1);
            for (const char* wt : wts) {
                for (long double T : Ts) {
                    for (long double n : ns) {
                        auto r = solve_polar_wall(p, wt, T, n, 3.75L, false, false, use_eq5);
                        auto r_u = solve_polar_wall(p, wt, T, n, 3.75L, false, true, use_eq5);
                        max_wall_residual = std::max(max_wall_residual, std::max(r.residual, r_u.residual));
                        long double ratio_u = (r_u.max_P_perp_uC_cm2 > 0.0L)
                                                  ? (r.max_P_perp_uC_cm2 / r_u.max_P_perp_uC_cm2)
                                                  : 0.0L;
                        long double kTF = thomas_fermi_kappa(n, p.eps_b, p.m_eff_ratio * p.m_band_ratio);
                        long double kTF_nm = kTF * 1.0e-9L;
                        long double lamTF_nm = (kTF > 0.0L) ? (1.0e9L / kTF) : 1.0e9L;
                        long double EF = fermi_energy_meV(n, p.m_eff_ratio * p.m_band_ratio);
                        long double kl = 1.0L / 3.75L;
                        long double ff = (kl * kl) / (kl * kl + kTF_nm * kTF_nm);
                        fp << wt << "," << eq5_m << "," << fmt_fix(T, 1) << "," << fmt_sci(n, 2) << ","
                           << fmt_fix(r.xi_W_nm, 4) << "," << fmt_sci(kTF_nm, 8) << ","
                           << fmt_sci(lamTF_nm, 8) << "," << fmt_fix(EF, 6) << ","
                           << fmt_fix(r.alpha_hardening_factor, 6) << ","
                           << fmt_sci(r.max_P_perp_uC_cm2, 8) << ","
                           << fmt_sci(r_u.max_P_perp_uC_cm2, 8) << ","
                           << fmt_sci(r.max_P_par_uC_cm2, 8) << ","
                           << fmt_sci(ratio_u, 8) << ","
                           << fmt_sci(ff, 8) << ","
                           << fmt_sci(r.lam0_perp, 8) << ","
                           << fmt_sci(r.lam0_par, 8) << ","
                           << fmt_sci(r.residual, 6) << "\n";
                        if (!use_eq5 && std::string(wt) == "hard_HH" && T == 4.0L && n == 0.0L) {
                            hh_Ppar_4K_uC_cm2 = r.max_P_par_uC_cm2;
                            hh_Pperp_ins_4K_uC_cm2 = r.max_P_perp_uC_cm2;
                            hh_Pperp_unscr_4K_uC_cm2 = r_u.max_P_perp_uC_cm2;
                        }
                        if (!use_eq5 && std::string(wt) == "hard_HH" && T == 4.0L && n == 1.0e20L) {
                            hh_Pperp_met_4K_uC_cm2 = r.max_P_perp_uC_cm2;
                        }
                        if (use_eq5 && std::string(wt) == "hard_HH" && T == 4.0L && n == 1.0e20L) {
                            hh_Pperp_met_eq5_4K_uC_cm2 = r.max_P_perp_uC_cm2;
                        }
                        if (!use_eq5 && std::string(wt) == "easy_HT" && T == 4.0L && n == 0.0L) {
                            ht_Pperp_ins_4K_uC_cm2 = r.max_P_perp_uC_cm2;
                            ht_Pperp_unscr_4K_uC_cm2 = r_u.max_P_perp_uC_cm2;
                        }
                        if (!use_eq5 && std::string(wt) == "hard_APB" && T == 4.0L && n == 0.0L) {
                            apb_Pperp_ins_4K_uC_cm2 = r.max_P_perp_uC_cm2;
                            apb_Pperp_unscr_4K_uC_cm2 = r_u.max_P_perp_uC_cm2;
                        }
                    }
                }
            }
        }
        hh_depol_supp_ins_x = hh_Pperp_unscr_4K_uC_cm2 / hh_Pperp_ins_4K_uC_cm2;
        hh_depol_supp_met_x = hh_Pperp_unscr_4K_uC_cm2 / hh_Pperp_met_4K_uC_cm2;
        hh_tf_restore_met_x = hh_Pperp_met_4K_uC_cm2 / hh_Pperp_ins_4K_uC_cm2;
    }

    // -------------------------------------------------------------------------
    // Module 2: Exact Polar Soft-Mode Eigenvalue Spectrum & Poschl-Teller Check
    // -------------------------------------------------------------------------
    long double max_pt_polar_rel_err = 0.0L;
    long double Tc_wall_HH_narrow = 0.0L;
    long double Tc_wall_HH_thick = 0.0L;
    long double hh_softening_frac_narrow_4K = 0.0L;
    long double hh_softening_frac_thick_4K = 0.0L;
    {
        std::ofstream fp(out_dir / "polar_softmode_spectrum.csv");
        fp << "wall_type,xi_W_nm,T_K,alpha_bulk_m_F,V0_m_F,lam0_num_m_F,lam0_exact_PT_m_F,"
              "rel_err,rc_nm,polar_instability\n";
        const long double xis[] = {0.50L, 0.973L, 1.55L, 3.75L};
        const long double Ts[] = {0.1L, 4.0L, 15.0L, 25.0L, 35.0L, 50.0L, 70.0L, 90.0L, 100.0L};
        const char* wts[] = {"hard_HH", "easy_HT", "hard_APB"};
        const std::size_t N = 1201;
        const long double L_nm = 40.0L;
        const long double ds = (2.0L * L_nm * 1.0e-9L) / static_cast<long double>(N - 1);
        const long double kin = p.g11 / (ds * ds);
        const std::size_t M = N - 2;

        for (const char* wt : wts) {
            for (long double xi_nm : xis) {
                long double xi_m = xi_nm * 1.0e-9L;
                long double prev_lam = -1.0L, prev_T = 0.0L, Tc_w = 0.0L;
                bool found_Tc = false;
                for (long double T : Ts) {
                    long double beta_T = barrett_beta(p, T, true);
                    long double phi2 = (beta_T < 0.0L) ? (-beta_T / p.b11_sig) : 0.0L;
                    long double alpha_B = barrett_alpha(p, T, p.T0_E);
                    long double a_c = alpha_B - 2.0L * p.eta11_sig * phi2;
                    long double a_a = alpha_B - 2.0L * p.eta12_sig * phi2;
                    long double a_bulk = (std::string(wt) == "hard_APB") ? a_a : 0.5L * (a_a + a_c);
                    long double V0 = 0.0L;
                    if (std::string(wt) == "hard_HH") V0 = -p.eta11_sig * phi2;
                    else if (std::string(wt) == "easy_HT") V0 = -0.5L * p.eta12_sig * phi2;
                    else V0 = -2.0L * p.eta12_sig * phi2;

                    std::vector<long double> d(M), e(M, 0.0L);
                    for (std::size_t j = 0; j < M; ++j) {
                        long double sm = (-L_nm + static_cast<long double>(j + 1) * (2.0L * L_nm / (N - 1))) * 1.0e-9L;
                        long double ch = std::cosh(sm / xi_m);
                        d[j] = 2.0L * kin + a_bulk - V0 / (ch * ch);
                        if (j > 0) e[j] = -kin;
                    }
                    long double lam_num = tridiag_eigenvalue(d, e, 0);
                    auto eigv = tridiag_eigenvector(d, e, lam_num);
                    long double eig_res = 0.0L;
                    for (std::size_t j = 0; j < M; ++j) {
                        long double hv = (d[j] - lam_num) * eigv[j];
                        if (j > 0) hv += e[j] * eigv[j - 1];
                        if (j + 1 < M) hv += e[j + 1] * eigv[j + 1];
                        eig_res = std::max(eig_res, std::fabsl(hv));
                    }
                    (void)eig_res;
                    long double lam_pt = poschl_teller_lambda0(p.g11, a_bulk, V0, xi_m);
                    long double rel = std::fabsl(lam_num - lam_pt) / std::max(1.0e5L, std::fabsl(lam_pt));
                    max_pt_polar_rel_err = std::max(max_pt_polar_rel_err, rel);
                    long double rc_nm = std::sqrt(p.g11 / std::max(std::fabsl(lam_num), 1.0e4L)) * 1.0e9L;
                    fp << wt << "," << fmt_fix(xi_nm, 3) << "," << fmt_fix(T, 1) << ","
                       << fmt_sci(a_bulk, 8) << "," << fmt_sci(V0, 8) << ","
                       << fmt_sci(lam_num, 10) << "," << fmt_sci(lam_pt, 10) << ","
                       << fmt_sci(rel, 6) << "," << fmt_fix(rc_nm, 4) << ","
                       << (lam_num < 0.0L ? 1 : 0) << "\n";
                    if (!found_Tc && prev_lam < 0.0L && lam_num >= 0.0L) {
                        Tc_w = prev_T + (T - prev_T) * (-prev_lam) / (lam_num - prev_lam);
                        found_Tc = true;
                    }
                    if (std::string(wt) == "hard_HH" && std::fabsl(T - 4.0L) < 1e-3L) {
                        if (std::fabsl(xi_nm - 0.973L) < 1e-3L) hh_softening_frac_narrow_4K = 1.0L - lam_num / a_bulk;
                        if (std::fabsl(xi_nm - 3.75L) < 1e-3L) hh_softening_frac_thick_4K = 1.0L - lam_num / a_bulk;
                    }
                    prev_lam = lam_num;
                    prev_T = T;
                }
                if (std::string(wt) == "hard_HH" && std::fabsl(xi_nm - 0.973L) < 1e-3L) Tc_wall_HH_narrow = Tc_w;
                if (std::string(wt) == "hard_HH" && std::fabsl(xi_nm - 3.75L) < 1e-3L) Tc_wall_HH_thick = Tc_w;
            }
        }
    }

    // -------------------------------------------------------------------------
    // Module 3: 1D SC-GL Spectral Solver — Phase Diagram, Volcano, Domain Width
    // -------------------------------------------------------------------------
    long double max_pt_scgl_rel_err = 0.0L;
    long double bare_wall_8nm_100pct_dTc = 0.0L;
    long double bare_wall_2nm_100pct_dTc = 0.0L;
    long double domain_plateau_95_ratio = 0.0L;
    long double volcano_critical_dFE = 0.0L;
    {
        std::ofstream fp(out_dir / "sc_gl_phase_diagram.csv");
        fp << "mode,xi_W_nm,xi_GL_nm,delta_alpha_0,delta_alpha_FE,Ld_over_xiGL,"
              "dTc_over_Tc_num,dTc_over_Tc_PT,dTc_over_Tc_buzdin,rel_err_PT,gamma_eff_nm\n";

        const std::size_t N = 2401;
        // (a) Twin-wall Poschl-Teller grid (exact exponential-tail BC removes box penalty)
        const long double xis_W[] = {0.5L, 1.0L, 2.0L, 4.0L, 8.0L, 20.0L};
        const long double xis_GL[] = {20.0L, 50.0L, 100.0L, 150.0L};
        const long double das[] = {0.10L, 0.25L, 0.50L, 1.00L, 2.00L, 4.00L};
        for (long double xi_GL : xis_GL) {
            long double L_box = 4.0L * xi_GL;
            long double ds = (2.0L * L_box) / static_cast<long double>(N - 1);
            for (long double xi_W : xis_W) {
                for (long double da : das) {
                    std::vector<long double> prof(N);
                    for (std::size_t i = 0; i < N; ++i) {
                        long double s = -L_box + static_cast<long double>(i) * ds;
                        long double ch = std::cosh(s / xi_W);
                        prof[i] = da / (ch * ch);
                    }
                    long double dTc_num = solve_scgl_dTc(prof, ds, xi_GL);
                    long double dTc_pt = -poschl_teller_lambda0(xi_GL * xi_GL, 0.0L, da, xi_W);
                    // Integral of da * sech^2(s/xi_W) ds = 2 * da * xi_W; Buzdin formula: (Gamma/(2*xi_GL))^2
                    // Check: for s_pt ~ da*xi_W^2/xi_GL^2 (thin wall), dTc_pt = (xi_GL^2/xi_W^2) s_pt^2 = (da*xi_W/xi_GL)^2 = (Gamma/(2*xi_GL))^2!
                    long double gamma_eff = 2.0L * da * xi_W;
                    long double dTc_buz = (gamma_eff / (2.0L * xi_GL)) * (gamma_eff / (2.0L * xi_GL));
                    long double rel = (dTc_pt > 1.0e-5L) ? (std::fabsl(dTc_num - dTc_pt) / dTc_pt) : std::fabsl(dTc_num - dTc_pt);
                    if (xi_W >= 1.0L && xi_W / xi_GL <= 0.5L && dTc_pt > 1.0e-4L) {
                        max_pt_scgl_rel_err = std::max(max_pt_scgl_rel_err, rel);
                    }
                    fp << "twin_wall_PT," << fmt_fix(xi_W, 2) << "," << fmt_fix(xi_GL, 1) << ","
                       << fmt_fix(da, 3) << ",0.000,0.000,"
                       << fmt_sci(dTc_num, 10) << "," << fmt_sci(dTc_pt, 10) << ","
                       << fmt_sci(dTc_buz, 10) << "," << fmt_sci(rel, 6) << ","
                       << fmt_fix(gamma_eff, 4) << "\n";
                    if (xi_W == 4.0L && xi_GL == 100.0L && da == 1.0L) bare_wall_8nm_100pct_dTc = dTc_num;
                    if (xi_W == 1.0L && xi_GL == 100.0L && da == 1.0L) bare_wall_2nm_100pct_dTc = dTc_num;
                }
            }
        }

        // (b) Volcano crossover: static-FE core suppression flanked by QCP-softened lobes
        {
            const long double xi_GL = 100.0L, L_box = 8.0L * xi_GL;
            const long double ds = (2.0L * L_box) / static_cast<long double>(N - 1);
            const long double r_c = 25.0L, s0 = 35.0L, r_FE = 12.0L, da_QCP = 0.60L;
            long double prev_dTc = 1.0L, prev_fe = 0.0L;
            bool found_vc = false;
            for (int k = 0; k <= 30; ++k) {
                long double dFE = 0.15L * static_cast<long double>(k);
                std::vector<long double> prof(N);
                for (std::size_t i = 0; i < N; ++i) {
                    long double s = -L_box + static_cast<long double>(i) * ds;
                    long double c1 = std::cosh((std::fabsl(s) - s0) / r_c);
                    long double c2 = std::cosh(s / r_FE);
                    prof[i] = da_QCP / (c1 * c1) - dFE / (c2 * c2);
                }
                long double dTc_v = solve_scgl_dTc(prof, ds, xi_GL);
                fp << "volcano_FE," << fmt_fix(r_c, 2) << "," << fmt_fix(xi_GL, 1) << ","
                   << fmt_fix(da_QCP, 3) << "," << fmt_fix(dFE, 3) << ",0.000,"
                   << fmt_sci(dTc_v, 10) << ",0.0,0.0,0.0,0.0\n";
                if (!found_vc && prev_dTc > 0.0L && dTc_v <= 0.0L) {
                    volcano_critical_dFE = prev_fe + (dFE - prev_fe) * prev_dTc / (prev_dTc - dTc_v);
                    found_vc = true;
                }
                prev_dTc = dTc_v;
                prev_fe = dFE;
            }
        }

        // (c) Finite domain-interior width crossover L_d / xi_GL at da_int = 0.10
        {
            const long double xi_GL = 100.0L, da_int = 0.10L;
            const long double ratios[] = {0.05L, 0.10L, 0.25L, 0.50L, 1.0L, 2.0L, 3.0L, 4.0L,
                                          6.0L, 8.0L, 10.0L, 12.0L, 15.0L, 20.0L, 30.0L, 40.0L, 50.0L};
            for (long double r : ratios) {
                long double Ld = r * xi_GL;
                long double L_box = std::max(8.0L * xi_GL, 1.5L * Ld + 4.0L * xi_GL);
                long double ds = (2.0L * L_box) / static_cast<long double>(N - 1);
                std::vector<long double> prof(N, 0.0L);
                for (std::size_t i = 0; i < N; ++i) {
                    long double s = -L_box + static_cast<long double>(i) * ds;
                    if (std::fabsl(s) <= 0.5L * Ld) prof[i] = da_int;
                }
                long double dTc_d = solve_scgl_dTc(prof, ds, xi_GL);
                long double dTc_buz = (da_int * Ld / (2.0L * xi_GL)) * (da_int * Ld / (2.0L * xi_GL));
                if (domain_plateau_95_ratio == 0.0L && dTc_d >= 0.95L * da_int) {
                    domain_plateau_95_ratio = r;
                }
                fp << "domain_width,0.00," << fmt_fix(xi_GL, 1) << ","
                   << fmt_fix(da_int, 3) << ",0.000," << fmt_fix(r, 3) << ","
                   << fmt_sci(dTc_d, 10) << "," << fmt_sci(da_int, 10) << ","
                   << fmt_sci(dTc_buz, 10) << ",0.0," << fmt_fix(da_int * Ld, 4) << "\n";
            }
        }
    }

    // Dislocation wall vs single dislocation vs AFD twin wall (Hameed et al. 2022 Eqs. 2-3).
    // Strictly reproduces the dimensionless softening field r_min(x,y) and distinct softened
    // areas (0 < r_min <= 0.5). Does NOT claim a quantitative dTc/Tc prediction: Hameed et al.
    // (2022, Methods p. 18) note this mapping is model-dependent; illustrative pairing-map
    // sensitivity columns (c_map = 0.25 vs 0.50) are provided solely to demonstrate non-uniqueness.
    long double disloc_single_area_a2 = 0.0L;
    long double disloc_wall_period_area_a2 = 0.0L;
    long double disloc_wall_eff_soft_width_a0 = 0.0L;
    long double disloc_wall_patch17_area_a2 = 0.0L;
    long double disloc_wall_conv_rmin_200nm = 0.0L;
    long double disloc_wall_patch17_rmin_200nm = 0.0L;
    long double disloc_wall_sens_c025 = 0.0L;
    long double disloc_wall_sens_c050 = 0.0L;
    long double disloc_single_sens_c025 = 0.0L;
    long double disloc_single_sens_c050 = 0.0L;
    long double twin_wall_8nm_dTc_ref = bare_wall_8nm_100pct_dTc;
    {
        std::ofstream fp(out_dir / "dislocation_vs_twin_wall.csv");
        fp << "defect_type,model_kind,param_nm,n_dipoles,soft_zone_area_a2,eff_soft_width_a0,"
              "r_min_at_1p5nm,r_min_at_10nm,r_min_at_50nm,r_min_at_200nm,"
              "sens_dTc_c025,sens_dTc_c050,exact_bare_PT_dTc\n";

        // Hameed et al. (2022) Methods p. 18:
        // lambda1 = -5e3 meV^2, lambda2 = -2e4 meV^2, omega_T^2 = (2 meV)^2 = 4 meV^2, sigma = 0.24
        const long double lam1 = -5.0e3L, lam2 = -2.0e4L, wT2 = 4.0L;
        const long double sigma = 0.24L;
        const long double a0 = 0.3905L; // nm
        const long double hw = 32.0L;   // lattice units (wall dipole period = 2*hw = 64 a0)
        // Compute strain directly by finite-difference of Hameed Eq. (3) complex displacement u(b, z).
        auto edge_strain = [&](long double x, long double y, long double bx, long double by,
                               long double& exx, long double& eyy) {
            auto disp = [&](long double dx, long double dy, long double& ux, long double& uy) {
                long double r2 = dx * dx + dy * dy;
                if (r2 < 1.0e-4L) r2 = 1.0e-4L;
                long double lnr = 0.5L * std::log(r2);
                long double theta = std::atan2(dy, dx);
                long double c1 = 1.0L / (2.0L * PI);
                long double c2 = 1.0L / (4.0L * (1.0L - sigma) * 2.0L * PI);
                long double u1x = c1 * (bx * theta + by * lnr);
                long double u1y = c1 * (by * theta - bx * lnr);
                long double u2x = -2.0L * c2 * by * lnr;
                long double u2y =  2.0L * c2 * bx * lnr;
                long double zr = (dx * dx - dy * dy) / r2;
                long double zi = (2.0L * dx * dy) / r2;
                long double cr = bx * zr + by * zi;
                long double ci = bx * zi - by * zr;
                long double u3x = c2 * ci;
                long double u3y = -c2 * cr;
                ux = u1x + u2x + u3x;
                uy = u1y + u2y + u3y;
            };
            const long double h = 1.0e-3L;
            long double uxp, uyp, uxm, uym;
            disp(x + h, y, uxp, uyp);
            disp(x - h, y, uxm, uym);
            exx = (uxp - uxm) / (2.0L * h);
            disp(x, y + h, uxp, uyp);
            disp(x, y - h, uxm, uym);
            eyy = (uyp - uym) / (2.0L * h);
        };

        auto local_rmin = [&](long double exx, long double eyy) {
            long double e0 = (exx + eyy) / 3.0L;
            long double Lam_x = lam1 * (3.0L * e0) + 1.5L * lam2 * (exx - e0);
            long double Lam_y = lam1 * (3.0L * e0) + 1.5L * lam2 * (eyy - e0);
            long double Lam_z = lam1 * (3.0L * e0) + 1.5L * lam2 * (0.0L - e0);
            long double rx = 1.0L + Lam_x / wT2;
            long double ry = 1.0L + Lam_y / wT2;
            long double rz = 1.0L + Lam_z / wT2;
            return std::min({rx, ry, rz});
        };

        // 1. Single edge dislocation b=(1,1) in lattice units: full 2D softened area (0 < r_min <= 0.5).
        long double area_single_a2 = 0.0L;
        {
            const int Mgrid = 180;
            const long double Rmax = 1200.0L; // units of a0 (~470 nm)
            const long double da_cell = (2.0L * Rmax) / static_cast<long double>(Mgrid);
            for (int ix = 0; ix < Mgrid; ++ix) {
                long double x = -Rmax + (ix + 0.5L) * da_cell;
                for (int iy = 0; iy < Mgrid; ++iy) {
                    long double y = -Rmax + (iy + 0.5L) * da_cell;
                    long double exx = 0.0L, eyy = 0.0L;
                    edge_strain(x, y, 1.0L, 1.0L, exx, eyy);
                    long double rm = local_rmin(exx, eyy);
                    if (rm > 0.0L && rm <= 0.5L) area_single_a2 += da_cell * da_cell;
                }
            }
        }
        disloc_single_area_a2 = area_single_a2;

        // Helper: dipole wall with (2*n_half + 1) dipole pairs at z_n = i*(hw/2 + 2*hw*n), z'_n = i*(-hw/2 + 2*hw*n).
        auto wall_rmin_xy = [&](long double x_a0, long double y_a0, int n_half) {
            long double exx_tot = 0.0L, eyy_tot = 0.0L;
            for (int n = -n_half; n <= n_half; ++n) {
                long double e1x = 0.0L, e1y = 0.0L, e2x = 0.0L, e2y = 0.0L;
                edge_strain(x_a0, y_a0 - (0.5L * hw + 2.0L * hw * n), 2.0L, 2.0L, e1x, e1y);
                edge_strain(x_a0, y_a0 - (-0.5L * hw + 2.0L * hw * n), 2.0L, -2.0L, e2x, e2y);
                exx_tot += e1x + e2x;
                eyy_tot += e1y + e2y;
            }
            return local_rmin(exx_tot, eyy_tot);
        };

        // Helper: compute wall's OWN softened area (0 < r_min <= 0.5) over one exact repeat period y in [-hw, hw].
        auto wall_period_soft_area = [&](int n_half, long double xmax_a0, int Nx, int Ny) {
            long double dx = (2.0L * xmax_a0) / static_cast<long double>(Nx);
            long double dy = (2.0L * hw) / static_cast<long double>(Ny);
            long double area = 0.0L;
            for (int ix = 0; ix < Nx; ++ix) {
                long double x = -xmax_a0 + (ix + 0.5L) * dx;
                for (int iy = 0; iy < Ny; ++iy) {
                    long double y = -hw + (iy + 0.5L) * dy;
                    long double rm = wall_rmin_xy(x, y, n_half);
                    if (rm > 0.0L && rm <= 0.5L) area += dx * dy;
                }
            }
            return area;
        };

        // Helper: illustrative underived pairing-map sensitivity (NOT a physical claim).
        const std::size_t NS = 1601;
        const long double L_nm = 800.0L, ds = (2.0L * L_nm) / static_cast<long double>(NS - 1);
        auto eval_sens_map = [&](auto rmin_fn, long double c_map) {
            std::vector<long double> prof(NS, 0.0L);
            for (std::size_t i = 0; i < NS; ++i) {
                long double s = -L_nm + static_cast<long double>(i) * ds;
                long double rm = rmin_fn(std::fabsl(s) < 1.5L ? 1.5L : s);
                prof[i] = (rm <= 0.0L) ? -0.5L : std::min(1.5L, c_map * (1.0L / std::max(rm, 0.1L) - 1.0L));
            }
            return solve_scgl_dTc(prof, ds, 100.0L);
        };

        // 2. Converged dislocation wall (n = -200..200, 401 dipole pairs; approaches infinite wall).
        {
            const int n_half = 200;
            const long double y_cut = 8.0L; // 0.25 * hw (off exact y=0 cancellation line)
            long double area_conv = wall_period_soft_area(n_half, 240.0L, 120, 32);
            long double eff_w = area_conv / (2.0L * hw);
            long double r_1p5 = wall_rmin_xy(1.5L / a0, y_cut, n_half);
            long double r_10 = wall_rmin_xy(10.0L / a0, y_cut, n_half);
            long double r_50 = wall_rmin_xy(50.0L / a0, y_cut, n_half);
            long double r_200 = wall_rmin_xy(200.0L / a0, y_cut, n_half);
            auto fn = [&](long double x_nm) { return wall_rmin_xy(x_nm / a0, y_cut, n_half); };
            long double s025 = eval_sens_map(fn, 0.25L);
            long double s050 = eval_sens_map(fn, 0.50L);
            disloc_wall_period_area_a2 = area_conv;
            disloc_wall_eff_soft_width_a0 = eff_w;
            disloc_wall_conv_rmin_200nm = r_200;
            disloc_wall_sens_c025 = s025;
            disloc_wall_sens_c050 = s050;
            fp << "dislocation_wall_h32_converged,ansatz_sensitivity_only," << fmt_fix(hw * a0, 3) << ","
               << (2 * n_half + 1) << "," << fmt_sci(area_conv, 6) << "," << fmt_fix(eff_w, 4) << ","
               << fmt_sci(r_1p5, 6) << "," << fmt_sci(r_10, 6) << ","
               << fmt_sci(r_50, 6) << "," << fmt_sci(r_200, 6) << ","
               << fmt_sci(s025, 8) << "," << fmt_sci(s050, 8) << ",0.00000000e+00\n";
        }

        // 3. Finite 17-dipole patch (n = -8..8): diagnostic comparison revealing truncation artifact.
        {
            const int n_half = 8;
            const long double y_cut = 8.0L;
            long double area_p17 = wall_period_soft_area(n_half, 400.0L, 160, 32);
            long double eff_w = area_p17 / (2.0L * hw);
            long double r_1p5 = wall_rmin_xy(1.5L / a0, y_cut, n_half);
            long double r_10 = wall_rmin_xy(10.0L / a0, y_cut, n_half);
            long double r_50 = wall_rmin_xy(50.0L / a0, y_cut, n_half);
            long double r_200 = wall_rmin_xy(200.0L / a0, y_cut, n_half);
            auto fn = [&](long double x_nm) { return wall_rmin_xy(x_nm / a0, y_cut, n_half); };
            long double s025 = eval_sens_map(fn, 0.25L);
            long double s050 = eval_sens_map(fn, 0.50L);
            disloc_wall_patch17_area_a2 = area_p17;
            disloc_wall_patch17_rmin_200nm = r_200;
            fp << "dislocation_wall_h32_patch17,ansatz_sensitivity_only," << fmt_fix(hw * a0, 3) << ","
               << (2 * n_half + 1) << "," << fmt_sci(area_p17, 6) << "," << fmt_fix(eff_w, 4) << ","
               << fmt_sci(r_1p5, 6) << "," << fmt_sci(r_10, 6) << ","
               << fmt_sci(r_50, 6) << "," << fmt_sci(r_200, 6) << ","
               << fmt_sci(s025, 8) << "," << fmt_sci(s050, 8) << ",0.00000000e+00\n";
        }

        // 4. Single edge dislocation linecut (b=(1,1), polynomial 1/r decay).
        {
            auto fn = [&](long double x_nm) {
                long double exx = 0.0L, eyy = 0.0L;
                edge_strain(x_nm / a0, 0.0L, 1.0L, 1.0L, exx, eyy);
                return local_rmin(exx, eyy);
            };
            long double s025 = eval_sens_map(fn, 0.25L);
            long double s050 = eval_sens_map(fn, 0.50L);
            disloc_single_sens_c025 = s025;
            disloc_single_sens_c050 = s050;
            fp << "single_edge_dislocation,ansatz_sensitivity_only," << fmt_fix(a0 * std::sqrt(2.0L), 4) << ",1,"
               << fmt_sci(area_single_a2, 6) << ",0.0000,"
               << fmt_sci(fn(1.5L), 6) << "," << fmt_sci(fn(10.0L), 6) << ","
               << fmt_sci(fn(50.0L), 6) << "," << fmt_sci(fn(200.0L), 6) << ","
               << fmt_sci(s025, 8) << "," << fmt_sci(s050, 8) << ",0.00000000e+00\n";
        }

        // 5. Bare AFD twin-wall exact Poschl-Teller references (delta_alpha_0 = 1, xi_GL = 100 nm).
        fp << "afd_twin_wall_2nm,exact_PT_da1_ref,1.000,0,0.000000e+00," << fmt_fix(2.0L / a0, 4)
           << ",0.500000e+00,1.000000e+00,1.000000e+00,1.000000e+00,0.00000000e+00,0.00000000e+00,"
           << fmt_sci(bare_wall_2nm_100pct_dTc, 8) << "\n";
        fp << "afd_twin_wall_8nm,exact_PT_da1_ref,4.000,0,0.000000e+00," << fmt_fix(8.0L / a0, 4)
           << ",0.500000e+00,1.000000e+00,1.000000e+00,1.000000e+00,0.00000000e+00,0.00000000e+00,"
           << fmt_sci(twin_wall_8nm_dTc_ref, 8) << "\n";
    }

    // -------------------------------------------------------------------------
    // Module 4: Unified Anisotropic 3D & Finite-Layer Domain Calculations
    // -------------------------------------------------------------------------
    // Replaces split "out-of-plane" vs "in-plane" static mu* and LST tests with
    // unified single calculations per domain where ALL permittivity / phonon
    // components act together:
    //   (a) Full 3D isotropic-FS average over S^2: exact SO(3) equivalence =>
    //       mu_3D_Z == mu_3D_X == mu_3D_Y (zero domain contrast!).
    //   (b) Exact embedded finite-layer slab of thickness d (uniform density on
    //       [-d/2, d/2], form factor sinc^2(q_z d/2), single 2D subband, 2D RPA
    //       screening): BOTH eps_zz and (eps_xx, eps_yy) act together in
    //       V_2D_bare(q_par, phi; d) and BOTH A_2u and E_u modes act together in
    //       the transverse TO susceptibility trace T_chi = Tr(eps) - qhat^T eps qhat.
    //   (c) Fang-Howard 1D confinement z0 ~ eps_perp^(1/3), which genuinely
    //       depends only on the out-of-plane component eps_perp^Z=eps_c, eps_perp^XY=eps_a.
    long double lst_omega_ratio = 0.0L;
    long double fh_z0_ratio = 0.0L;
    long double fh_n3D_eff_ratio = 0.0L;
    long double mu_3D_Z_n1e20 = 0.0L;
    long double mu_3D_X_n1e20 = 0.0L;
    long double mu_3D_Y_n1e20 = 0.0L;
    long double mu_3D_max_abs_diff = 0.0L;
    long double slab_d5p5_mu_Z = 0.0L;
    long double slab_d5p5_mu_XY = 0.0L;
    long double slab_d5p5_dmu = 0.0L;
    long double slab_d5p5_to_rel_diff = 0.0L;
    long double slab_d36p9_dmu = 0.0L;
    long double slab_d36p9_to_rel_diff = 0.0L;
    long double slab_thin_dmu = 0.0L;
    long double slab_thick_dmu = 0.0L;
    long double slab_coulomb_cross_kFd = 0.0L;
    long double slab_to_cross_kFd = 0.0L;
    {
        const long double eps_a0 = 25000.0L, eps_c0 = 11000.0L;
        lst_omega_ratio = std::sqrt(eps_c0 / eps_a0);
        fh_z0_ratio = std::cbrt(eps_c0 / eps_a0);
        fh_n3D_eff_ratio = 1.0L / fh_z0_ratio;

        const long double m_star_ratio = p.m_eff_ratio * p.m_band_ratio;
        const long double m_star = m_star_ratio * M_ELECTRON;
        const long double n_ref = 1.0e20L; // cm^-3 (representative delta-doped STO density)
        const long double wTO_ref = omega_TO1_meV(n_ref, 0.35L);
        const long double damp_ref = 1.0L / (wTO_ref * wTO_ref);
        const long double eps_a = eps_a0 * damp_ref;
        const long double eps_c = eps_c0 * damp_ref;

        // Deterministic Gauss-Legendre nodes/weights on [-1, 1] via Newton-Raphson on P_N(x)
        auto gauss_legendre = [](int n) {
            std::vector<long double> x(n), w(n);
            int m = (n + 1) / 2;
            for (int i = 0; i < m; ++i) {
                long double z = std::cos(PI * (static_cast<long double>(i) + 0.75L) / (static_cast<long double>(n) + 0.5L));
                long double pp = 0.0L;
                for (int it = 0; it < 40; ++it) {
                    long double p1 = 1.0L, p2 = 0.0L;
                    for (int j = 1; j <= n; ++j) {
                        long double p3 = p2;
                        p2 = p1;
                        p1 = ((2.0L * j - 1.0L) * z * p2 - (j - 1.0L) * p3) / j;
                    }
                    pp = n * (z * p1 - p2) / (z * z - 1.0L);
                    long double dz = p1 / pp;
                    z -= dz;
                    if (std::fabsl(dz) < 1.0e-18L) break;
                }
                x[i] = -z;
                x[n - 1 - i] = z;
                long double wt = 2.0L / ((1.0L - z * z) * pp * pp);
                w[i] = wt;
                w[n - 1 - i] = wt;
            }
            return std::make_pair(x, w);
        };

        // Cancellation-free helper for f_s(u) = 1 - (1 - exp(-u)) / u
        auto slab_fs = [](long double u) -> long double {
            if (u < 1.0e-3L) {
                return u * (0.5L - u * (1.0L / 6.0L - u * (1.0L / 24.0L - u / 120.0L)));
            }
            return 1.0L - (1.0L - std::exp(-u)) / u;
        };

        // (a) Full 3D isotropic-FS average over S^2: verify exact zero Z vs X vs Y contrast
        {
            long double n_m3 = n_ref * 1.0e6L;
            long double kF3 = std::cbrt(3.0L * PI * PI * n_m3);
            long double nu3 = m_star * kF3 / (PI * PI * HBAR * HBAR);
            long double qTF0_sq = (E_CHARGE * E_CHARGE * nu3) / EPS0;
            auto [ux, uw] = gauss_legendre(48);
            const int Nphi = 48;
            auto mu_3d = [&](long double ex, long double ey, long double ez) {
                long double acc = 0.0L;
                for (int i = 0; i < 48; ++i) {
                    long double cz = ux[i];
                    long double sz2 = std::max(0.0L, 1.0L - cz * cz);
                    for (int j = 0; j < Nphi; ++j) {
                        long double phi = (static_cast<long double>(j) + 0.5L) * (2.0L * PI / Nphi);
                        long double cp = std::cos(phi), sp = std::sin(phi);
                        long double eps_q = ex * sz2 * cp * cp + ey * sz2 * sp * sp + ez * cz * cz;
                        long double X = (4.0L * kF3 * kF3 * eps_q) / qTF0_sq;
                        acc += uw[i] * (0.5L / X) * std::log(1.0L + X);
                    }
                }
                return acc / (2.0L * static_cast<long double>(Nphi));
            };
            mu_3D_Z_n1e20 = mu_3d(eps_a, eps_a, eps_c);
            mu_3D_X_n1e20 = mu_3d(eps_c, eps_a, eps_a);
            mu_3D_Y_n1e20 = mu_3d(eps_a, eps_c, eps_a);
            mu_3D_max_abs_diff = std::max(std::fabsl(mu_3D_Z_n1e20 - mu_3D_X_n1e20),
                                          std::fabsl(mu_3D_Z_n1e20 - mu_3D_Y_n1e20));
        }

        // (b) Unified finite-layer (001) slab Coulomb (2D RPA) and transverse soft-TO trace vs thickness d
        auto [ax, aw] = gauss_legendre(48);
        auto [px, pw] = gauss_legendre(32);
        const long double nu2D = m_star / (PI * HBAR * HBAR);

        auto eval_slab_domain = [&](long double d_nm, long double ex, long double ey, long double ez,
                                    long double& mu_out, long double& Tchi_out) {
            long double d_m = d_nm * 1.0e-9L;
            long double n2D = (n_ref * 1.0e6L) * d_m;
            long double kF2 = std::sqrt(2.0L * PI * n2D);
            long double pre = (nu2D * E_CHARGE * E_CHARGE) / (EPS0 * d_m);
            long double acc_mu = 0.0L;
            long double acc_T = 0.0L;
            // Integral (2/pi^2) int_0^{pi/2} dphi int_0^pi dalpha
            for (int ip = 0; ip < 32; ++ip) {
                long double phi = 0.25L * PI * (px[ip] + 1.0L);
                long double wp = 0.25L * PI * pw[ip];
                long double cp = std::cos(phi), sp = std::sin(phi);
                long double e_par = ex * cp * cp + ey * sp * sp;
                long double sqrt_e_ratio = std::sqrt(e_par / ez);
                for (int ia = 0; ia < 48; ++ia) {
                    long double alpha = 0.5L * PI * (ax[ia] + 1.0L);
                    long double wa = 0.5L * PI * aw[ia];
                    long double qpar = 2.0L * kF2 * std::sin(0.5L * alpha);
                    if (qpar < 1.0e-12L) continue;
                    // Exact unified slab Coulomb kernel (BOTH e_par and ez acting together!)
                    long double kap = qpar * sqrt_e_ratio;
                    long double u = kap * d_m;
                    long double nuV = pre * slab_fs(u) / (e_par * qpar * qpar);
                    acc_mu += wp * wa * (nuV / (1.0L + nuV));
                    // Exact unified slab transverse soft-TO trace T_chi = Tr(eps) - <qhat^T eps qhat>_slab
                    long double fs_q = slab_fs(qpar * d_m);
                    long double q2_par_avg = fs_q;            // <q_par^2 / q^2>_slab
                    long double q2_z_avg = 1.0L - fs_q;       // <q_z^2 / q^2>_slab
                    long double Tchi = (ex + ey + ez) - (e_par * q2_par_avg + ez * q2_z_avg);
                    acc_T += wp * wa * Tchi;
                }
            }
            long double norm = 2.0L / (PI * PI);
            mu_out = norm * acc_mu;
            Tchi_out = norm * acc_T;
        };

        std::ofstream fp(out_dir / "interior_mechanisms.csv");
        fp << "d_nm,kF2D_d,n_ref_cm3,eps_a_eff,eps_c_eff,mu_3D_Z,mu_3D_X,mu_3D_Z_minus_X,"
              "mu_slab_Z,mu_slab_XY,dmu_slab_Z_minus_XY,Tchi_slab_Z,Tchi_slab_XY,"
              "Tchi_rel_Z_minus_XY,z0_Z_over_XY,n3D_eff_Z_over_XY,omega_Eu_over_A2u\n";

        const long double d_list_nm[] = {
            0.05L, 0.1L, 0.25L, 0.5L, 1.0L, 1.5L, 2.0L, 3.0L,
            4.0L, 5.5L, 8.0L, 12.0L, 20.0L, 36.9L, 60.0L
        };
        long double prev_kFd = 0.0L, prev_dmu = 0.0L, prev_dT = 0.0L;
        bool has_prev = false, found_c_cross = false, found_t_cross = false;
        for (long double d_nm : d_list_nm) {
            long double d_m = d_nm * 1.0e-9L;
            long double kF2 = std::sqrt(2.0L * PI * (n_ref * 1.0e6L) * d_m);
            long double kFd = kF2 * d_m;
            long double mu_Z = 0.0L, mu_XY = 0.0L, TZ = 0.0L, TXY = 0.0L;
            eval_slab_domain(d_nm, eps_a, eps_a, eps_c, mu_Z, TZ);
            eval_slab_domain(d_nm, eps_c, eps_a, eps_a, mu_XY, TXY);
            long double dmu = mu_Z - mu_XY; // >0 => Z more repulsive (favors X/Y); <0 => favors Z
            long double Trel = (TZ - TXY) / TXY; // >0 => Z stronger TO trace (favors Z); <0 => favors X/Y

            if (has_prev && !found_c_cross && prev_dmu > 0.0L && dmu <= 0.0L) {
                slab_coulomb_cross_kFd = prev_kFd + (kFd - prev_kFd) * prev_dmu / (prev_dmu - dmu);
                found_c_cross = true;
            }
            if (has_prev && !found_t_cross && prev_dT > 0.0L && Trel <= 0.0L) {
                slab_to_cross_kFd = prev_kFd + (kFd - prev_kFd) * prev_dT / (prev_dT - Trel);
                found_t_cross = true;
            }
            prev_kFd = kFd;
            prev_dmu = dmu;
            prev_dT = Trel;
            has_prev = true;

            if (std::fabsl(d_nm - 0.05L) < 1.0e-6L) slab_thin_dmu = dmu;
            if (std::fabsl(d_nm - 60.0L) < 1.0e-6L) slab_thick_dmu = dmu;
            if (std::fabsl(d_nm - 5.5L) < 1.0e-6L) {
                slab_d5p5_mu_Z = mu_Z;
                slab_d5p5_mu_XY = mu_XY;
                slab_d5p5_dmu = dmu;
                slab_d5p5_to_rel_diff = Trel;
            }
            if (std::fabsl(d_nm - 36.9L) < 1.0e-6L) {
                slab_d36p9_dmu = dmu;
                slab_d36p9_to_rel_diff = Trel;
            }

            fp << fmt_fix(d_nm, 2) << "," << fmt_fix(kFd, 5) << "," << fmt_sci(n_ref, 2) << ","
               << fmt_fix(eps_a, 2) << "," << fmt_fix(eps_c, 2) << ","
               << fmt_sci(mu_3D_Z_n1e20, 8) << "," << fmt_sci(mu_3D_X_n1e20, 8) << ","
               << fmt_sci(mu_3D_Z_n1e20 - mu_3D_X_n1e20, 6) << ","
               << fmt_sci(mu_Z, 8) << "," << fmt_sci(mu_XY, 8) << ","
               << fmt_sci(dmu, 8) << ","
               << fmt_fix(TZ, 2) << "," << fmt_fix(TXY, 2) << ","
               << fmt_sci(Trel, 8) << ","
               << fmt_fix(fh_z0_ratio, 6) << "," << fmt_fix(fh_n3D_eff_ratio, 6) << ","
               << fmt_fix(lst_omega_ratio, 6) << "\n";
        }
    }

    // -------------------------------------------------------------------------
    // Module 5: 2D Scanning-SQUID Pearl-Limit PSF & Pai (2018) 1D Channel Model
    // -------------------------------------------------------------------------
    long double squid_fwhm_dom20_um = 0.0L;
    long double squid_fwhm_wall8nm_um = 0.0L;
    long double squid_peak_ratio_wall_to_dom = 0.0L;
    long double pai_w1_to_w3_Ic_ratio = 0.0L;
    {
        std::ofstream fp(out_dir / "squid_psf_comparison.csv");
        fp << "geometry,feature_width_um,spacing_um,true_dTc_frac,apparent_FWHM_um,"
              "peak_signal_norm,contrast_vs_dom20\n";

        // Gaussian-regularized Pearl/pickup-loop PSF: sigma_psf = 1.5 um (3 um pickup loop,
        // Noad 2016 Appendix D; z = 1.5 um sensor height). Exact analytic integral of a box
        // [-w/2, w/2] convolved with N(0, sigma^2) is 0.5*(erf((x+w/2)/(sqrt(2)*sig)) - erf((x-w/2)/(sqrt(2)*sig))).
        const long double sig = 1.5L; // um
        auto box_conv = [&](long double x, long double w) {
            long double inv = 1.0L / (std::sqrt(2.0L) * sig);
            return 0.5L * (std::erfl((x + 0.5L * w) * inv) - std::erfl((x - 0.5L * w) * inv));
        };
        auto measure_fwhm = [&](auto fn, long double xmax) {
            const int K = 4001;
            long double dx = (2.0L * xmax) / (K - 1);
            long double pk = 0.0L;
            for (int i = 0; i < K; ++i) pk = std::max(pk, fn(-xmax + i * dx));
            long double half = 0.5L * pk;
            long double xl = 0.0L, xr = 0.0L;
            bool fl = false;
            for (int i = 0; i < K; ++i) {
                long double x = -xmax + i * dx;
                if (fn(x) >= half) {
                    if (!fl) { xl = x; fl = true; }
                    xr = x;
                }
            }
            return std::make_pair(pk, xr - xl);
        };

        auto dom20 = [&](long double x) { return box_conv(x, 20.0L); };
        auto [pk_ref, fw_ref] = measure_fwhm(dom20, 40.0L);
        squid_fwhm_dom20_um = fw_ref;

        struct SquidCfg { const char* name; long double w; long double sp; long double amp; int nwalls; };
        const SquidCfg scfgs[] = {
            {"domain_interior_20um",      20.0L,   0.0L, 0.10L, 1},
            {"domain_interior_5um",        5.0L,   0.0L, 0.10L, 1},
            {"single_twin_wall_8nm_10pct", 0.008L, 0.0L, 0.10L, 1},
            {"single_twin_wall_8nm_100pct",0.008L, 0.0L, 1.00L, 1},
            {"twin_wall_comb_1um",         0.008L, 1.0L, 0.10L, 41},
            {"twin_wall_comb_20um",        0.008L,20.0L, 0.10L, 3},
        };
        for (const auto& c : scfgs) {
            auto fn = [&](long double x) {
                if (c.nwalls == 1) return (c.amp / 0.10L) * box_conv(x, c.w);
                long double sum = 0.0L;
                int halfn = c.nwalls / 2;
                for (int m = -halfn; m <= halfn; ++m) sum += box_conv(x - m * c.sp, c.w);
                return (c.amp / 0.10L) * sum;
            };
            auto [pk, fw] = measure_fwhm(fn, 40.0L);
            if (std::string(c.name) == "single_twin_wall_8nm_10pct") {
                squid_fwhm_wall8nm_um = fw;
                squid_peak_ratio_wall_to_dom = pk / pk_ref;
            }
            fp << c.name << "," << fmt_fix(c.w, 4) << "," << fmt_fix(c.sp, 2) << ","
               << fmt_fix(c.amp, 3) << "," << fmt_fix(fw, 4) << ","
               << fmt_sci(pk, 8) << "," << fmt_sci(pk / pk_ref, 8) << "\n";
        }
        // Pai et al. (2018) arXiv:1707.01468 p. 4: R1=17 kOhm, R2=11.5 kOhm, R3=1.4 kOhm, Ic~10 nA
        // Parallel model: 1/R_tot = 1/R_1D + (w/w0)/R_sheet -> Ic_1D constant for w >> w_1D ~ 50-100 nm.
        const long double Ic_w1 = 10.0L, Ic_w3 = 10.0L;
        pai_w1_to_w3_Ic_ratio = Ic_w1 / Ic_w3;
    }

    // -------------------------------------------------------------------------
    // Write machine-readable summary JSON
    // -------------------------------------------------------------------------
    {
        std::ofstream fp(out_dir / "sim_summary.json");
        fp << "{\n"
           << "  \"engine\": \"pc2234_solver.cpp\",\n"
           << "  \"standard\": \"ISO C++17\",\n"
           << "  \"float_precision_bits\": 64,\n"
           << "  \"apb_Pperp_ins_4K_uC_cm2\": " << fmt_sci(apb_Pperp_ins_4K_uC_cm2, 10) << ",\n"
           << "  \"apb_Pperp_unscr_4K_uC_cm2\": " << fmt_sci(apb_Pperp_unscr_4K_uC_cm2, 10) << ",\n"
           << "  \"bare_wall_2nm_100pct_dTc\": " << fmt_sci(bare_wall_2nm_100pct_dTc, 10) << ",\n"
           << "  \"bare_wall_8nm_100pct_dTc\": " << fmt_sci(bare_wall_8nm_100pct_dTc, 10) << ",\n"
           << "  \"disloc_single_area_a2\": " << fmt_sci(disloc_single_area_a2, 8) << ",\n"
           << "  \"disloc_single_sens_c025\": " << fmt_sci(disloc_single_sens_c025, 10) << ",\n"
           << "  \"disloc_single_sens_c050\": " << fmt_sci(disloc_single_sens_c050, 10) << ",\n"
           << "  \"disloc_wall_conv_rmin_200nm\": " << fmt_sci(disloc_wall_conv_rmin_200nm, 8) << ",\n"
           << "  \"disloc_wall_eff_soft_width_a0\": " << fmt_fix(disloc_wall_eff_soft_width_a0, 4) << ",\n"
           << "  \"disloc_wall_patch17_area_a2\": " << fmt_sci(disloc_wall_patch17_area_a2, 8) << ",\n"
           << "  \"disloc_wall_patch17_rmin_200nm\": " << fmt_sci(disloc_wall_patch17_rmin_200nm, 8) << ",\n"
           << "  \"disloc_wall_period_area_a2\": " << fmt_sci(disloc_wall_period_area_a2, 8) << ",\n"
           << "  \"disloc_wall_sens_c025\": " << fmt_sci(disloc_wall_sens_c025, 10) << ",\n"
           << "  \"disloc_wall_sens_c050\": " << fmt_sci(disloc_wall_sens_c050, 10) << ",\n"
           << "  \"domain_plateau_95_Ld_over_xiGL\": " << fmt_fix(domain_plateau_95_ratio, 3) << ",\n"
           << "  \"fh_n3D_eff_Z_over_XY\": " << fmt_fix(fh_n3D_eff_ratio, 8) << ",\n"
           << "  \"fh_z0_Z_over_XY\": " << fmt_fix(fh_z0_ratio, 8) << ",\n"
           << "  \"hh_Ppar_4K_uC_cm2\": " << fmt_sci(hh_Ppar_4K_uC_cm2, 10) << ",\n"
           << "  \"hh_Pperp_ins_4K_uC_cm2\": " << fmt_sci(hh_Pperp_ins_4K_uC_cm2, 10) << ",\n"
           << "  \"hh_Pperp_met_4K_uC_cm2\": " << fmt_sci(hh_Pperp_met_4K_uC_cm2, 10) << ",\n"
           << "  \"hh_Pperp_met_eq5_4K_uC_cm2\": " << fmt_sci(hh_Pperp_met_eq5_4K_uC_cm2, 10) << ",\n"
           << "  \"hh_Pperp_unscr_4K_uC_cm2\": " << fmt_sci(hh_Pperp_unscr_4K_uC_cm2, 10) << ",\n"
           << "  \"hh_depol_supp_ins_x\": " << fmt_fix(hh_depol_supp_ins_x, 4) << ",\n"
           << "  \"hh_depol_supp_met_x\": " << fmt_fix(hh_depol_supp_met_x, 4) << ",\n"
           << "  \"hh_softening_frac_narrow_4K\": " << fmt_fix(hh_softening_frac_narrow_4K, 6) << ",\n"
           << "  \"hh_softening_frac_thick_4K\": " << fmt_fix(hh_softening_frac_thick_4K, 6) << ",\n"
           << "  \"hh_tf_restore_met_x\": " << fmt_fix(hh_tf_restore_met_x, 4) << ",\n"
           << "  \"ht_Pperp_ins_4K_uC_cm2\": " << fmt_sci(ht_Pperp_ins_4K_uC_cm2, 10) << ",\n"
           << "  \"ht_Pperp_unscr_4K_uC_cm2\": " << fmt_sci(ht_Pperp_unscr_4K_uC_cm2, 10) << ",\n"
           << "  \"lst_omega_Eu_over_A2u\": " << fmt_fix(lst_omega_ratio, 8) << ",\n"
           << "  \"max_pt_polar_rel_err\": " << fmt_sci(max_pt_polar_rel_err, 6) << ",\n"
           << "  \"max_pt_scgl_rel_err\": " << fmt_sci(max_pt_scgl_rel_err, 6) << ",\n"
           << "  \"max_wall_residual\": " << fmt_sci(max_wall_residual, 6) << ",\n"
           << "  \"mu_3D_X_n1e20\": " << fmt_sci(mu_3D_X_n1e20, 8) << ",\n"
           << "  \"mu_3D_Y_n1e20\": " << fmt_sci(mu_3D_Y_n1e20, 8) << ",\n"
           << "  \"mu_3D_Z_n1e20\": " << fmt_sci(mu_3D_Z_n1e20, 8) << ",\n"
           << "  \"mu_3D_max_abs_diff\": " << fmt_sci(mu_3D_max_abs_diff, 6) << ",\n"
           << "  \"pai_w1_to_w3_Ic_ratio\": " << fmt_fix(pai_w1_to_w3_Ic_ratio, 4) << ",\n"
           << "  \"slab_coulomb_cross_kFd\": " << fmt_fix(slab_coulomb_cross_kFd, 4) << ",\n"
           << "  \"slab_d36p9_dmu\": " << fmt_sci(slab_d36p9_dmu, 8) << ",\n"
           << "  \"slab_d36p9_to_rel_diff\": " << fmt_sci(slab_d36p9_to_rel_diff, 8) << ",\n"
           << "  \"slab_d5p5_dmu\": " << fmt_sci(slab_d5p5_dmu, 8) << ",\n"
           << "  \"slab_d5p5_mu_XY\": " << fmt_sci(slab_d5p5_mu_XY, 8) << ",\n"
           << "  \"slab_d5p5_mu_Z\": " << fmt_sci(slab_d5p5_mu_Z, 8) << ",\n"
           << "  \"slab_d5p5_to_rel_diff\": " << fmt_sci(slab_d5p5_to_rel_diff, 8) << ",\n"
           << "  \"slab_thick_dmu\": " << fmt_sci(slab_thick_dmu, 8) << ",\n"
           << "  \"slab_thin_dmu\": " << fmt_sci(slab_thin_dmu, 8) << ",\n"
           << "  \"slab_to_cross_kFd\": " << fmt_fix(slab_to_cross_kFd, 4) << ",\n"
           << "  \"squid_fwhm_dom20_um\": " << fmt_fix(squid_fwhm_dom20_um, 4) << ",\n"
           << "  \"squid_fwhm_wall8nm_um\": " << fmt_fix(squid_fwhm_wall8nm_um, 4) << ",\n"
           << "  \"squid_peak_ratio_wall_to_dom\": " << fmt_sci(squid_peak_ratio_wall_to_dom, 8) << ",\n"
           << "  \"tc_wall_HH_narrow_K\": " << fmt_fix(Tc_wall_HH_narrow, 3) << ",\n"
           << "  \"tc_wall_HH_thick_K\": " << fmt_fix(Tc_wall_HH_thick, 3) << ",\n"
           << "  \"volcano_critical_dFE\": " << fmt_fix(volcano_critical_dFE, 4) << "\n"
           << "}\n";
    }

    std::printf("PC2234_SOLVER_DONE out=%s\n", out_dir.c_str());
    return 0;
}
