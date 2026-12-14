#pragma once
/*
 * Precise TOV star of a cold EOS: the structure equations with the log specific enthalpy
 * H = ln h as the variable (Lindblom 1992, ApJ 398, 569), from the centre H_c = ln h_c to
 * the surface H_s = ln h_s (Surface_h, where the pressure vanishes). The surface is the end
 * point of the integration, not searched for, and the EOS is evaluated only inside the
 * star. With x = sqrt(H_c - H) the centre is a regular point:
 *   dr/dx  = 2 x r (r - 2m) / (m + 4 pi r^3 p)
 *   dm/dx  = 4 pi r^2 e dr/dx,   dMb/dx = 4 pi r^2 rho / sqrt(1 - 2m/r) dr/dx
 * (e = rho (1 + eps)). 8th-order adaptive Runge-Kutta (GSL rk8pd); M_ADM = m(R).
 * Tidal deformability: y = r H'/H of the l = 2 static perturbation (Hinderer 2008),
 *   r dy/dr = -(y^2 + y F + r^2 Q),  y(0) = 2,
 *   F = (1 - 4 pi r^2 (e - p)) / (1 - 2m/r),
 *   r^2 Q = 4 pi r^2 (5e + 9p + (e + p) / c_s^2) / (1 - 2m/r) - 6 / (1 - 2m/r)
 *           - 4 ((m + 4 pi r^3 p) / (r (1 - 2m/r)))^2,
 * y(R) less 4 pi R^3 e_s / M for a finite surface density (Damour & Nagar 2009), k2 and
 * Lambda = 2/3 k2 / C^5. Units G = c = Msun = 1.
 */
#include "EOS/EOS.hh"
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_roots.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <stdexcept>
#include <string>

namespace Kadath {
namespace Margherita {

struct TOV_star {
  double hc, rhoc;   // central specific enthalpy and rest-mass density
  double M, Mb;      // gravitational (ADM) and baryon mass
  double R, Riso;    // areal and isotropic radius
  double k2, Lambda; // l = 2 Love number and dimensionless tidal deformability
};

template <class eos_t>
class TOV_enthalpy {
 public:
  explicit TOV_enthalpy(double tol = 1e-13) : tol(tol) {}

  // the star of central enthalpy hc
  TOV_star solve(double hc) const {
    typename eos_t::error_t err;
    double h = hc, eps = 0.;
    double rhoc = eos_t::rho__h_cold(h, err);
    const double pc = eos_t::press_cold_eps_cold__rho(eps, rhoc, err);
    const double ec = rhoc * (1. + eps);
    double Hc = std::log(hc);
    const double Hs = std::log(Surface_h<eos_t>::value());
    if (!(Hc > Hs)) return TOV_star{hc, rhoc, 0., 0., 0., 0., 0., 0.};   // (no star: hc at or below the surface value)
    const double xs = std::sqrt(Hc - Hs);
    // start: r = x / sqrt(k) (1 + O(x^2)), k = 2 pi (e_c + 3 p_c) / 3
    double x = 1e-6 * xs;
    const double r0 = x / std::sqrt(2. * M_PI * (ec + 3. * pc) / 3.);
    double y[4] = {r0, 4. * M_PI / 3. * ec * r0 * r0 * r0, 4. * M_PI / 3. * rhoc * r0 * r0 * r0, 2.};
    gsl_odeiv2_system sys = {&rhs, nullptr, 4, &Hc};
    gsl_odeiv2_driver* d = gsl_odeiv2_driver_alloc_y_new(&sys, gsl_odeiv2_step_rk8pd, x, 0., tol);
    const int status = gsl_odeiv2_driver_apply(d, &x, xs, y);
    gsl_odeiv2_driver_free(d);
    if (status != GSL_SUCCESS) throw std::runtime_error("TOV_enthalpy: integration failed (" + std::to_string(status) + ")");
    const double R = y[0], M = y[1];
    // Love number (density discontinuity at the surface: rho_s (1 + eps_s) at h_s)
    double hs = Surface_h<eos_t>::value(), eps_s = 0.;
    double rho_s = eos_t::rho__h_cold(hs, err);
    eos_t::press_cold_eps_cold__rho(eps_s, rho_s, err);
    const double C = M / R, yR = y[3] - 4. * M_PI * R * R * R * rho_s * (1. + eps_s) / M;
    const double num = 8. / 5. * std::pow(C, 5) * (1. - 2. * C) * (1. - 2. * C) * (2. + 2. * C * (yR - 1.) - yR);
    const double den = 2. * C * (6. - 3. * yR + 3. * C * (5. * yR - 8.))
                     + 4. * C * C * C * (13. - 11. * yR + C * (3. * yR - 2.) + 2. * C * C * (1. + yR))
                     + 3. * (1. - 2. * C) * (1. - 2. * C) * (2. - yR + 2. * C * (yR - 1.)) * std::log(1. - 2. * C);
    const double k2 = num / den;
    return TOV_star{hc, rhoc, M, y[2], R, 0.5 * (R - M + std::sqrt(R * (R - 2. * M))), k2, 2. / 3. * k2 / std::pow(C, 5)};
  }

  // the star of ADM mass M on the neutron-star branch: central densities from rho_lo to
  // rho_hi on a log grid (stars at tolerance 1e-8 to bracket the root); the crossing of M
  // closest below the maximum mass (at low central densities M(rho_c) first decreases: the
  // unstable branch towards white dwarfs)
  TOV_star solve_for_mass(double M, double rho_lo = 1e-5, double rho_hi = 1e-2) const {
    auto star_rho = [&](double lrho) { return solve(EOS<eos_t, DENSITY>::h_cold__rho(std::exp(lrho))); };
    const TOV_enthalpy coarse(1e-8);
    const int n = 40;
    std::vector<double> l(n + 1), m(n + 1);
    for (int i = 0; i <= n; ++i) {
      l[i] = std::log(rho_lo) + (std::log(rho_hi) - std::log(rho_lo)) * i / n;
      m[i] = coarse.solve(EOS<eos_t, DENSITY>::h_cold__rho(std::exp(l[i]))).M;
    }
    const int imax = std::max_element(m.begin(), m.end()) - m.begin();
    if (M > m[imax]) throw std::runtime_error("TOV_enthalpy: M above the maximum mass " + std::to_string(m[imax]));
    int i = imax;
    while (i > 0 && !(m[i - 1] < M && M <= m[i])) --i;
    if (i == 0) throw std::runtime_error("TOV_enthalpy: M below the neutron-star branch");
    const double a = l[i - 1], b = l[i];
    // Brent on ln rho_c
    struct F { const TOV_enthalpy* t; double M; } f{this, M};
    gsl_function fn{[](double lrho, void* p) {
                      auto* f = static_cast<F*>(p);
                      return f->t->solve(EOS<eos_t, DENSITY>::h_cold__rho(std::exp(lrho))).M - f->M;
                    }, &f};
    gsl_root_fsolver* s = gsl_root_fsolver_alloc(gsl_root_fsolver_brent);
    gsl_root_fsolver_set(s, &fn, a, b);
    // (to |M - target| < 1e-13 M: the round-off of a table's inversion rho(h))
    TOV_star star{};
    for (int it = 0; it < 50; ++it) {
      gsl_root_fsolver_iterate(s);
      star = star_rho(gsl_root_fsolver_root(s));
      if (std::fabs(star.M - M) < 1e-13 * M ||
          gsl_root_test_interval(gsl_root_fsolver_x_lower(s), gsl_root_fsolver_x_upper(s), 0., 1e-13) == GSL_SUCCESS) break;
    }
    gsl_root_fsolver_free(s);
    return star;
  }

  double tol;   // relative tolerance of the integration

 private:
  static int rhs(double x, const double y[], double dy[], void* p) {
    typename eos_t::error_t err;
    const double h = std::exp(*static_cast<double*>(p) - x * x);
    double hh = h, eps = 0.;
    double rho = eos_t::rho__h_cold(hh, err);
    const double press = eos_t::press_cold_eps_cold__rho(eps, rho, err);
    double rho_d = rho;
    const double cs2 = eos_t::dpress_cold_drho__rho(rho_d, err) / h;   // dp/de (de = h drho)
    const double r = y[0], m = y[1], e = rho * (1. + eps), f = 1. - 2. * m / r;
    const double drdx = 2. * x * r * (r - 2. * m) / (m + 4. * M_PI * r * r * r * press);
    dy[0] = drdx;
    dy[1] = 4. * M_PI * r * r * e * drdx;
    dy[2] = 4. * M_PI * r * r * rho / std::sqrt(f) * drdx;
    const double F = (1. - 4. * M_PI * r * r * (e - press)) / f;
    const double g = (m + 4. * M_PI * r * r * r * press) / (r * f);
    const double r2Q = 4. * M_PI * r * r * (5. * e + 9. * press + (e + press) / cs2) / f - 6. / f - 4. * g * g;
    dy[3] = -(y[3] * y[3] + y[3] * F + r2Q) / r * drdx;
    return GSL_SUCCESS;
  }
};

}  // namespace Margherita
}  // namespace Kadath
