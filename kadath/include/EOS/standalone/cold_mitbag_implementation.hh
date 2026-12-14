#ifndef COLD_MITBAG_IMPLEMENTATION_HH
#define COLD_MITBAG_IMPLEMENTATION_HH

#include "cold_mitbag.hh"
#include <cmath>

namespace Kadath {
namespace Margherita {

// MIT bag model EOS for quark matter:
//   P = K * rho^(4/3) - B
//   eps = 3*K * rho^(1/3) + B/rho - 1
//   h = 4*K * rho^(1/3)
// where K = (1/(256*B))^(1/3) and B is the bag constant.
//
// Linear (Zdunik) form, P = a (e - e_s), constant sound speed c_s^2 = a:
//   rho = rho_s (h / h_s)^(1/a),   P = a e_s ((rho/rho_s)^(1+a) - 1) / (1+a),
//   e = e_s + P / a,   eps = e / rho - 1,   dP/drho = a h.
//
// Zhang-Mann interacting quark matter (see cold_mitbag.hh), with y = sqrt(x - 1):
//   h = y / y_s,   rho = a y_s y (y^2 + 3),   dP/drho = c_s^2 h,   c_s^2 = (x + 2) / (3 x).
// rho -> x solves the cubic y^3 + 3 y - rho / (a y_s) = 0 (Cardano, one real root).

// Below the surface (h < h_s, rho < rho_s) rho(h), P(rho) and eps(rho) are continued analytically
// (P < 0 there) down to h = h_s / 2 and clamped only beyond: a clamp at h_s itself made the
// residual non-differentiable at every surface collocation point (Jacobian off by a factor 2
// there, Newton only linear at the end). Nothing changes at a solution (h >= h_s in the stars).

inline double Cold_MITBag::zm_h__x(double x) { return std::sqrt((x - 1.0) / (zm_xs - 1.0)); }
inline double Cold_MITBag::zm_x__h(double h) { return 1.0 + (zm_xs - 1.0) * h * h; }
inline double Cold_MITBag::ddHdlnrho_dh(double h) {
  if (!zm) return 0.0;
  const double x = zm_x__h(h);
  return -4.0 * (zm_xs - 1.0) * h / (3.0 * x * x);
}
inline double Cold_MITBag::zm_press__x(double x) { return -Bag + 0.25 * zm_a * (x + 5.0) * (x - 1.0); }
inline double Cold_MITBag::zm_energy__x(double x) { return Bag + 0.75 * zm_a * (x * x - 1.0); }
inline double Cold_MITBag::zm_x__press(double press) {
  return -2.0 + std::sqrt(9.0 + 4.0 * (press + Bag) / zm_a);
}
inline double Cold_MITBag::zm_rho__x(double x) {
  // (e + P) / h = a (x - 1)(x + 2) / h
  const double y = std::sqrt(x - 1.0);
  return zm_a * std::sqrt(zm_xs - 1.0) * y * (x + 2.0);
}
inline double Cold_MITBag::zm_x__rho(double rho) {
  const double r = rho / (zm_a * std::sqrt(zm_xs - 1.0));
  const double u = std::cbrt(0.5 * r + std::sqrt(0.25 * r * r + 1.0));
  const double y = u - 1.0 / u;
  return 1.0 + y * y;
}

inline double
Cold_MITBag::press_cold_eps_cold__rho(double &eps_cold, double &rho,
                                      error_t &error) {
  if (rho <= 0.1 * rhomin) {
    error[0] = true;
    eps_cold = linear ? hmin - 1.0 : 0.0;  // P = 0 at the surface: h_s = 1 + eps
    return 0.0;
  }

  if (zm) {
    const double x = zm_x__rho(rho);
    eps_cold = zm_energy__x(x) / rho - 1.0;
    return zm_press__x(x);
  }

  if (linear) {
    const double press = cs2 * e_surface * (std::pow(rho / rhomin, 1.0 + cs2) - 1.0) / (1.0 + cs2);
    eps_cold = (e_surface + press / cs2) / rho - 1.0;
    return press;
  }

  auto press_cold = K * pow(rho, 4.0 / 3.0) - Bag;
  eps_cold = 3.0 * K * pow(rho, 1.0 / 3.0) + Bag / rho - 1.0;

  return press_cold;
}

inline double Cold_MITBag::dpress_cold_drho__rho(double &rho, error_t &error) {
  if (zm) {  // dP/drho = c_s^2 h
    const double x = zm_x__rho(rho);
    return (x + 2.0) / (3.0 * x) * zm_h__x(x);
  }
  if (linear)  // dP/drho = a h, h = h_s (rho / rho_s)^a
    return cs2 * hmin * std::pow(rho / rhomin, cs2);
  return (4.0 / 3.0) * K * std::pow(rho, 1.0 / 3.0);
}

inline double Cold_MITBag::rho__press_cold(double &press_cold, error_t &error) {
  if (press_cold < 0.0) {
    press_cold = 0.0;
    return rhomin;
  }
  if (zm)
    return zm_rho__x(zm_x__press(press_cold));
  if (linear)
    return rhomin * std::pow(1.0 + (1.0 + cs2) * press_cold / (cs2 * e_surface), 1.0 / (1.0 + cs2));

  auto rho = pow((press_cold + Bag) / K, 3.0 / 4.0);
  return rho;
}

inline double Cold_MITBag::rho__h_cold(double &h_cold, error_t &error) {
  if (h_cold <= 0.5 * hmin) {
    h_cold = hmin;
    return rhomin;
  }
  if (zm)
    return zm_rho__x(zm_x__h(h_cold));
  if (linear)
    return rhomin * std::pow(h_cold / hmin, 1.0 / cs2);

  return pow(h_cold / 4.0 / K, 3.0);
}

inline double
Cold_MITBag::rho_energy_dedp__press_cold(double &energy, double &dedp,
                                          double &press, error_t &error) {
  auto rho = rho__press_cold(press, error);

  double eps;
  press_cold_eps_cold__rho(eps, rho, error);

  auto dpdrho = dpress_cold_drho__rho(rho, error);

  energy = rho * (1.0 + eps);
  auto rhoh = energy + press;

  dedp = rhoh / (dpdrho * rho);

  return rho;
}

// Storage for the (non-template) static members. In the full FUKA build these
// are defined exactly once in src/Utilities/EOS/eos.cpp, so MITBAG_SETUP must
// stay undefined there. A standalone build (e.g. the TOV driver) defines
// MITBAG_SETUP before including this header to obtain its own single copy,
// mirroring how Cold_PWPoly uses PWPOLY_SETUP.
#ifdef MITBAG_SETUP
double Cold_MITBag::Bag;
double Cold_MITBag::K;
double Cold_MITBag::rhomin;
double Cold_MITBag::hmin;
bool Cold_MITBag::linear = false;
double Cold_MITBag::cs2;
double Cold_MITBag::e_surface;
bool Cold_MITBag::zm = false;
double Cold_MITBag::lambda2;
double Cold_MITBag::zm_a;
double Cold_MITBag::zm_xs;
#endif

}
}

#endif
