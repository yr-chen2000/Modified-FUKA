#include <bitset>
#include "./margherita.hh"

#ifndef COLD_MITBAG_HH
#define COLD_MITBAG_HH

namespace Kadath {
namespace Margherita {

class Cold_MITBag {
 public:
  typedef std::bitset<2> error_t;

  // Quark stars do not need the delta = p/rho regularization
  // because at the stellar surface P=0 but rho != 0
  static constexpr bool use_delta_regularization = false;

  // minimum enthalpy at the surface (h > 1 for MIT bag model)
  static double hmin;

 public:
  // General definitions for cold EOS

  static inline double dpress_cold_drho__rho(double &rho, error_t &error);

  static inline double press_cold_eps_cold__rho(double &eps_cold, double &rho,
                                                error_t &error);

  static inline double rho__press_cold(double &press_cold, error_t &error);
  static inline double rho__h_cold(double &h_cold, error_t &error);
  static inline double rho_energy_dedp__press_cold(double &energy, double &dedp,
         double &press, error_t &error);

  // MIT bag model parameter
  static double Bag;

  // Derived constants (computed from Bag during setup)
  static double K;       // K = (1/(256*Bag))^(1/3)
  static double rhomin;  // minimum density at stellar surface where P=0

  // Linear (Zdunik 2000, A&A 359, 311) form, P = cs2 (e - e_surface), selected
  // by "cs2:" in the EOS file. rhomin / hmin then hold rho_s / h_s. The MIT bag
  // model is the special case cs2 = 1/3, e_surface = 4 B, h_s = 1.
  static bool linear;
  static double cs2;
  static double e_surface;  // surface energy density (geometrised)

  // Interacting quark matter (Zhang & Mann 2021, PRD 103, 063018), selected by a
  // "lambda2:" entry after "Bag:" in the EOS file:
  //   P = (e - 4B)/3 + a (x - 1),   a = 4 lambda^2 / (9 pi^2),
  //   x = sqrt(1 + 3 pi^2 (e - B) / lambda^2)   (lambda2 = lambda^2 as an energy density).
  // In terms of x: e = B + (3a/4)(x^2 - 1), P = -B + (a/4)(x + 5)(x - 1), e + P = a (x - 1)(x + 2),
  // and d ln h = dP / (e + P) gives h ∝ sqrt(x - 1). The rest-mass normalisation is chosen
  // so that h = 1 at the surface (P = 0, x = x_s):
  //   h = sqrt((x - 1)/(x_s - 1)),   rho = (e + P)/h,   so rho_s = e_s, eps_s = 0.
  // lambda2 -> 0 reduces to the MIT bag model above.
  static bool zm;
  static double lambda2;
  static double zm_a;   // 4 lambda^2 / (9 pi^2)
  static double zm_xs;  // x at the surface, -2 + sqrt(9 + 4B/a)

  // Zhang-Mann helpers: x from h, rho, P, and the thermodynamic quantities at x
  static inline double zm_x__h(double h);
  static inline double zm_x__rho(double rho);
  static inline double zm_x__press(double press);
  static inline double zm_press__x(double x);
  static inline double zm_energy__x(double x);
  static inline double zm_h__x(double x);
  // d(dHdlnrho)/dh with dHdlnrho = (dP/drho) / h: -4 (x_s - 1) h / (3 x^2) for Zhang-Mann
  // (dHdlnrho = c_s^2 = (x + 2) / (3 x)), zero for the pure bag (1/3) and the linear form (a)
  static inline double ddHdlnrho_dh(double h);
  static inline double zm_rho__x(double x);
};
}
}
#endif
