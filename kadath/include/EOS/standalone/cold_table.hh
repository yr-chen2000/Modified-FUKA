#include <array>
#include <bitset>
#include "./margherita.hh"
#include "./linear_interp.hh"
#include "./spline.hh"

#ifndef COLD_TABLE_HH
#define COLD_TABLE_HH
#define margerita_check_all

namespace Kadath {
namespace Margherita {

template <int extra_vars = 0, template<typename,int> class interp_t = linear_interp_t>
class Cold_Table_t {
 public:
  using error_t = std::bitset<2>;

  // Tabulated hadronic EOS requires delta = p/rho regularization at the stellar surface
  static constexpr bool use_delta_regularization = true;

  using this_interp_t = interp_t<double, 2 + extra_vars>;

  static inline error_t rho_range();

  enum v_index { EPS = 0, PRESS, YE, TEMP, ENTROPY, CS2, NUM_VARS };

  static constexpr double rho_bound = 1e-20;

 private:
  static inline error_t check_range(double &rho);

 public:
  // General definitions for cold EOS

  static inline double dpress_cold_drho__rho(double &rho, error_t &error);

  static inline double press_cold_eps_cold__rho(double &eps_cold, double &rho,
                                                error_t &error);

  static inline double rho__press_cold(double &press_cold, error_t &error);
  static inline double rho__h_cold(double &press_cold, error_t &error);
  static inline double rho_energy_dedp__press_cold(double &energy, double &dedp, double &press,
         error_t &error);

  // Hot Slice capabilities
  // Only used for ID
  static inline std::array<double, 2 + extra_vars> get_extra_quantities(
      double &rho, error_t &error);

  // Specific to Cold_Table
  static double energy_shift;

  static interp_t<double, 2 + extra_vars> lintp;

  static double press_min;
  static double press_max;
  static double rhomin;
  static double rhomax;
  static double hmin;
  static double hmax;

};
}
}
#endif
