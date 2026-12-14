#pragma once
#include "standalone/cold_pwpoly.hh"
#include "standalone/cold_pwpoly_implementation.hh"
#include "standalone/cold_mitbag.hh"
#include "standalone/cold_mitbag_implementation.hh"
#include "standalone/cold_table.hh"
#include "standalone/cold_table_implementation.hh"
#include "standalone/setup_polytrope.cc"
#include "standalone/setup_mitbag.cc"
#include "standalone/setup_cold_table.cc"
#include "name_tools.hpp"
#include <string>
#include <array>
#include <cstdlib>
#include <cstring>
#include <map>
#include <type_traits>
#include <vector>

#include <val_domain.hpp>
#include <term_eq.hpp>
#include <scalar.hpp>

using namespace Kadath;

/** 
 * The various hydrodynamic quantities that can be obtained from this
 * interface for a given EOS
 */
enum eos_var_t { PRESSURE, EPSILON, DENSITY, DHDRHO };

/**
 * This interface provides the user defined OPEs to provide hydrodynamic quantities as a function
 * of the specific enthalpy (\b h) to the Kadath System_of_eqs framework.\n 
 * The equation of state is managed by a modified, standalone version of Margherita: 
 * https://github.com/fil-grmhd/Margherita-EOS
 *
 * @tparam eos Margherita EOS type (e.g. Cold_PWPoly)
 * @tparam var EOS variable to update when action() is executed. see eos_var_t
 */
/**
 * Surface_h<eos>::value(): specific enthalpy at the stellar surface, where the pressure
 * vanishes: eos::hmin where the EOS defines it (tables: the lowest density of the table;
 * quark matter: the finite surface density), 1 for a polytrope.
 */
template <class eos, class = void> struct Surface_h { static double value() { return 1.; } };
template <class eos> struct Surface_h<eos, std::void_t<decltype(eos::hmin)>> { static double value() { return eos::hmin; } };

/**
 * EOS_point_cache: the per-point EOS quantities at the enthalpy values of a domain, kept for
 * the last values seen there. A Jacobian column evaluates the EOS operators at the same h as
 * the previous one (only dh changes): the quantities are reused for bitwise identical h and
 * computed with the same calls in the same order, so every result is identical.
 */
// bumped by every EOS::init: a cache entry made with other EOS parameters is never reused
inline int& eos_cache_version() { static int v = 0; return v; }

template <typename eos> struct EOS_point_cache {
  struct Entry {
    int version = -1;
    std::vector<double> h;
    // value path (term_by_term): eps, rho and p after rho__h_cold and press_cold_eps_cold__rho,
    // (1/h) dp/drho after them
    std::vector<double> v_eps, v_rho, v_press, v_dhdrho;
    // variation path (term_by_term_variation): drho = q dh with q = rho / (dp/drho), and the
    // factors of drho for p, eps and (MIT bag) dHdlnrho
    std::vector<double> q, p_fac, eps_fac, dh_fac;
    bool have_value = false, have_variation = false;
  };
  static std::map<int, Entry>& entries() { static std::map<int, Entry> m; return m; }
  // the entry of domain dom for the values of `hv` (configuration space), reset if they changed
  static Entry& get(int dom, const Val_domain& hv) {
    Entry& e = entries()[dom];
    if (e.version != eos_cache_version()) { e = Entry(); e.version = eos_cache_version(); }
    const Index start(hv.get_conf().get_dimensions());
    std::size_t n = 0;
    { Index pos(start); do ++n; while (pos.inc()); }
    thread_local std::vector<double> h;
    h.resize(n);
    { Index pos(start); std::size_t i = 0; do h[i++] = hv(pos); while (pos.inc()); }
    if (e.h.size() != n || std::memcmp(e.h.data(), h.data(), n * sizeof(double)) != 0) {
      e.h = h;
      e.have_value = e.have_variation = false;
    }
    return e;
  }
  static void fill_value(Entry& e) {
    // An Entry reference may survive EOS::init without another call to get().
    if (e.version != eos_cache_version()) { e.have_value = e.have_variation = false; e.version = eos_cache_version(); }
    if (e.have_value) return;
    const std::size_t n = e.h.size();
    e.v_eps.resize(n); e.v_rho.resize(n); e.v_press.resize(n); e.v_dhdrho.resize(n);
    typename eos::error_t err;
    for (std::size_t i = 0; i < n; ++i) {
      double eps_cold = 0.0;
      double h = e.h[i];
      double rho = eos::rho__h_cold(h, err);
      double pressure = eos::press_cold_eps_cold__rho(eps_cold, rho, err);
      e.v_eps[i] = eps_cold; e.v_rho[i] = rho; e.v_press[i] = pressure;
      double rho2 = rho;
      e.v_dhdrho[i] = 1. / h * eos::dpress_cold_drho__rho(rho2, err);
    }
    e.have_value = true;
  }
  static void fill_variation(Entry& e) {
    if (e.version != eos_cache_version()) { e.have_value = e.have_variation = false; e.version = eos_cache_version(); }
    if (e.have_variation) return;
    const std::size_t n = e.h.size();
    e.q.resize(n); e.p_fac.resize(n); e.eps_fac.resize(n); e.dh_fac.resize(n);
    typename eos::error_t err;
    for (std::size_t i = 0; i < n; ++i) {
      double eps_cold = 0.0;
      double h = e.h[i];
      double rho = eos::rho__h_cold(h, err);
      double dpdrho = eos::dpress_cold_drho__rho(rho, err);
      e.q[i] = rho * 1. / dpdrho;
      double rho_p = rho;
      e.p_fac[i] = eos::dpress_cold_drho__rho(rho_p, err);
      double rho_e = rho;
      double pressure = eos::press_cold_eps_cold__rho(eps_cold, rho_e, err);
      e.eps_fac[i] = pressure / pow(rho_e, 2);
      if constexpr (std::is_same<eos, Kadath::Margherita::Cold_MITBag>::value)
        e.dh_fac[i] = eos::ddHdlnrho_dh(h);
      else
        e.dh_fac[i] = 0.;
    }
    e.have_variation = true;
  }
};

template <typename eos, eos_var_t var> class EOS {
private:
  /**
   * EOS::term_by_term_variation
   *
   * calculate the numerical variation of the dependent quantity (var), term by term,
   * as a function of a scalar quantity (currently h).
   *
   * @param [input] dom: domain to update
   * @param [input] so: previous numerical variatioon of the variable field (h)
   * @param [input] scalar: current value of the variable field (h)
   */
  static inline Val_domain term_by_term_variation(int dom, const Val_domain so,
                                                  const Val_domain scalar) {
    if (so.check_if_zero()) {
      return so;
    }
    // need to work in configuration space
    so.coef_i();
    scalar.coef_i();
    Val_domain res(so.get_domain());
    res.allocate_conf();
    Index pos(so.get_conf().get_dimensions());
    // (per-point factors at the current h: EOS_point_cache)
    auto& e = EOS_point_cache<eos>::get(dom, scalar);
    EOS_point_cache<eos>::fill_variation(e);
    std::size_t i = 0;

    do {
      double dh = so(pos);
      double drho = e.q[i] * dh;

      if constexpr (var == EPSILON) {
        res.set(pos) = e.eps_fac[i] * drho;

      } else if constexpr (var == PRESSURE) {
        res.set(pos) = e.p_fac[i] * drho;

      } else if constexpr (var == DENSITY) {
        res.set(pos) = drho;

      } else if constexpr (var == DHDRHO) {
        // dHdlnrho = (dP/drho) / h: constant for the pure MIT bag and the polytrope-like
        // linear form, but not for Zhang-Mann quark matter (c_s^2 = (x+2)/(3x))
        if constexpr (std::is_same<eos, Kadath::Margherita::Cold_MITBag>::value)
          res.set(pos) = e.dh_fac[i] * dh;
        else
          res.set(pos) = 0;
      } else
        std::cerr << "Ill-defined variable in EOS class, please check."
                  << std::endl;
      ++i;
    } while (pos.inc());

    res.set_base() = so.get_base();
    return res;
  }

  /**
   * EOS::term_by_term
   *
   * calculate the value the dependent quantity (var), term by term,
   * as a function of a scalar quantity (currently h).
   *
   * @param [input] dom: domain to update
   * @param [input] so: current value of the variable field (h)
   */
  static inline Val_domain term_by_term(int dom, const Val_domain so) {
    if (so.check_if_zero()) {
      return so;
    }
    // need to work in configuration space
    so.coef_i();
    Val_domain res(so.get_domain());
    res.allocate_conf();
    Index pos(so.get_conf().get_dimensions());
    // (per-point values at this h: EOS_point_cache)
    auto& e = EOS_point_cache<eos>::get(dom, so);
    EOS_point_cache<eos>::fill_value(e);
    std::size_t i = 0;

    do {
      if constexpr (var == EPSILON)
        res.set(pos) = e.v_eps[i];
      else if constexpr (var == DENSITY)
        res.set(pos) = e.v_rho[i];
      else if constexpr (var == PRESSURE)
        res.set(pos) = e.v_press[i];
      else if constexpr (var == DHDRHO) {
        res.set(pos) = e.v_dhdrho[i];
      }
      else
        std::cerr << "Ill-defined variable in EOS class, please check."
                  << std::endl;
      ++i;
    } while (pos.inc());

    res.set_base() = so.get_base();
    return res;
  }

public:
  /**
   * EOS::init
   *
   * initialize the EOS setup before attempting to query the EOS or define OPEs.
   * @param [input] filename: filename of the EOS Table for file describing the polytrope.
   * @param [input] h_cut: specific enthalpy to cut the table with
   * @param [input] interp_pts: number of points to use when interpolating an EOS Table
   */
  static void init(std::string filename = "", const double h_cut = 0.0, const int interp_pts = 2000) {
    ++eos_cache_version();
    using namespace Kadath::Margherita;
    const std::string home_kadath{std::getenv("HOME_KADATH")};

    //if no path is given, we set the default EOS diretory to look for the relevant table/polytrope
    if( filename.rfind("/") == std::string::npos )
      filename = home_kadath + "/eos/" + filename;

    if constexpr (std::is_same<eos, Cold_PWPoly>::value)
      Margherita_setup_polytrope(filename);
    else if constexpr (std::is_same<eos, Cold_MITBag>::value)
      Margherita_setup_mitbag(filename);
    else if constexpr (std::is_same<eos, Cold_Table>::value
                    || std::is_same<eos, Cold_Table_QS>::value)
      setup_Cold_Table(filename, interp_pts, h_cut);
  }

  /**
   * EOS::h_cold__rho
   *
   * compute specific enthalpy from a given density.  Used primarily in analysis codes.
   *
   * @param [input] rho: density
   */
  static double h_cold__rho(double rho) {
    typename eos::error_t err;

    double eps_cold = 0.;
    double pressure = eos::press_cold_eps_cold__rho(eps_cold, rho, err);
    double h = 1. + eps_cold + pressure / rho;

    return h;
  }

  /**
   * EOS::get
   *
   * for a given specific enthalpy, get the dependent quantity(var)
   *
   * @param [input] h: specific enthalpy
   */
  static double get(double h) {
    typename eos::error_t err;

    double eps_cold = 0.0;
    double rho = eos::rho__h_cold(h, err);
    double pressure = eos::press_cold_eps_cold__rho(eps_cold, rho, err);

    if constexpr (var == EPSILON)
      return eps_cold;
    else if constexpr (var == DENSITY)
      return rho;
    else if constexpr (var == PRESSURE)
      return pressure;
  }

  /**
   * EOS::action
   *
   * This is called by the System of equations in order to generate the corresponding
   * Scalar field and its variation based on a definition using a user defined OPE.
   *
   * @param [input] term: term to get information from (i.e. specific enthalpy).
   * @param [input] p: Kadath parameter.  Not used, but required for user defined OPEs
   */
  static Term_eq action(const Term_eq &term, Param *p) {
    Term_eq target(term);

    int dom = term.get_dom();
    if (target.get_type_data() != TERM_T) {
      std::cerr << "EOS only defined with respect for a tensor" << std::endl;
      std::_Exit(EXIT_FAILURE);
    }

    Scalar scalar(target.get_val_t());
    Scalar result(scalar, false);

    Val_domain value(scalar(dom));
    if (value.check_if_zero())
      result.set_domain(dom).set_zero();
    else
      result.set_domain(dom) = EOS::term_by_term(dom, value);

    // Check if a derivative has been defined (has the pointer been initialized)
    // if so, calculate the variance for new value_domain
    if (target.get_p_der_t() != 0x0) {
      Scalar scalar_var(target.get_der_t(), true);
      Scalar result_var(scalar_var, false);

      Val_domain value_var(scalar_var(dom));
      if (value.check_if_zero())
        result_var.set_domain(dom).set_zero();
      else
        result_var.set_domain(dom) =
            EOS::term_by_term_variation(dom, value_var, value);

      return Term_eq(dom, result, result_var);
    } else {
      return Term_eq(dom, result);
    }
  }
};
