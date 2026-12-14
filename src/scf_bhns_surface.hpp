// Pull a star-shaped surface back to the original surface-fitted grid.
// X = c + (1 + F)(q - c), F = window(xi) * a(theta,phi).
// The window and its first derivative match on both sides of every interface.
#pragma once
#include <array>
#include <map>
#include <string>
#include <vector>
#include "Solvers/bhns_xcts/bhns_xcts_solver.hpp"

namespace bhns_full {
using std::string;

inline Kadath::Scalar surface_window(const Kadath::Space_bhns& sp) {
  Kadath::Scalar window(sp);
  window = 0.;
  for (int d : {sp.ADAPTEDNS, sp.ADAPTEDNS + 1}) {
    auto& v = window.set_domain(d);
    v.allocate_conf();
    const auto xi = sp.get_domain(d)->get_coloc(1);
    Kadath::Index index(sp.get_domain(d)->get_nbr_points());
    do {
      double t = (1. + xi(index(0))) / 2.;
      if (d != sp.ADAPTEDNS) t = 1. - t;
      v.set(index) = t * t * (3. - 2. * t);
    } while (index.inc());
  }
  window.std_base();
  return window;
}

struct Equations {
  Kadath::System_of_eqs& sys;
  int domain;
  void define(const string& lhs, const string& rhs) const {
    sys.add_def(domain, (lhs + " = " + rhs).c_str());
  }
};

struct PhysicalDerivatives {
  Equations q;
  bool warped;
  void geometry() const {
    if (!warped) return;
    q.define("disp", "window*shape");
    q.define("stretch", "1.+disp");
    q.define("gradf_j", "D_j disp");
    q.define("radjac", "stretch+rns^j*gradf_j");
    q.define("voljac", "stretch^2*radjac");
    q.define("map^jl", "(f^jl-gradf^j*rns^l/radjac)/stretch");
  }
  void diff(const string& name, const string& source, const string& in, const string& index,
            const string& out) const {
    if (warped) {
      q.define("raw" + name + "_l" + in, "D_l " + source + in);
      q.define(name + out, "map" + index + "^l*raw" + name + "_l" + in);
    } else {
      q.define(name + out, "D" + index + " " + source + in);
    }
  }
};

// Thermodynamics and Newton slopes at the local physical enthalpy.
template <class Eos>
struct MatterTable {
  struct Entry {
    int eos_version = -1;
    bool interpolant = false;
    double H = 0.;
    std::array<double, 5> value{}, slope{};
  };
  static auto& entries() {
    static std::map<int, std::vector<Entry>> cache;
    return cache;
  }
  static void fill(Entry& e, double H, bool interpolant) {
    if (e.eos_version == eos_cache_version() && H == e.H && interpolant == e.interpolant) return;
    e.eos_version = eos_cache_version();
    e.interpolant = interpolant;
    e.H = H;
    const double h = std::exp(H);
    typename Eos::error_t err;
    double query = h, eps = 0., rho = Eos::rho__h_cold(query, err);
    const double p = Eos::press_cold_eps_cold__rho(eps, rho, err);
    const double dp = Eos::dpress_cold_drho__rho(rho, err);
    // The cold table interpolates log(p) and log(eps + shift) linearly
    // in log(rho). Differentiate that very interpolant, including the
    // enthalpy inversion. At a table endpoint the EOS clamps density.
    const auto slopes = Eos::lintp.get_derivative(std::log(rho), Eos::EPS, Eos::PRESS);
    const double gp = slopes[Eos::PRESS];
    const double dh_dt = (eps + Eos::energy_shift) * slopes[Eos::EPS] + (p / rho) * (gp - 1.);
    const double dt_dH = query == h ? h / dh_dt : 0.;
    // Divide the continuity equation by rho/c, with c=(dh/dlnrho)/h.
    // Outside the interpolant density is constant, so only div(F) remains.
    const double ge = slopes[Eos::EPS];
    const double d2h_dt2 = (eps + Eos::energy_shift) * ge * ge + (p / rho) * (gp - 1.) * (gp - 1.);
    const double cs = (interpolant ? dh_dt : dp) / h;
    const double dcs = interpolant ? d2h_dt2 * dt_dH / h - cs : cs * ((gp - 1.) * dt_dH - 1.);
    e.value = {h, rho, p, cs, query == h ? 1. : 0.};
    e.slope = {h, rho * dt_dH, p * gp * dt_dH, dcs, 0.};
  }
  template <int quantity>
  static Kadath::Term_eq apply(const Kadath::Term_eq& input, Kadath::Param* param) {
    const int d = input.get_dom();
    const auto& H = input.get_val_t()()(d);
    const auto* tangent = input.get_p_der_t();
    Kadath::Scalar value(input.get_val_t(), false), derivative(value, false);
    auto& y = value.set_domain(d);
    auto& dy = derivative.set_domain(d);
    y.allocate_conf();
    const bool live = tangent && !(*tangent)()(d).check_if_zero();
    if (live) dy.allocate_conf();
    else dy.set_zero();
    const auto dims = H.get_domain()->get_nbr_points();
    auto& cache = entries()[d];
    cache.resize(dims(0) * dims(1) * dims(2));
    Kadath::Index index(dims);
    size_t i = 0;
    do {
      Entry& entry = cache[i++];
      fill(entry, H.check_if_zero() ? 0. : H(index), param->get_int() != 0);
      y.set(index) = entry.value[quantity];
      if (live) dy.set(index) = entry.slope[quantity] * (*tangent)()(d)(index);
    } while (index.inc());
    y.std_base();
    if (live) dy.std_base();
    return tangent ? Kadath::Term_eq(d, value, derivative) : Kadath::Term_eq(d, value);
  }
  static void register_ops(Kadath::System_of_eqs& s, Kadath::Param& p) {
    s.add_ope("enthalpy", &apply<0>, &p);
    s.add_ope("density", &apply<1>, &p);
    s.add_ope("pressure", &apply<2>, &p);
    s.add_ope("cscoef", &apply<3>, &p);
    s.add_ope("activeh", &apply<4>, &p);
  }
};
}  // namespace bhns_full
