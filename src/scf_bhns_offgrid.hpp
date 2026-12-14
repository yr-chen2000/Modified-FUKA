// Pointwise Cartesian checks on the physical fields reconstructed on both
// hemispheres. No equation strings, spectral derivatives or tau projections.
#pragma once
#include "scf_bhns_spin.hpp"
#include "Solvers/bhns_xcts/bhns_xcts_solver.hpp"
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <gsl/gsl_integration.h>
#include <memory>
#include <stdexcept>

namespace bhns_check {
using Vec = std::array<double, 3>;
using Mat = std::array<Vec, 3>;
inline Vec displaced(Vec x, int i, double h) {
  x[i] += h;
  return x;
}
inline double dot(const Vec& a, const Vec& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
struct Sample {
  double psi, lapse, H, phi;
  Vec beta;
  bool fluid;
};

struct Surface {
  const Kadath::Scalar& shape;
  const Kadath::Scalar& window;
  double xc, inner, outer;
};
inline double interpolate(const Kadath::Scalar& s, int d, const Kadath::Point& q) {
  const auto& v = s(d);
  if (v.check_if_zero()) return 0.;
  v.coef();
  return v.get_base().summation(q, v.get_coef());
}

// Invert the radial deformation along the physical ray. The endpoints of the
// two-shell interval and points outside it are fixed by the map.
inline void pull_back(const Kadath::Space_bhns& sp, const Vec& x, const Surface& surface, Kadath::Point& p) {
  const Vec r = {x[0] - surface.xc, x[1], x[2]};
  const double radius = std::sqrt(dot(r, r));
  if (radius <= surface.inner || radius >= surface.outer) return;
  double lo = surface.inner, hi = surface.outer;
  for (int k = 0; k < 47; ++k) {
    const double qradius = (lo + hi) / 2.;
    p.set(1) = surface.xc + qradius * r[0] / radius;
    p.set(2) = qradius * r[1] / radius;
    p.set(3) = qradius * r[2] / radius;
    const int d = sp.get_domain(sp.ADAPTEDNS)->is_in(p) ? sp.ADAPTEDNS : sp.ADAPTEDNS + 1;
    const auto q = sp.get_domain(d)->absol_to_num(p);
    const double a = interpolate(surface.shape, d, q);
    if (qradius * (1. + a * interpolate(surface.window, d, q)) < radius)
      lo = qradius;
    else
      hi = qradius;
  }
}

struct Location {
  int d;
  Kadath::Point q;
};
inline Location locate(const Kadath::Space_bhns& sp, const Vec& x, const Surface* surface) {
  Kadath::Point p(3);
  p.set(1) = x[0];
  p.set(2) = x[1];
  p.set(3) = x[2];
  if (surface) pull_back(sp, x, *surface, p);
  int d = sp.get_nbr_domains() - 1;
  while (d >= 0 && !sp.get_domain(d)->is_in(p)) --d;
  if (d < 0) throw std::runtime_error("Cartesian point outside spectral grid");
  const bool excised = d == sp.BH || d == sp.ADAPTEDBH;
  return {d, excised ? p : sp.get_domain(d)->absol_to_num(p)};
}
template <class Field>
Sample physical_at(const Kadath::Space_bhns& sp, const Field& fields, const Location& pos) {
  const auto& [d, q] = pos;
  if (d == sp.BH || d == sp.ADAPTEDBH) throw std::runtime_error("point inside BH excision");
  auto val = [&](const Kadath::Scalar& s) { return interpolate(s, d, q); };
  return {val(fields.p), val(fields.n), val(fields.H), val(fields.phi),
          {val(fields.b(1)), val(fields.b(2)), val(fields.b(3))}, d <= sp.ADAPTEDNS};
}

template <class Eos, class Sampler>
std::array<double, 4> constraints(Sampler sample, const Vec& x, double h, const Vec& omega, double xc,
                                  double four_pi, const Vec& frame, double orbital, double bernoulli, double orbital_x = 0.) {
  using namespace Kadath::Margherita;
  auto A = [&](const Vec& pos) {
    const auto c = sample(pos);
    Mat db{}, a{};
    double div = 0.;
    for (int j = 0; j < 3; ++j) {
      const auto l = sample(displaced(pos, j, -h)), r = sample(displaced(pos, j, h));
      for (int i = 0; i < 3; ++i) db[j][i] = (r.beta[i] - l.beta[i]) / (2 * h);
      div += db[j][j];
    }
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        a[i][j] = std::pow(c.psi, 6) / (2 * c.lapse) * (db[i][j] + db[j][i] - (i == j ? 2. * div / 3. : 0.));
    return a;
  };
  const Sample c = sample(x);
  const auto a = A(x);
  Vec divA{}, dphi{};
  double lapP = 0., lapNP = 0., aa = 0.;
  for (int j = 0; j < 3; ++j) {
    const Vec l = displaced(x, j, -h), r = displaced(x, j, h);
    const auto left = sample(l), right = sample(r);
    const auto al = A(l), ar = A(r);
    lapP += (left.psi - 2 * c.psi + right.psi) / (h * h);
    lapNP += (left.psi * left.lapse - 2 * c.psi * c.lapse + right.psi * right.lapse) / (h * h);
    dphi[j] = (right.phi - left.phi) / (2 * h);
    for (int i = 0; i < 3; ++i) {
      divA[i] += (ar[i][j] - al[i][j]) / (2 * h);
      aa += a[i][j] * a[i][j];
    }
  }
  double E = 0., S = 0., euler = 0.;
  if (c.fluid) {
    const double enthalpy = std::exp(c.H), rho = EOS<Eos, DENSITY>::get(enthalpy);
    const double pres = EOS<Eos, PRESSURE>::get(enthalpy), p4 = std::pow(c.psi, 4);
    const Vec r = {x[0] - xc, x[1], x[2]};
    const Vec w = {omega[1] * r[2] - omega[2] * r[1], omega[2] * r[0] - omega[0] * r[2],
                   omega[0] * r[1] - omega[1] * r[0]};
    Vec eta;
    for (int i = 0; i < 3; ++i) eta[i] = dphi[i] + p4 * w[i];
    const double w2 = 1. + dot(eta, eta) / (p4 * enthalpy * enthalpy);
    const Vec B = {c.beta[0] + orbital * (-x[1] + frame[1]), c.beta[1] + orbital * (x[0] + frame[0]) - orbital_x * x[2],
                   c.beta[2] + frame[2] + orbital_x * (x[1] - frame[1])};
    Vec V;
    for (int i = 0; i < 3; ++i) V[i] = c.lapse * eta[i] / (p4 * enthalpy * std::sqrt(w2)) - B[i];
    euler = c.lapse * enthalpy / std::sqrt(w2) + dot(dphi, V) - bernoulli;
    E = rho * enthalpy * w2 - pres;
    S = rho * enthalpy * (w2 - 1.) + 3 * pres;
    for (int i = 0; i < 3; ++i)
      divA[i] -= 2 * four_pi * std::pow(c.psi, 10) * rho * std::sqrt(w2) * eta[i] / p4;
  }
  const double curv = aa / (8 * std::pow(c.psi, 7)), p5 = std::pow(c.psi, 5);
  return {lapP + curv + four_pi * p5 * E / 2., lapNP - c.lapse * (7 * curv + four_pi * p5 * (E + 2 * S) / 2.),
          std::sqrt(dot(divA, divA)), euler};
}

// Independent coordinate-sphere integral. Recover curvature from upper and
// lower hemisphere shift samples, using tangential differences along great
// circles and one-sided radial differences on the physical side of excision.
template <class Field>
void sphere_spin(const Kadath::Space_bhns& sp, const Field& fields, int d, bool hole, double xc,
                 double R, const Vec& offset, double ns_mass, double four_pi) {
  const int n_mu = 16, n_phi = 32;
  const double pi = std::acos(-1.), h = R * 2e-4, delta = h / R;
  std::unique_ptr<gsl_integration_glfixed_table, decltype(&gsl_integration_glfixed_table_free)> quad(
      gsl_integration_glfixed_table_alloc(n_mu), &gsl_integration_glfixed_table_free);
  if (!quad) throw std::runtime_error("sphere quadrature allocation failed");
  struct Metric {
    double p, n;
    Vec beta;
  };
  auto read = [&](const Vec& normal, double radius) {
    Kadath::Point p(3);
    p.set(1) = xc + radius * normal[0];
    p.set(2) = radius * normal[1];
    p.set(3) = radius * normal[2];
    const auto q = sp.get_domain(d)->absol_to_num(p);
    auto val = [&](const Kadath::Scalar& f) { return interpolate(f, d, q); };
    return Metric{val(fields.p), val(fields.n),
                  {val(fields.b(1)), val(fields.b(2)), val(fields.b(3))}};
  };
  Vec S{};
  double mirr2 = 0.;
  for (int j = 0; j < n_mu; ++j) {
    double mu, weight;
    gsl_integration_glfixed_point(-1., 1., j, &mu, &weight, quad.get());
    const double st = std::sqrt(1. - mu * mu), darea = R * R * weight * 2. * pi / n_phi;
    for (int k = 0; k < n_phi; ++k) {
      const double ph = (k + .5) * 2. * pi / n_phi, cp = std::cos(ph), sn = std::sin(ph);
      const Vec n = {st * cp, st * sn, mu}, t = {mu * cp, mu * sn, -st}, u = {-sn, cp, 0.};
      const auto m = read(n, R);
      const double dr = hole ? h : -h;
      const auto r1 = read(n, R + dr), r2 = read(n, R + 2 * dr);
      Mat db{};
      for (int i = 0; i < 3; ++i)
        for (int l = 0; l < 3; ++l) db[i][l] = n[l] * (-3 * m.beta[i] + 4 * r1.beta[i] - r2.beta[i]) / (2 * dr);
      for (const Vec& tangent : {t, u}) {
        Vec plus, minus;
        for (int i = 0; i < 3; ++i) {
          plus[i] = n[i] * std::cos(delta) + tangent[i] * std::sin(delta);
          minus[i] = n[i] * std::cos(delta) - tangent[i] * std::sin(delta);
        }
        const auto a = read(plus, R), b = read(minus, R);
        for (int i = 0; i < 3; ++i)
          for (int l = 0; l < 3; ++l) db[i][l] += tangent[l] * (a.beta[i] - b.beta[i]) / (2 * R * delta);
      }
      Vec an{}, lever{};
      const double div = db[0][0] + db[1][1] + db[2][2];
      for (int i = 0; i < 3; ++i) {
        lever[i] = R * n[i] - offset[i];
        for (int l = 0; l < 3; ++l)
          an[i] += std::pow(m.p, 6) / (2 * m.n) * (db[i][l] + db[l][i] - (i == l ? 2. * div / 3. : 0.)) * n[l];
      }
      for (int i = 0; i < 3; ++i) {
        const int a = (i + 1) % 3, b = (i + 2) % 3;
        S[i] += darea * (lever[a] * an[b] - lever[b] * an[a]) / (2 * four_pi);
      }
      mirr2 += darea * std::pow(m.p, 4) / (4 * four_pi);
    }
  }
  const double mass2 = hole ? mirr2 + dot(S, S) / (4 * mirr2) : ns_mass * ns_mass;
  if (!(mass2 > 0.) || !std::isfinite(mass2) || !std::isfinite(dot(S, S)))
    throw std::runtime_error("invalid spin quadrature");
  const char* body = hole ? "BH" : "NS";
  const Vec chi{S[0] / mass2, S[1] / mass2, S[2] / mass2};
  std::cout << body << " finite_difference_chi " << chi[0] << " " << chi[1] << " " << chi[2] << std::endl;
  bhns_spin::print_angles(std::cout, body, "finite_difference_chi", chi);
}

template <class Eos, class Field>
void report(const Kadath::Space_bhns& sp, const Field& fields,
            double xc, double xb, const Vec& omega, double four_pi, const Surface* surface, const Vec& frame,
            double orbital, double bernoulli, double rn, double rb, double orbital_x) {
  const auto sample = [&](const Vec& x) {
    return physical_at(sp, fields, locate(sp, x, surface));
  };
  std::cout << "offgrid reference_radii NS " << rn << " BH " << rb << std::endl;
  std::vector<Vec> north;
  // Eight azimuths and different latitudes on ten spheres in the stellar
  // interior, near zone, interbody region and asymptotic region.
  auto sphere = [&](double cx, double r) {
    for (int i = 0; i < 8; ++i) {
      const double mu = (i + .5) / 8., theta = i * std::acos(-1.) * (3. - std::sqrt(5.)) + .27;
      const double s = std::sqrt(1. - mu * mu);
      north.push_back({cx + r * s * std::cos(theta), r * s * std::sin(theta), r * mu});
    }
  };
  for (double f : {.28, .62, .86, 1.24}) sphere(xc, rn * f);
  for (double f : {1.18, 1.75}) sphere(xb, rb * f);
  for (double f : {.12, .24, 1.4, 2.7}) sphere((xb + xc) / 2., (xb - xc) * f);
  for (double h : {.015, .0075}) {
    std::array<double, 4> maximum{}, ss{};
    std::array<Vec, 4> worst{};
    int count = 0, fluid_count = 0;
    for (auto point : north)
      for (int sign : {1, -1}) {
        Vec x = point;
        x[2] *= sign;
        std::map<Vec, Sample> stencil;
        auto cached = [&](const Vec& at) {
          const auto it = stencil.find(at);
          if (it != stencil.end()) return it->second;
          return stencil.emplace(at, sample(at)).first->second;
        };
        const auto residual = constraints<Eos>(cached, x, h, omega, xc, four_pi, frame, orbital, bernoulli, orbital_x);
        ++count;
        if (cached(x).fluid) ++fluid_count;
        for (int i = 0; i < (surface ? 4 : 3); ++i) {
          if (!std::isfinite(residual[i])) throw std::runtime_error("nonfinite Cartesian constraint");
          if (std::abs(residual[i]) > maximum[i]) {
            maximum[i] = std::abs(residual[i]);
            worst[i] = x;
          }
          ss[i] += residual[i] * residual[i];
        }
      }
    for (int i = 0; i < (surface ? 4 : 3); ++i) {
      const char* names[] = {"Hamiltonian_XCTS", "lapse_XCTS", "momentum_conformal", "Euler_first_integral"};
      const int n = i == 3 ? fluid_count : count;
      std::cout << "offgrid h " << h << " samples " << n << " " << names[i] << " max_abs " << maximum[i]
                << " rms " << std::sqrt(ss[i] / n) << " worst_xyz " << worst[i][0] << " " << worst[i][1] << " "
                << worst[i][2] << std::endl;
    }
  }
}
}  // namespace bhns_check
