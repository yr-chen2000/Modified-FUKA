// Evaluate the fields and their first Taylor coefficients in u=1/r at u=0.
#include "../src/scf_bhns_space.hpp"
#include <array>
#include <cmath>
#include <cstdio>
#include <gsl/gsl_integration.h>
#include <iomanip>
#include <iostream>
#include <limits>
using namespace Kadath;
double eval(const Val_domain &v, const Point &q) {
  if (v.check_if_zero())
    return 0.;
  v.coef();
  return v.get_base().summation(q, v.get_coef());
}
int main(int argc, char **argv) {
  if (argc != 2)
    return 1;
  FILE *f = fopen(argv[1], "rb");
  if (!f)
    return 1;
  bhns_grid::Dataset data(f, bhns_grid::native_header(f), std::nullopt, std::nullopt);
  fclose(f);
  const auto& sp = *data.grid;
  const auto& fields = data.fields;
  const int d = sp.get_nbr_domains() - 1;
  auto compact = dynamic_cast<const Domain_compact *>(sp.get_domain(d));
  if (!compact)
    return 2;
  const double a = compact->get_alpha(), pi = acos(-1.);
  std::cout << std::setprecision(12) << "domain " << d << " inner_radius "
            << -.5 / a << " u=alpha*(xi-1) alpha " << a << "\n";
  const double adm = -compact->integ(fields.p(d).der_r(), OUTER_BC) / (2 * pi);
  const double komar = compact->integ(fields.n(d).der_r(), OUTER_BC) / (4 * pi);
  std::cout << "surface_ADM " << adm << " surface_Komar_lapse " << komar
            << " signed_virial " << (adm - komar) / adm << " absolute_virial "
            << std::abs((adm - komar) / adm) << "\n";
  std::array<const Val_domain *, 5> field = {&fields.p(d), &fields.n(d), &fields.b(1)(d),
                                             &fields.b(2)(d), &fields.b(3)(d)};
  std::vector<Val_domain> du;
  for (auto v : field)
    du.push_back(v->der_var(1) / a);
  auto gauss = gsl_integration_glfixed_table_alloc(32);
  for (double radius : {160., 320., 640., 1280., 2560., 5120., 20480.,
                        std::numeric_limits<double>::infinity()}) {
    const bool inf = std::isinf(radius);
    double pmax = 0, nmax = 0, bmax = 0, b1 = 0, psum = 0, nsum = 0,
           plo = 1e100, phi = -1e100, nlo = 1e100, nhi = -1e100;
    for (int i = 0; i < 32; ++i) {
      double mu, w;
      gsl_integration_glfixed_point(-1., 1., i, &mu, &w, gauss);
      for (int j = 0; j < 64; ++j) {
        Point q(3);
        q.set(1) = 1 + 1 / (a * radius);
        q.set(2) = acos(mu);
        q.set(3) = 2 * pi * (j + .29) / 64;
        auto get = [&](int k) { return eval(*field[k], q); };
        auto coeff = [&](int k) { return eval(du[k], q); };
        const double pp = get(0), nn = get(1);
        pmax = std::max(pmax, fabs(pp - 1));
        nmax = std::max(nmax, fabs(nn - 1));
        double bs = 0, cs = 0;
        for (int k = 0; k < 3; ++k) {
          bs += std::pow(get(2 + k), 2);
          cs += std::pow(coeff(2 + k), 2);
        }
        bmax = std::max(bmax, sqrt(bs));
        b1 = std::max(b1, sqrt(cs));
        const double m =
            inf ? 2 * coeff(0) : 2 * radius * (pp - 1);
        const double k = inf ? -coeff(1) : -radius * (nn - 1);
        psum += w * m / 128;
        nsum += w * k / 128;
        plo = std::min(plo, m);
        phi = std::max(phi, m);
        nlo = std::min(nlo, k);
        nhi = std::max(nhi, k);
      }
    }
    std::cout << "r " << radius << " max_abs_psi-1 " << pmax
              << " max_abs_lapse-1 " << nmax << " max_norm_beta " << bmax
              << " mean_mass_psi " << psum << " mean_mass_lapse " << nsum
              << " angular_spread_mass_psi " << phi - plo
              << " angular_spread_mass_lapse " << nhi - nlo;
    if (inf)
      std::cout << " max_norm_beta_1_over_r_coefficient " << b1
                << " signed_virial_from_1_over_r " << (psum - nsum) / psum;
    else
      std::cout << " r2_max_norm_beta " << bmax * radius * radius;
    std::cout << "\n";
  }
  gsl_integration_glfixed_table_free(gauss);
}
