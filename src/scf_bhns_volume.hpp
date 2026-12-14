// Overintegrate the nonlinear EOS source on the two physical hemispheres.
// Radial integration follows the native star domains. The interpolated smooth
// factor contains W, psi^6 and the Jacobian of the additional surface map.
#pragma once
#include "scf_bhns_offgrid.hpp"
#include "scf_split_common.hpp"

namespace bhns_volume {
template <class Eos>
double baryon_mass(const Kadath::Space_bhns& sp, const Kadath::Scalar& enthalpy,
                   const Kadath::Scalar& mass_weight) {
  using namespace Kadath;
  using bhns_check::interpolate;
  const double pi = std::acos(-1.);
  double local = 0.;
  for (int d = sp.NS; d <= sp.ADAPTEDNS; ++d) {
    const Domain* domain = sp.get_domain(d);
    const auto dims = domain->get_nbr_points();
    const int nmu = std::max(12, (dims(1) + 1) / 2 + 2), nphi = std::max(32, 2 * dims(2));
    const int panels = std::max(96, 4 * dims(0));
    std::unique_ptr<gsl_integration_glfixed_table, decltype(&gsl_integration_glfixed_table_free)> angular(
        gsl_integration_glfixed_table_alloc(nmu), &gsl_integration_glfixed_table_free);
    const bool core = d == sp.NS, adapted = d == sp.ADAPTEDNS;
    const double lower = core ? 0. : -1.;
    const double rin = core ? 0. : bco_utils::get_radius(domain, INNER_BC);
    const double rout = bco_utils::get_radius(domain, OUTER_BC);
    const auto& native_radius = domain->get_radius();
    if (adapted) native_radius.coef();
    constexpr double nodes[] = {-.8611363115940526, -.3399810435848563, .3399810435848563, .8611363115940526};
    constexpr double weights[] = {.3478548451374539, .6521451548625461, .6521451548625461, .3478548451374539};
    for (int ray = scf::g_rank; ray < 2 * nmu * nphi; ray += scf::g_nproc) {
      double mu, wmu;
      gsl_integration_glfixed_point(0., 1., (ray / nphi) % nmu, &mu, &wmu, angular.get());
      Point q(3);
      q.set(2) = std::acos(ray / nphi < nmu ? mu : -mu);
      q.set(3) = (ray % nphi + .5) * 2. * pi / nphi;
      q.set(1) = 1.;
      const double outer = adapted ? native_radius.get_base().summation(q, native_radius.get_coef()) : rout;
      const double weight = wmu * (2. * pi / nphi) * (outer - rin) / (2 * panels);
      for (int i = 0; i < panels; ++i) {
        for (int k = 0; k < 4; ++k) {
          const double t = (2 * i + 1. + nodes[k]) / (2 * panels);
          q.set(1) = lower + (1. - lower) * t;
          const double r = rin + (outer - rin) * t;
          const double H = interpolate(enthalpy, d, q);
          const double density = EOS<Eos, DENSITY>::get(std::exp(H));
          local += weight * weights[k] * r * r * density * interpolate(mass_weight, d, q);
        }
      }
    }
  }
  double mass;
  MPI_Allreduce(&local, &mass, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (!std::isfinite(mass) || mass <= 0.) throw std::runtime_error("invalid oversampled baryon mass");
  return mass;
}
}  // namespace bhns_volume
