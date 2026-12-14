#pragma once
#include <array>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace bhns_spin {
using Components = std::array<double, 3>;
struct Spherical {
  double magnitude, theta_deg, phi_deg;
};
inline const double radians_per_degree = std::acos(-1.) / 180.;

inline Components cartesian(const Spherical& spin) {
  if (!std::isfinite(spin.magnitude) || spin.magnitude < 0.)
    throw std::invalid_argument("spin magnitude must be finite and nonnegative");
  if (!std::isfinite(spin.theta_deg) || spin.theta_deg < 0. || spin.theta_deg > 180.)
    throw std::invalid_argument("spin theta must be in [0,180] degrees");
  if (!std::isfinite(spin.phi_deg)) throw std::invalid_argument("spin phi must be finite");

  // Keep exact axes exact, including after whole turns in azimuth.
  const double phi = std::remainder(spin.phi_deg, 360.);
  const double theta_rad = spin.theta_deg * radians_per_degree;
  const double phi_rad = phi * radians_per_degree;
  const double transverse = spin.theta_deg == 180. ? 0. : spin.magnitude * std::sin(theta_rad);
  return {std::abs(phi) == 90. ? 0. : transverse * std::cos(phi_rad),
          std::abs(phi) == 180. ? 0. : transverse * std::sin(phi_rad),
          spin.theta_deg == 90. ? 0. : spin.magnitude * std::cos(theta_rad)};
}

inline Spherical spherical(const Components& chi) {
  const double transverse = std::hypot(chi[0], chi[1]);
  const double magnitude = std::hypot(transverse, chi[2]);
  const double undefined = std::numeric_limits<double>::quiet_NaN();
  const double theta = magnitude == 0. ? undefined : std::atan2(transverse, chi[2]) / radians_per_degree;
  if (transverse == 0.) return {magnitude, theta, undefined};
  double phi = std::atan2(chi[1], chi[0]) / radians_per_degree;
  if (phi < 0.) phi += 360.;
  if (phi == 360. || phi == 0.) phi = 0.;
  return {magnitude, theta, phi};
}

inline void print_angles(std::ostream& out, const char* body, const char* measurement, const Components& chi) {
  const auto spin = spherical(chi);
  const auto previous_precision = out.precision(15);
  out << body << " " << measurement << "_angles magnitude " << spin.magnitude
      << " theta_deg " << spin.theta_deg << " phi_deg " << spin.phi_deg << '\n';
  out.precision(previous_precision);
}
}  // namespace bhns_spin
