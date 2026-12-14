// Independent physical surface locations and normals from archived radial
// coefficients.
#include "../src/scf_bhns_space.hpp"
#include <array>
#include <cmath>
#include <cstdio>
#include <iomanip>
using namespace Kadath;
using Vec = std::array<double, 3>;
double interp(const Val_domain &v, const Point &p) {
  if (v.check_if_zero())
    return 0.;
  v.coef();
  return v.get_base().summation(p, v.get_coef());
}
int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  FILE *f = fopen(argv[1], "rb");
  if (!f)
    return 2;
  bhns_grid::Dataset data(f, bhns_grid::native_header(f), std::nullopt, std::nullopt);
  fclose(f);
  const auto& sp = *data.grid;
  const int d = sp.ADAPTEDNS;
  const auto seed = sp.get_domain(d)->get_radius();
  auto radius = [&](const Vec &dir) {
    Point q(3);
    q.set(1) = 1.;
    q.set(2) = std::acos(dir[2]);
    q.set(3) = std::atan2(dir[1], dir[0]);
    return interp(seed, q) * (1 + interp(data.fields.shape(d), q));
  };
  std::cout << std::setprecision(17);
  std::cout << bco_utils::get_center(sp, sp.NS) << " "
            << bco_utils::get_center(sp, sp.BH) << " "
            << bco_utils::get_radius(sp.get_domain(sp.ADAPTEDBH), OUTER_BC)
            << "\n";
  for (int j = 0; j < 24; ++j)
    for (int sign : {-1, 1}) {
      double mu = sign * (j + .4) / 24., st = std::sqrt(1. - mu * mu),
             ph = .211 + j * 2.399963229728653;
      Vec dir{st * std::cos(ph), st * std::sin(ph), mu},
          et{mu * std::cos(ph), mu * std::sin(ph), -st},
          ep{-std::sin(ph), std::cos(ph), 0.};
      Vec normal = dir;
      const double r = radius(dir), ang = 1.e-4;
      for (auto t : {et, ep}) {
        Vec hi, lo;
        for (int i = 0; i < 3; ++i) {
          hi[i] = std::cos(ang) * dir[i] + std::sin(ang) * t[i];
          lo[i] = std::cos(ang) * dir[i] - std::sin(ang) * t[i];
        }
        double dlog = (radius(hi) - radius(lo)) / (2 * ang * r);
        for (int i = 0; i < 3; ++i)
          normal[i] -= dlog * t[i];
      }
      const double norm = std::hypot(normal[0], normal[1], normal[2]);
      for (double x : dir)
        std::cout << x << " ";
      std::cout << r;
      for (double x : normal)
        std::cout << " " << x / norm;
      std::cout << "\n";
    }
}
