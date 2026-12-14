#pragma once

// Separation-continuation seed for the BNS regrid (the BNS counterpart of
// Solvers/bhns_xcts/bhns_separation_seed.hpp, 2026-09-27).
//
// A plain Scalar::import samples the old fields at each NEW collocation point's
// absolute position, which is only right when DIST is unchanged: after a change
// of separation both stars sit at new centres. Each star is rigidly translated
// with its centre (delta_i = xc_new_i - xc_old_i):
//
//   metric fields (conf, lapse, shift):
//     f(P) = bg(P) + d_1 (f_old(P - delta_1) - bg(P)) + d_2 (f_old(P - delta_2) - bg(P)),
//     bg(P) = f_old(P),  d_i = exp(-r_i^4 / w_i^4)  (r_i from the NEW centre i),
//   the same partition-of-unity blend as the superimposed initial guess;
//
//   matter fields (logh, phi): the translated sample of star i on its own
//   domains (nucleus + adapted shell), zero elsewhere. The adapted surface
//   mappings are already translated by the regrid (bco_utils::interp_adapted_mapping).

#include "kadath_bin_ns.hpp"
#include "bco_utilities.hpp"

#include <cmath>

namespace Kadath {
namespace bns_separation_seed {

template <typename space_t>
double separation(const space_t& space) {
  return std::abs(bco_utils::get_center(space, space.NS2) - bco_utils::get_center(space, space.NS1));
}

template <typename space_t>
bool centers_changed(const space_t& old_space, const space_t& space, double tol = 1e-10) {
  return std::abs(bco_utils::get_center(space, space.NS1) - bco_utils::get_center(old_space, old_space.NS1)) > tol ||
         std::abs(bco_utils::get_center(space, space.NS2) - bco_utils::get_center(old_space, old_space.NS2)) > tol;
}

// Mean translation of the two stars (x): the rotation axis (COM) moves with them.
template <typename space_t>
double mean_center_shift(const space_t& old_space, const space_t& space) {
  return 0.5 * ((bco_utils::get_center(space, space.NS1) - bco_utils::get_center(old_space, old_space.NS1)) +
                (bco_utils::get_center(space, space.NS2) - bco_utils::get_center(old_space, old_space.NS2)));
}

struct ns_ns_drift {
  double xc_old[2];  // old centres (x): [NS1, NS2]
  double xc_new[2];  // new centres (x)
  double invw4[2];   // 1 / w^4 per star (bco_utils::set_decay)
  int first[2];      // NEW space: first and last matter domain of each star
  int last[2];
};

template <typename config_t, typename space_t>
ns_ns_drift make_drift(const space_t& old_space, const space_t& space, config_t& bconfig) {
  ns_ns_drift d;
  d.xc_old[0] = bco_utils::get_center(old_space, old_space.NS1);
  d.xc_old[1] = bco_utils::get_center(old_space, old_space.NS2);
  d.xc_new[0] = bco_utils::get_center(space, space.NS1);
  d.xc_new[1] = bco_utils::get_center(space, space.NS2);
  d.invw4[0] = bco_utils::set_decay(bconfig, BCO1);
  d.invw4[1] = bco_utils::set_decay(bconfig, BCO2);
  d.first[0] = space.NS1; d.last[0] = space.ADAPTED1;
  d.first[1] = space.NS2; d.last[1] = space.ADAPTED2;
  return d;
}

// matter = false: metric blend with the untranslated background; asymptotic
//                 value at infinity on the compactified domain.
// matter = true : translated sample of the star owning the domain, zero elsewhere.
inline void blend_scalar(Scalar& new_f, const Scalar& old_f, const ns_ns_drift& d, bool matter,
                         double asymptotic) {
  const Space& space = new_f.get_space();
  const int ndom = space.get_nbr_domains();

  for (int dom = 0; dom < ndom; ++dom) {
    int owner = -1;
    for (int i = 0; i < 2; ++i)
      if (dom >= d.first[i] && dom <= d.last[i]) owner = i;

    Index pos(space.get_domain(dom)->get_nbr_points());
    const bool compactified = (dom == ndom - 1);
    do {
      if (matter && owner < 0) {
        new_f.set_domain(dom).set(pos) = 0.;
        continue;
      }
      const double x = space.get_domain(dom)->get_cart(1)(pos);
      const double y = space.get_domain(dom)->get_cart(2)(pos);
      const double z = space.get_domain(dom)->get_cart(3)(pos);

      // compactified domain: only the point at infinity takes the asymptotic value
      if (compactified && !(std::isfinite(x) && std::isfinite(y) && std::isfinite(z) &&
                            x * x + y * y + z * z < 1.e20)) {
        new_f.set_domain(dom).set(pos) = asymptotic;
        continue;
      }

      double s[2];
      for (int i = 0; i < 2; ++i) {
        if (matter && i != owner) continue;
        Point p(3);
        p.set(1) = x - d.xc_new[i] + d.xc_old[i];
        p.set(2) = y;
        p.set(3) = z;
        s[i] = old_f.val_point(p);
      }
      if (matter) {
        new_f.set_domain(dom).set(pos) = s[owner];
        continue;
      }

      Point p(3);
      p.set(1) = x;
      p.set(2) = y;
      p.set(3) = z;
      const double bg = old_f.val_point(p);
      double val = bg;
      for (int i = 0; i < 2; ++i) {
        const double off = x - d.xc_new[i];
        const double r2 = off * off + y * y + z * z;
        val += std::exp(-r2 * r2 * d.invw4[i]) * (s[i] - bg);
      }
      new_f.set_domain(dom).set(pos) = val;
    } while (pos.inc());
  }
}

// Full field set; the caller still zeroes matter and phi outside the stars.
template <typename config_t, typename space_t>
void blend_fields(const space_t& old_space, const space_t& space, config_t& bconfig,
                  const Scalar& old_conf, const Scalar& old_lapse, const Vector& old_shift,
                  const Scalar& old_logh, const Scalar& old_phi,
                  Scalar& conf, Scalar& lapse, Vector& shift, Scalar& logh, Scalar& phi) {
  const ns_ns_drift d = make_drift(old_space, space, bconfig);

  blend_scalar(conf, old_conf, d, /*matter=*/false, /*asymptotic=*/1.0);
  blend_scalar(lapse, old_lapse, d, /*matter=*/false, /*asymptotic=*/1.0);
  for (int i = 1; i <= 3; ++i)
    blend_scalar(shift.set(i), old_shift(i), d, /*matter=*/false, /*asymptotic=*/0.0);
  blend_scalar(logh, old_logh, d, /*matter=*/true, /*asymptotic=*/0.0);
  blend_scalar(phi, old_phi, d, /*matter=*/true, /*asymptotic=*/0.0);
}

}  // namespace bns_separation_seed
}  // namespace Kadath
