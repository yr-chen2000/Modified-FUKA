#pragma once

// Separation-continuation seed for the BHNS regrid.
//
// A plain Scalar::import samples the old fields at each NEW collocation point's
// absolute position, which is only right when DIST is unchanged: after a change
// of separation both bodies sit at new centres. Each body is rigidly translated
// with its centre (delta = xc_new - xc_old):
//
//   metric fields (conf, lapse, shift):
//     f(P) = bg(P) + d_ns (f_old(P - delta_ns) - bg(P)) + d_bh (f_old(P - delta_bh) - bg(P)),
//     bg(P) = f_old(P),  d_i = exp(-r_i^4 / w_i^4)  (r_i from the NEW centre i),
//   the same partition-of-unity blend as the superimposed initial guess. If P
//   falls inside the OLD excised BH region (stored fields are zero there) the
//   background is replaced by the translated BH sample.
//
//   matter fields (logh, phi): the translated NS sample on the NS-side domains
//   (nucleus + adapted shells), zero elsewhere; the adapted surface mapping is
//   translated by the regrid itself (bco_utils::interp_adapted_mapping).

#include "kadath.hpp"
#include "bco_utilities.hpp"

#include <cmath>

namespace Kadath {
namespace bhns_separation_seed {

template <typename space_t>
double separation(const space_t& space) {
  return std::abs(bco_utils::get_center(space, space.BH) - bco_utils::get_center(space, space.NS));
}

// Either body centre moved. In bispheric coordinates the centres sit at
// -sqrt(a^2 + r_NS^2) and +sqrt(a^2 + r_BH^2), so changing the two matching
// spheres asymmetrically moves BOTH bodies relative to the origin even at
// fixed DIST; a plain import then misplaces them.
template <typename space_t>
bool centers_changed(const space_t& old_space, const space_t& space, double tol = 1e-10) {
  return std::abs(bco_utils::get_center(space, space.NS) - bco_utils::get_center(old_space, old_space.NS)) > tol ||
         std::abs(bco_utils::get_center(space, space.BH) - bco_utils::get_center(old_space, old_space.BH)) > tol;
}

// Mean translation of the two bodies (x): the rotation axis (COM) moves with them.
template <typename space_t>
double mean_center_shift(const space_t& old_space, const space_t& space) {
  return 0.5 * ((bco_utils::get_center(space, space.NS) - bco_utils::get_center(old_space, old_space.NS)) +
                (bco_utils::get_center(space, space.BH) - bco_utils::get_center(old_space, old_space.BH)));
}

struct ns_bh_drift {
  double xc_old[2];   // old centres (x): [NS, BH]
  double xc_new[2];   // new centres (x)
  double invw4[2];    // 1 / w^4 per body (bco_utils::set_decay)
  double r_excision;  // radius of the excised BH region of the OLD space
  int ns_last_dom;    // last NS-side domain of the NEW space (outer adapted shell)
};

template <typename config_t, typename space_t>
ns_bh_drift make_drift(const space_t& old_space, const space_t& space, config_t& bconfig) {
  ns_bh_drift d;
  d.xc_old[0] = bco_utils::get_center(old_space, old_space.NS);
  d.xc_old[1] = bco_utils::get_center(old_space, old_space.BH);
  d.xc_new[0] = bco_utils::get_center(space, space.NS);
  d.xc_new[1] = bco_utils::get_center(space, space.BH);
  d.invw4[0] = bco_utils::set_decay(bconfig, BCO1);
  d.invw4[1] = bco_utils::set_decay(bconfig, BCO2);
  // excised domains are BH and BH + 1 (see the regrid transfer / solver)
  d.r_excision = bco_utils::get_radius(old_space.get_domain(old_space.BH + 1), OUTER_BC);
  d.ns_last_dom = space.ADAPTEDNS;
  return d;
}

// matter = false: metric blend with background; asymptotic value on the
//                 compactified domain.
// matter = true : translated NS sample on the NS-side domains, zero elsewhere.
inline void blend_scalar(Scalar& new_f, const Scalar& old_f, const ns_bh_drift& d, bool matter,
                         double asymptotic) {
  const Space& space = new_f.get_space();
  const int ndom = space.get_nbr_domains();

  for (int dom = 0; dom < ndom; ++dom) {
    Index pos(space.get_domain(dom)->get_nbr_points());
    const bool compactified = (dom == ndom - 1);
    const bool ns_side = (dom <= d.ns_last_dom);
    do {
      if (matter && !ns_side) {
        new_f.set_domain(dom).set(pos) = 0.;
        continue;
      }

      const double x = space.get_domain(dom)->get_cart(1)(pos);
      const double y = space.get_domain(dom)->get_cart(2)(pos);
      const double z = space.get_domain(dom)->get_cart(3)(pos);

      // compactified domain: only the point at infinity takes the asymptotic
      // value; the finite points are blended like everywhere else, so the
      // field stays continuous at the outer matching sphere (a constant there
      // leaves a jump that an under-relaxed iteration never removes)
      if (compactified && !(std::isfinite(x) && std::isfinite(y) && std::isfinite(z) &&
                            x * x + y * y + z * z < 1.e20)) {
        new_f.set_domain(dom).set(pos) = asymptotic;
        continue;
      }

      Point p_ns(3);
      p_ns.set(1) = x - d.xc_new[0] + d.xc_old[0];
      p_ns.set(2) = y;
      p_ns.set(3) = z;
      const double s_ns = old_f.val_point(p_ns);

      if (matter) {
        new_f.set_domain(dom).set(pos) = s_ns;
        continue;
      }

      const double r2_perp = y * y + z * z;
      const double off_ns = x - d.xc_new[0];
      const double off_bh = x - d.xc_new[1];
      const double r2_ns = off_ns * off_ns + r2_perp;
      const double r2_bh = off_bh * off_bh + r2_perp;

      Point p_bh(3);
      const double r_bh_new = std::sqrt(r2_bh);
      const double r_floor = d.r_excision * (1. + 1.e-4);
      if (r_bh_new < r_floor && r_bh_new > 0.) {
        // the translated sample would fall inside the OLD excised region (the
        // excision radius shrinks along a sequence, so the innermost points of
        // the new shell lie just inside the old one): take the value on the
        // old excision sphere in the same direction instead of the stored zero
        const double s = r_floor / r_bh_new;
        p_bh.set(1) = d.xc_old[1] + off_bh * s;
        p_bh.set(2) = y * s;
        p_bh.set(3) = z * s;
      } else {
        p_bh.set(1) = x - d.xc_new[1] + d.xc_old[1];
        p_bh.set(2) = y;
        p_bh.set(3) = z;
      }
      const double s_bh = old_f.val_point(p_bh);
      const double decay_ns = std::exp(-r2_ns * r2_ns * d.invw4[0]);
      const double decay_bh = std::exp(-r2_bh * r2_bh * d.invw4[1]);

      // background: untranslated old field, unless P lies in the old excised
      // region where the stored fields are zero
      const double off_bh_old = x - d.xc_old[1];
      const double r_bh_old = std::sqrt(off_bh_old * off_bh_old + r2_perp);
      double bg = s_bh;
      if (r_bh_old > d.r_excision) {
        Point p(3);
        p.set(1) = x;
        p.set(2) = y;
        p.set(3) = z;
        bg = old_f.val_point(p);
      }

      new_f.set_domain(dom).set(pos) = bg + decay_ns * (s_ns - bg) + decay_bh * (s_bh - bg);
    } while (pos.inc());
  }
}

// Full field set. The caller still zeroes matter outside the star and the
// fields inside the new excision region afterwards.
template <typename config_t, typename space_t>
void blend_fields(const space_t& old_space, const space_t& space, config_t& bconfig,
                  const Scalar& old_conf, const Scalar& old_lapse, const Vector& old_shift,
                  const Scalar& old_logh, const Scalar& old_phi,
                  Scalar& conf, Scalar& lapse, Vector& shift, Scalar& logh, Scalar& phi) {
  const ns_bh_drift d = make_drift(old_space, space, bconfig);

  blend_scalar(conf, old_conf, d, /*matter=*/false, /*asymptotic=*/1.0);
  blend_scalar(lapse, old_lapse, d, /*matter=*/false, /*asymptotic=*/1.0);
  for (int i = 1; i <= 3; ++i)
    blend_scalar(shift.set(i), old_shift(i), d, /*matter=*/false, /*asymptotic=*/0.0);
  blend_scalar(logh, old_logh, d, /*matter=*/true, /*asymptotic=*/0.0);
  blend_scalar(phi, old_phi, d, /*matter=*/true, /*asymptotic=*/0.0);
}

}  // namespace bhns_separation_seed
}  // namespace Kadath
