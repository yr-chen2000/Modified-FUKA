// Assemble the two fresh half-space isolated solutions on the full polar grid.
// Only the object's rest-frame fields rotate. The boosted-minus-rest perturbation
// stays in the orbital frame in which Stable solved for it.
#pragma once
#include "scf_bhns_archive.hpp"
#include "scf_bhns_space.hpp"

namespace bhns_seed {
using namespace Kadath;
using Vec = std::array<double, 3>;

inline double norm(const Vec& v) { return std::hypot(std::hypot(v[0], v[1]), v[2]); }
inline Vec times(const Vec& v, double a) { return {a*v[0], a*v[1], a*v[2]}; }

class Rotation {
  double ct, st, cp, sp;
public:
  explicit Rotation(const Vec& spin) {
    const double h = std::hypot(spin[0], spin[1]), m = norm(spin);
    ct = m ? spin[2]/m : 1.; st = m ? h/m : 0.;
    cp = h ? spin[0]/h : 1.; sp = h ? spin[1]/h : 0.;
  }
  // The azimuthal tangent is the invariant axis of this proper rotation.
  Vec apply(const Vec& v, bool inverse = false) const {
    const double along = cp*v[0] + sp*v[1], tangent = -sp*v[0] + cp*v[1];
    const double sine = inverse ? -st : st;
    const double radial = ct*along + sine*v[2];
    return {cp*radial - sp*tangent, sp*radial + cp*tangent, -sine*along + ct*v[2]};
  }
};

struct Values {
  double p, n, H, phi;
  Vec b;
};

class Isolated {
  const bool star;
  std::shared_ptr<Space> space;
  std::unique_ptr<Scalar> p, n, H, phi;
  std::unique_ptr<Vector> b;
  std::unique_ptr<Val_domain> surface;
  double horizon = 0.;
public:
  double omega, chi;
  Isolated(const std::filesystem::path& info, bool is_star) : star(is_star) {
    std::string file;
    bool has_potential = false;
    if (star) {
      kadath_config_boost<BCO_NS_INFO> cfg(info.string());
      file = cfg.space_filename(); omega = cfg(OMEGA); chi = cfg(CHI);
      has_potential = cfg.set_field(PHI);
    } else {
      kadath_config_boost<BCO_BH_INFO> cfg(info.string());
      file = cfg.space_filename(); omega = cfg(OMEGA); chi = cfg(CHI);
    }
    std::unique_ptr<FILE, decltype(&std::fclose)> f(std::fopen(file.c_str(), "rb"), &std::fclose);
    if (!f) throw std::runtime_error("missing isolated data " + file);
    if (star) space = std::make_shared<Space_spheric_adapted>(f.get());
    else space = std::make_shared<Space_adapted_bh>(f.get());
    p = std::make_unique<Scalar>(*space, f.get());
    n = std::make_unique<Scalar>(*space, f.get());
    b = std::make_unique<Vector>(*space, f.get());
    if (star) {
      H = std::make_unique<Scalar>(*space, f.get());
      if (has_potential) phi = std::make_unique<Scalar>(*space, f.get());
      surface = std::make_unique<Val_domain>(dynamic_cast<const Domain_shell_outer_adapted&>(*space->get_domain(1)).get_outer_radius());
      surface->coef();
    } else {
      horizon = bco_utils::get_radius(space->get_domain(1), OUTER_BC);
    }
    if (std::ferror(f.get()) || std::feof(f.get()) || !std::isfinite(omega))
      throw std::runtime_error("invalid isolated fields or angular velocity in " + file);
  }
  double radius(const Vec& u) const {
    if (!star) return horizon;
    Point q(3);
    q.set(1) = 1.;
    q.set(2) = std::atan2(std::hypot(u[0],u[1]),std::abs(u[2]));
    q.set(3) = std::atan2(u[1],u[0]);
    const double r = surface->get_base().summation(q, surface->get_coef());
    if (!(r > 0.) || !std::isfinite(r)) throw std::runtime_error("invalid isolated stellar surface");
    return r;
  }
  Values sample(const Vec& u, double radius, bool fluid) const {
    Point x(3);
    x.set(1) = u[0]*radius; x.set(2) = u[1]*radius; x.set(3) = std::abs(u[2])*radius;
    // Take the stellar-side trace at the NS surface and the exterior trace
    // at the BH horizon. Do not interpolate across the excision.
    int d = star ? 0 : 2;
    const int end = space->get_nbr_domains();
    while (d < end && !space->get_domain(d)->is_in(x)) ++d;
    if (d == end) throw std::runtime_error("point outside isolated grid, radius " + std::to_string(radius));
    const Point q = space->get_domain(d)->absol_to_num(x);
    auto value = [&](const Scalar& s) {
      const auto& a = s(d);
      if (a.check_if_zero()) return 0.;
      a.coef();
      return a.get_base().summation(q, a.get_coef());
    };
    Vec v{value((*b)(1)), value((*b)(2)), value((*b)(3))};
    if (u[2] < 0.) v[2] = -v[2];
    return {value(*p), value(*n), fluid && H ? value(*H) : 0.,
            fluid && phi ? value(*phi) : 0., v};
  }
};

struct Body {
  Isolated rest, boosted;
  Rotation rot;
  Body(const std::filesystem::path& r, const std::filesystem::path& b, bool star, const Vec& target)
      : rest(r,star), boosted(b,star), rot(target) {
    if (std::abs(rest.chi - norm(target)) > 1e-10 || std::abs(boosted.chi - norm(target)) > 1e-10)
      throw std::runtime_error("isolated spin magnitude disagrees with the requested binary spin");
  }
  double surface(const Vec& u) const {
    return rest.radius(rot.apply(u,true)) + (boosted.radius(u) - rest.radius(u));
  }
  Vec angular_velocity() const {
    Vec w = rot.apply({0.,0.,rest.omega});
    w[2] += boosted.omega - rest.omega;
    return w;
  }
  Values evaluate(const Vec& q, bool fluid) const {
    const double r = norm(q);
    const Vec u = r ? times(q,1./r) : Vec{0.,0.,1.};
    const Vec local = rot.apply(u,true);
    const double rr = rest.radius(local), ra = rest.radius(u), rb = boosted.radius(u);
    const double fitted = rr + (rb-ra), t = r / fitted;
    // Smooth radial identification of the three surfaces (0 and infinity fixed).
    auto at = [&](double rs) { return r + (rs-fitted)*(2.*t/(1.+t*t)); };
    auto a = rest.sample(local, at(rr), fluid);
    const auto old = rest.sample(u, at(ra), fluid), orbit = boosted.sample(u, at(rb), fluid);
    a.b = rot.apply(a.b);
    for (int i=0;i<3;++i) a.b[i] += orbit.b[i]-old.b[i];
    a.p += orbit.p-old.p; a.n += orbit.n-old.n;
    a.H += orbit.H-old.H; a.phi += orbit.phi-old.phi;
    return a;
  }
};

inline bhns_io::Spin assemble(const std::filesystem::path& manifest, const bhns_io::Spin& target,
                             kadath_config_boost<BIN_INFO>& cfg, bhns_grid::Grid& grid, bhns_grid::Fields& f,
                             std::optional<double> binary_radius) {
  std::ifstream in(manifest);
  double scale = 0.;
  std::string magic;
  if (!(in >> magic >> scale) || magic != "ROTATED_ISOLATED_V1" || !(scale > 0.) || !std::isfinite(scale))
    throw std::runtime_error("invalid isolated source manifest: " + manifest.string());
  std::array<std::filesystem::path,4> paths;
  for (auto& path : paths) {
    std::string name;
    if (!(in >> std::quoted(name))) throw std::runtime_error("incomplete isolated source manifest");
    path = manifest.parent_path()/name;
  }
  Body ns(paths[0],paths[1],true,{target[0],target[1],target[2]});
  Body bh(paths[2],paths[3],false,{target[3],target[4],target[5]});

  for (int d : {grid.ADAPTEDNS,grid.ADAPTEDNS+1}) {
    const auto* dom = grid.get_domain(d);
    const auto theta = dom->get_coloc(2), phi = dom->get_coloc(3);
    Val_domain shape(dom);
    shape.allocate_conf();
    Index i(dom->get_nbr_points());
    do {
      const double th = theta(i(1)), ph = phi(i(2));
      shape.set(i) = scale * ns.surface({std::sin(th)*std::cos(ph),std::sin(th)*std::sin(ph),std::cos(th)});
    } while(i.inc());
    shape.std_base();
    tbhns_native::project_native_trial_state(shape);
    if (d == grid.ADAPTEDNS) dynamic_cast<const Domain_shell_outer_adapted&>(*dom).set_mapping(shape);
    else dynamic_cast<const Domain_shell_inner_adapted&>(*dom).set_mapping(shape);
  }
  const double isolated_horizon = bh.boosted.radius({0.,0.,1.});
  if (binary_radius) {
    const int h = grid.ADAPTEDBH;
    const double inner = bco_utils::get_radius(grid.get_domain(h), INNER_BC);
    const double outer = bco_utils::get_radius(grid.get_domain(h+1), OUTER_BC);
    if (!(*binary_radius > inner && *binary_radius < outer))
      throw std::runtime_error("binary excision radius lies outside its adjacent shells");
    for (int d : {h,h+1}) {
      auto dom = grid.get_domain(d);
      Val_domain mapping(dom);
      mapping = *binary_radius;
      mapping.std_base();
      if (d == h) dynamic_cast<const Domain_shell_outer_adapted&>(*dom).set_mapping(mapping);
      else dynamic_cast<const Domain_shell_inner_adapted&>(*dom).set_mapping(mapping);
    }
  }
  const double xc = bco_utils::get_center(grid,grid.NS), xb = bco_utils::get_center(grid,grid.BH);
  const double wn = bco_utils::set_decay(cfg,BCO1), wb = bco_utils::set_decay(cfg,BCO2);
  std::array<Scalar*,7> fields{&f.p,&f.n,&f.b.set(1),&f.b.set(2),&f.b.set(3),&f.H,&f.phi};
  for (auto field : fields) field->annule_hard();
  const int last = grid.get_nbr_domains()-1;
  f.p.set_domain(last) = 1.; f.n.set_domain(last) = 1.;
  for (int d = 0; d < last; ++d) {
    if (d == grid.BH || d == grid.ADAPTEDBH) continue;
    const auto* dom = grid.get_domain(d);
    const bool matter = d <= grid.ADAPTEDNS;
    for (size_t k=0;k<(matter?7u:5u);++k) fields[k]->set_domain(d).allocate_conf();
    const auto& X = dom->get_cart(1); const auto& Y = dom->get_cart(2); const auto& Z = dom->get_cart(3);
    Index i(dom->get_nbr_points());
    do {
      const Vec qn{X(i)-xc,Y(i),Z(i)}, qb{X(i)-xb,Y(i),Z(i)};
      const double dn = std::exp(-wn*std::pow(norm(qn),4)), db = std::exp(-wb*std::pow(norm(qb),4));
      Vec source_bh = qb;
      if (binary_radius) {
        // Pull back the isolated exterior to the chosen binary horizon. The
        // displacement vanishes at infinity, and no excised values are sampled.
        const double r = norm(qb), t = r / *binary_radius;
        const double shift = (isolated_horizon - *binary_radius) * (2.*t/(1.+t*t));
        source_bh = times(qb, (r+shift)/r);
      }
      const auto n = ns.evaluate(times(qn,1./scale),matter), b = bh.evaluate(source_bh,false);
      f.p.set_domain(d).set(i) = (1.+dn*(n.p-1.))*b.p;
      f.n.set_domain(d).set(i) = (1.+dn*(n.n-1.))*b.n;
      for (int k=0;k<3;++k) f.b.set(k+1).set_domain(d).set(i) = dn*n.b[k]+db*b.b[k];
      if (matter) {
        f.H.set_domain(d).set(i) = dn*n.H;
        f.phi.set_domain(d).set(i) = dn*scale*n.phi;
      }
    } while (i.inc());
  }
  for (auto field : fields) {
    field->std_base();
    tbhns_native::project_native_trial_state(*field);
  }
  const auto ns_w = ns.angular_velocity(), bh_w = bh.angular_velocity();
  return {ns_w[0],ns_w[1],ns_w[2],bh_w[0],bh_w[1],bh_w[2]};
}
} // namespace bhns_seed
