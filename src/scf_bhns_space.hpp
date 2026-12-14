#pragma once
#include "Solvers/bhns_xcts/bhns_xcts_solver.hpp"
#include "Solvers/tbhns_xcts/tbhns_native_full_space.hpp"
#include <memory>
#include <optional>

namespace bhns_grid {
using namespace Kadath;

// Both grids use the same radial coordinates and subdomain boundaries. Evaluate
// the seed's own trigonometric polynomial at the new angular nodes. This also
// extends Cartesian vector components with their proper reflection signs.
inline Val_domain lift(const Val_domain& source, const Domain& target) {
  Val_domain result(&target);
  if (source.check_if_zero()) {
    result.set_zero();
  } else {
    source.coef();
    result.allocate_conf();
    const auto& basis = source.get_base();
    const auto& coefficients = source.get_coef();
    const auto& dims = target.get_nbr_points();
    const auto r = target.get_coloc(1), theta = target.get_coloc(2), phi = target.get_coloc(3);
    Index index(dims);
    Point q(3);
    do {
      q.set(1) = r(index(0));
      q.set(2) = theta(index(1));
      q.set(3) = phi(index(2));
      result.set(index) = basis.summation(q, coefficients);
    } while (index.inc());
  }
  result.std_base();
  tbhns_native::project_native_trial_state(result);
  return result;
}

// The seed mapping is fixed. The free stellar surface is yogao's independent
// displacement field in the two adjacent shells, with its own Jacobian.
class Grid : public tbhns_native::FullSpace {
  using Parent = tbhns_native::FullSpace;
 public:
  using Parent::FullSpace;
  explicit Grid(const Space_bhns& seed)
      : Grid(seed, describe(seed)) {}

  int nbr_unknowns_from_variable_domains() const override { return 0; }
  void affecte_coef_to_variable_domains(int&, int column, Array<int>& touched) const override {
    touched = -1;
    // Each adaptive radial Jacobian participates in the integral operators,
    // even with a fixed grid. Supply its zero tangent when building a column.
    for (int d : {ADAPTEDNS, ADAPTEDNS + 1, ADAPTEDBH, ADAPTEDBH + 1}) {
      int outside = -get_domain(d)->nbr_unknowns_from_adapted() - 1;
      bool found = false;
      get_domain(d)->affecte_coef(outside, column, found);
    }
  }
  void xx_to_vars_variable_domains(System_of_eqs*, const Array<double>&, int&) const override {}
  void xx_to_ders_variable_domains(const Array<double>&, int&) const override {
    // The ordinary adaptive-domain derivative path expects a valid zero tangent.
    Array<double> zero(Space_bhns::nbr_unknowns_from_variable_domains());
    zero = 0.;
    int start = 0;
    Space_bhns::xx_to_ders_variable_domains(zero, start);
  }
  double excision_radius() const { return bco_utils::get_radius(get_domain(ADAPTEDBH), OUTER_BC); }

 private:
  static tbhns_native::Description describe(const Space_bhns& seed) {
    tbhns_native::Description p;
    p.dist = bco_utils::get_center(seed, seed.BH) - bco_utils::get_center(seed, seed.NS);
    p.n = seed.get_domain(seed.NS)->get_nbr_points()(0);
    p.ni = seed.ADAPTEDNS - seed.NS - 1;
    for (int d = seed.NS; d < seed.BH; ++d)
      p.ns.push_back(bco_utils::get_radius(seed.get_domain(d), OUTER_BC));
    for (int d = seed.BH; d < seed.OUTER; ++d)
      p.bh.push_back(bco_utils::get_radius(seed.get_domain(d), OUTER_BC));
    for (int d = seed.OUTER + 5; d < seed.get_nbr_domains(); ++d)
      p.out.push_back(bco_utils::get_radius(seed.get_domain(d), INNER_BC));
    return p;
  }
  Grid(const Space_bhns& seed, const tbhns_native::Description& p)
      : Parent(p.dist, p.ns, p.bh, p.out, p.n, p.ni) {
    for (int d : {ADAPTEDNS, ADAPTEDBH}) {
      const auto& outer = dynamic_cast<const Domain_shell_outer_adapted&>(*seed.get_domain(d));
      const auto& inner = dynamic_cast<const Domain_shell_inner_adapted&>(*seed.get_domain(d + 1));
      dynamic_cast<const Domain_shell_outer_adapted&>(*get_domain(d)).set_mapping(lift(outer.get_outer_radius(), *get_domain(d)));
      dynamic_cast<const Domain_shell_inner_adapted&>(*get_domain(d + 1)).set_mapping(lift(inner.get_inner_radius(), *get_domain(d + 1)));
    }
  }
};

inline void lift_field(Scalar& target, const Scalar& seed) {
  for (int d = 0; d < target.get_space().get_nbr_domains(); ++d)
    target.set_domain(d) = lift(seed(d), *target.get_domain(d));
}

struct Fields {
  Scalar p, n;
  Vector b;
  Scalar H, phi, shape;

  explicit Fields(const Space_bhns& grid)
      : p(grid), n(grid), b(grid, CON, Base_tensor(grid, CARTESIAN_BASIS)), H(grid), phi(grid), shape(grid) {
    shape.annule_hard();
    shape.std_base();
  }

  void read(const Space_bhns& grid, FILE* f) {
    p = Scalar(grid, f);
    n = Scalar(grid, f);
    b = Vector(grid, f);
    H = Scalar(grid, f);
    phi = Scalar(grid, f);
  }

  void from_seed(const Fields& seed) {
    lift_field(p, seed.p);
    lift_field(n, seed.n);
    for (int i = 1; i <= 3; ++i) lift_field(b.set(i), seed.b(i));
    lift_field(H, seed.H);
    lift_field(phi, seed.phi);
  }

  void save(FILE* f, bool with_shape) const {
    p.save(f);
    n.save(f);
    b.save(f);
    H.save(f);
    phi.save(f);
    if (with_shape) shape.save(f);
  }
};
// Old bundles include two spectra per component. Evaluate each spectrum in its
// own basis on the full grid and combine once, exclusively at input.
inline void add_seed_component(Scalar& field, const Scalar& sector) {
  Scalar extra(field.get_space());
  lift_field(extra, sector);
  field = field + extra;
}

inline bool native_header(FILE* f) {
  char header[32]{};
  const auto count = std::fread(header, 1, sizeof(header), f);
  std::rewind(f);
  return count == sizeof(header) && std::memcmp(header, tbhns_native::FullSpace::file_magic,
                                                 sizeof(tbhns_native::FullSpace::file_magic)) == 0;
}

inline bool more_fields(FILE* f) {
  if (std::feof(f) || std::ferror(f)) throw std::runtime_error("incomplete spectral field file");
  const int next = std::fgetc(f);
  if (next != EOF) {
    std::ungetc(next, f);
    return true;
  }
  if (std::ferror(f)) throw std::runtime_error("cannot read spectral field file");
  std::clearerr(f);
  return false;
}

// Shared by the solver and the two standalone Cartesian diagnostics. The
// caller supplies the archive layout, as recorded in the orbit metadata.
struct Dataset {
 private:
  std::unique_ptr<Space_bhns> source;
 public:
  std::unique_ptr<Grid> grid;
  Fields fields;

  Dataset(FILE* in, bool native, std::optional<bool> archived, std::optional<bool> free_surface)
      : source(native ? nullptr : std::make_unique<Space_bhns>(in)),
        grid(native ? std::make_unique<Grid>(in) : std::make_unique<Grid>(*source)),
        fields(*grid) {
    if (native) {
      fields.read(*grid, in);
      if (free_surface ? *free_surface : more_fields(in)) fields.shape = Scalar(*grid, in);
    } else {
      Fields aligned(*source);
      aligned.read(*source, in);
      fields.from_seed(aligned);
      if (archived ? *archived : more_fields(in)) {
        add_seed_component(fields.p, Scalar(*source, in));
        add_seed_component(fields.n, Scalar(*source, in));
        const Vector axial(*source, in);
        for (int i = 1; i <= 3; ++i) add_seed_component(fields.b.set(i), axial(i));
        add_seed_component(fields.phi, Scalar(*source, in));
        if (free_surface ? *free_surface : more_fields(in)) {
          add_seed_component(fields.H, Scalar(*source, in));
          lift_field(fields.shape, Scalar(*source, in));
          add_seed_component(fields.shape, Scalar(*source, in));
        }
      }
    }
    if (std::ferror(in) || std::feof(in)) throw std::runtime_error("incomplete spectral field file");
    source.reset();
  }
};
}  // namespace bhns_grid
