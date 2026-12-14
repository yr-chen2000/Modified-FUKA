// On a nonspherical mapped shell, differentiate a Cartesian affine field
// and compare with its exact physical gradient at every full-grid node.
#include "../src/scf_bhns_space.hpp"
#include "../src/scf_bhns_surface.hpp"
#include "../src/scf_bhns_offgrid.hpp"
#include "../src/scf_bhns_volume.hpp"
#include "../src/scf_bhns_archive.hpp"
#include "coord_fields.hpp"
#include "ope_eq.hpp"
#include "mpi.h"
#include <iostream>
#include <filesystem>
#include <unistd.h>

using namespace Kadath;
using namespace bhns_full;

// rho=h gives an analytic mass for a sphere with dipolar density and weight.
struct LinearDensity {
  using error_t = int;
  static double rho__h_cold(double& h, int&) { return h; }
  static double press_cold_eps_cold__rho(double& eps, double&, int&) {
    eps = 0.;
    return 0.;
  }
};

int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  scf::mpi_layout();
  int status = 0;
  try {
    auto options = [](std::vector<std::string> flags, std::vector<std::string> spins = std::vector<std::string>(6, "0")) {
      const auto dest = std::filesystem::temp_directory_path() / ("tilted-cli-" + std::to_string(getpid()));
      std::vector<std::string> words{"solver", "seed.info", dest.string()};
      words.insert(words.end(), spins.begin(), spins.end());
      words.insert(words.end(), flags.begin(), flags.end());
      std::vector<char*> argv;
      for (auto& word : words) argv.push_back(word.data());
      return bhns_io::arguments(argv.size(), argv.data()).state;
    };
    const auto fresh = options({}), fixed = options({"--fixed-profile"});
    const auto legacy = options({"--chi", "--collocation-mass", "--legacy-continuity"});
    if (!fresh.volume_mass_shift || !fresh.interpolant_continuity || fixed.volume_mass_shift ||
        legacy.volume_mass_shift || legacy.interpolant_continuity || !legacy.chi)
      throw std::runtime_error("new, fixed-profile or historical matter controls");
    // The two CLI representations of the N=11 example must feed the same six
    // integral constraints. Rotate the azimuths by whole turns as well.
    const std::vector<std::string> components{".015", ".006", ".015", "-.025", ".005", ".054"};
    const auto cart = options({"--chi"}, components);
    const auto rates = options({}, components);
    const auto angled = options({"--vertical-balance"},
        {"--chi-angles", "0.022045407685048604", "47.124011333364273", "381.8014094863518",
         "0.059715994507334468", "25.273468882702407", "-191.3099324740202"});
    if (!cart.chi || !angled.chi || rates.chi || *cart.chi != rates.omega)
      throw std::runtime_error("chi and angular-velocity CLI modes");
    for (size_t i = 0; i < cart.chi->size(); ++i)
      if (std::abs((*cart.chi)[i] - (*angled.chi)[i]) > 1.e-15)
        throw std::runtime_error("angular and Cartesian chi targets disagree");
    const auto southwest = bhns_spin::spherical({-1., -1., -std::sqrt(2.)});
    if (std::abs(southwest.magnitude - 2.) > 1.e-14 || std::abs(southwest.theta_deg - 135.) > 1.e-12 ||
        std::abs(southwest.phi_deg - 225.) > 1.e-12)
      throw std::runtime_error("spin angle quadrants");
    for (double theta : {0., 180.}) {
      const auto axis = bhns_spin::spherical(bhns_spin::cartesian({.4, theta, 73.}));
      if (axis.theta_deg != theta || !std::isnan(axis.phi_deg)) throw std::runtime_error("spin pole angles");
    }
    const auto zero = bhns_spin::spherical(bhns_spin::cartesian({0., 57., -30.}));
    if (!std::isnan(zero.theta_deg) || !std::isnan(zero.phi_deg)) throw std::runtime_error("zero spin angles");
    for (const auto& invalid : std::vector<std::vector<std::string>>{
             {"-.1", "0", "0", "0", "0", "0"}, {"0", "181", "0", "0", "0", "0"},
             {"0", "0", "nan", "0", "0", "0"}, {"0", "0", "0", "1", "90", "0"},
             {"--chi", "0", "0", "0", "0", "0", "0"}}) {
      try {
        options({"--chi-angles"}, invalid);
      } catch (const std::exception&) {
        continue;
      }
      throw std::runtime_error("invalid angular spin input accepted");
    }
    using Eos = Kadath::Margherita::Cold_Table;
    using Density = EOS<Eos, DENSITY>;
    const char* installation = std::getenv("HOME_KADATH");
    if (!installation) throw std::runtime_error("EOS regression needs HOME_KADATH");
    Density::init((std::filesystem::path(installation) / "eos/SFHosekig.lorene").string(), .99859993082911125, 2000);
    using Table = MatterTable<Eos>;
    constexpr double step = 1.e-7;
    for (const double H : {.002511, .008769775391, .016271, .070137, .195433}) {
      Table::Entry e, l, r;
      Table::fill(e, H, true);
      Table::fill(l, H - step, true);
      Table::fill(r, H + step, true);
      const double log_slope = (std::log(Density::get(std::exp(H + step))) -
                                std::log(Density::get(std::exp(H - step)))) / (2 * step);
      const double error = std::abs(e.value[3] * log_slope - 1.);
      const double numerical = (r.value[3] - l.value[3]) / (2 * step);
      if (!(error < 4.e-6 && std::abs(e.slope[3] - numerical) < 5.e-6 && e.value[4] == 1.))
        throw std::runtime_error("tabulated continuity coefficient or its Newton derivative");
    }
    Table::Entry clamped;
    Table::fill(clamped, -.05, true);
    if (clamped.value[4] != 0. || clamped.slope[1] != 0. || !std::isfinite(clamped.value[3]))
      throw std::runtime_error("constant-density continuation outside the table");
    bhns_grid::Grid sp(40., {3., 6., 10.}, {2., 4., 10.}, {80.}, 11, 0);
    CoordFields<Space_bhns> cf(sp);
    const auto r = cf.cart(bco_utils::get_center(sp, sp.NS));
    {
      Scalar H(sp), weight(sp);
      H.annule_hard();
      weight = 1.;
      const double R = bco_utils::get_radius(sp.get_domain(sp.ADAPTEDNS), OUTER_BC);
      for (int d = sp.NS; d <= sp.ADAPTEDNS; ++d) {
        Index pos(sp.get_domain(d)->get_nbr_points());
        do {
          const double z = r(3)(d)(pos) / R;
          H.set_domain(d).set(pos) = std::log1p(.12 * z);
          weight.set_domain(d).set(pos) = 1. + .35 * z;
        } while (pos.inc());
      }
      H.std_base();
      weight.std_base();
      const double mass = bhns_volume::baryon_mass<LinearDensity>(sp, H, weight);
      const double exact = (4. * std::acos(-1.) / 3.) * R * R * R * (1. + .12 * .35 / 5.);
      if (!(std::abs(mass / exact - 1.) < 1.e-10)) throw std::runtime_error("full-sphere EOS mass integral");
    }
    const auto window = surface_window(sp);
    Scalar shape(sp), potential(sp);
    shape.annule_hard();
    potential.annule_hard();
    const int d = sp.ADAPTEDNS;
    const auto dims = sp.get_domain(d)->get_nbr_points();
    Index index(dims);
    double zmin = 0., zmax = 0.;
    do {
      const double x = r(1)(d)(index), y = r(2)(d)(index), z = r(3)(d)(index);
      const double radius = std::hypot(x, std::hypot(y, z));
      const double displacement = .016 + .011 * z / radius;
      shape.set_domain(d).set(index) = displacement;
      potential.set_domain(d).set(index) = (1. + window(d)(index) * displacement) * (x + .4 * z);
      zmin = std::min(zmin, z);
      zmax = std::max(zmax, z);
    } while (index.inc());
    if (!(zmin < -5.9 && zmax > 5.9)) throw std::runtime_error("hemisphere coverage");
    shape.std_base();
    potential.std_base();
    Base_tensor basis(sp, CARTESIAN_BASIS);
    Metric_flat flat(sp, basis);
    System_of_eqs sys(sp, d, d);
    flat.set_system(sys, "f");
    sys.add_cst("rns", r);
    sys.add_cst("window", window);
    sys.add_cst("shape", shape);
    sys.add_cst("u", potential);
    Equations eq{sys, d};
    PhysicalDerivatives op{eq, true};
    op.geometry();
    op.diff("g", "u", "", "_j", "_j");
    const auto gradient = sys.give_val_def("g");
    double err = 0.;
    auto value = [&](const Val_domain& a) { return a.check_if_zero() ? 0. : a(index); };
    auto compare = [&](double v) {
      if (!std::isfinite(v)) throw std::runtime_error("nonfinite result");
      err = std::max(err, std::abs(v));
    };
    index = Index(dims);
    do {
      compare(value(gradient(1)(d)) - 1.);
      compare(value(gradient(2)(d)));
      compare(value(gradient(3)(d)) - .4);
    } while (index.inc());
    // A native archive must round-trip the southern displacement and every
    // Cartesian shift component without applying any reflection at input.
    {
      bhns_grid::Fields original(sp);
      original.p = 1.;
      original.n = 1.;
      original.H = potential;
      original.phi = shape;
      original.shape = shape;
      for (int i = 1; i <= 3; ++i) original.b.set(i) = double(i) * potential;
      auto close_file = [](FILE* f) { std::fclose(f); };
      std::unique_ptr<FILE, decltype(close_file)> f(std::tmpfile(), close_file);
      if (!f) throw std::runtime_error("cannot create archive regression file");
      sp.save(f.get());
      original.save(f.get(), true);
      std::rewind(f.get());
      if (!bhns_grid::native_header(f.get())) throw std::runtime_error("full-grid archive signature");
      const bhns_grid::Dataset copy(f.get(), true, true, true);
      for (double theta : {.56, 2.2}) {
        Point q(3);
        q.set(1) = .24; q.set(2) = theta; q.set(3) = 1.34;
        auto sample = [&](const Scalar& field) { return bhns_check::interpolate(field, d, q); };
        compare(sample(copy.fields.H) - sample(original.H));
        compare(sample(copy.fields.shape) - sample(original.shape));
        for (int i = 1; i <= 3; ++i) compare(sample(copy.fields.b(i)) - sample(original.b(i)));
      }
    }
    // Flat spatial metric with beta^z = k*x gives A_xz=A_zx=k/2.
    // This provides nonzero, analytic Hamiltonian and lapse residuals for
    // the independent Cartesian checker, with zero momentum divergence.
    const double shear = .2;
    auto vacuum = [&](const bhns_check::Vec& x) {
      return bhns_check::Sample{1., 1., 0., 0., {0., 0., shear * x[0]}, false};
    };
    for (double z0 : {-1., 1.}) {
      const auto res = bhns_check::constraints<Kadath::Margherita::Cold_Table>(
          vacuum, {2., 1., z0}, .015, {0., 0., 0.}, 0., 4. * std::acos(-1.), {0., 0., 0.}, 0., 0.);
      compare(res[0] - shear * shear / 16.);
      compare(res[1] + 7. * shear * shear / 16.);
      compare(res[2]);
    }
    // A computed odd scalar is interpolated from bispherical domains onto
    // the NS shell. Its derivative with respect to an unrelated number is
    // logically zero; both import paths must export exactly the odd rows.
    System_of_eqs match(sp, 0, sp.get_nbr_domains() - 1);
    double unused = 0., amplitude = 1.;
    match.add_var("unused", unused);
    match.add_var("amp", amplitude);
    Scalar z = r(3);
    match.add_cst("zz", z);
    const int shell = sp.ADAPTEDNS + 1;
    for (int dom = 0; dom < sp.get_nbr_domains(); ++dom)
      match.add_def(dom, dom == shell ? "field=2.*amp*zz" : "field=amp*zz");
    match.add_eq_matching_import(shell, OUTER_BC, "field");
    const auto ref = match.sec_member();
    const int column = sp.nbr_unknowns_from_variable_domains();
    for (bool cache : {false, true}) {
      Colj_context::active = cache;
      ++Colj_context::epoch;
      const auto zero = match.do_col_J(column), nonzero = match.do_col_J(column + 1);
      if (zero.get_size(0) != ref.get_size(0) || nonzero.get_size(0) != ref.get_size(0))
        throw std::runtime_error("odd interface row count");
      double signal = 0.;
      for (int i = 0; i < ref.get_size(0); ++i) {
        compare(zero(i));
        compare(nonzero(i) - ref(i));
        signal = std::max(signal, std::abs(ref(i)));
      }
      if (signal < 1.) throw std::runtime_error("empty odd interface regression");
    }
    Colj_context::active = false;
    std::cout << "Full-grid gradient, Cartesian constraints and interface Jacobian max error " << err << std::endl;
    if (err > 2e-8) status = 1;
  } catch (const std::exception& e) {
    std::cerr << e.what() << std::endl;
    status = 1;
  }
  MPI_Comm_free(&scf::g_node_comm);
  MPI_Finalize();
  return status;
}
