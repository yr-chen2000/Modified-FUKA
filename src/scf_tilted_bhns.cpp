// Tilted BHNS on the full Kadath grid. All fields and spin controls share one residual.
#include "Solvers/bhns_xcts/bhns_xcts_solver.hpp"
#include "coord_fields.hpp"
#include "scf_split_common.hpp"
#include "scf_bhns_space.hpp"
#include "scf_bhns_offgrid.hpp"
#include "scf_bhns_surface.hpp"
#include "scf_bhns_volume.hpp"
#include "scf_bhns_archive.hpp"
#include "scf_bhns_sample.hpp"
#include "scf_bhns_rotated_seed.hpp"
#include <filesystem>
#include <memory>
using namespace Kadath;
using namespace Kadath::Margherita;
using namespace bhns_full;
using Config = kadath_config_boost<BIN_INFO>;

namespace {
// Propagate failures in serial archive I/O or independent quadrature before
// the other ranks enter the next distributed residual evaluation.
template <class Action>
void on_root(Action action) {
  std::string error;
  if (scf::g_rank == 0) {
    try { action(); }
    catch (const std::exception& e) { error = e.what(); }
  }
  int size = static_cast<int>(error.size());
  MPI_Bcast(&size, 1, MPI_INT, 0, MPI_COMM_WORLD);
  if (size) {
    error.resize(size);
    MPI_Bcast(error.data(), size, MPI_CHAR, 0, MPI_COMM_WORLD);
    throw std::runtime_error(error);
  }
}
// Omega_perp cross (x - centre) in Cartesian components.
Vector in_plane_rotation(const Vector& r, double wx, double wy) {
  Vector v(r);
  v.set(1) = wy * r(3);
  v.set(2) = -wx * r(3);
  v.set(3) = wx * r(2) - wy * r(1);
  v.std_base();
  return v;
}

template <class Eos>
int run(Config& cfg, FILE* in, const bhns_io::Arguments& args) {
  auto orbit = args.state;
  const bool check = args.reading, equilibrium = orbit.equilibrium;
  const bool from_fixed = !args.fixed_profile_input.empty();
  const auto& target = orbit.chi;
  auto& omega = orbit.omega;
  const bool native = bhns_grid::native_header(in);
  if (native != (from_fixed || (check && orbit.archive_version == 2)))
    throw std::runtime_error("spectral grid format disagrees with seed/archive metadata");
  bhns_grid::Dataset data(in, native, check, check && equilibrium);
  auto& sp = *data.grid;
  auto& fields = data.fields;
  auto& H = fields.H;
  const bool rotating = !args.isolated_sources.empty();
  if (rotating) omega = bhns_seed::assemble(args.isolated_sources, *target, cfg, sp, fields, args.binary_excision_radius);
  const auto window = surface_window(sp);
  Base_tensor basis(sp, CARTESIAN_BASIS);
  Metric_flat flat(sp, basis);
  const int last = sp.get_nbr_domains() - 1, hor = sp.ADAPTEDBH + 1;
  const double xc = bco_utils::get_center(sp, sp.NS), xb = bco_utils::get_center(sp, sp.BH);
  CoordFields<Space_bhns> cf(sp);
  auto cv = default_binary_vector_ary(static_cast<Space_bhns&>(sp));
  update_fields(cf, cv, {}, bco_utils::get_center(sp, last), xc, xb);
  auto ex = cf.template e_cart<COV>(1), ey = cf.template e_cart<COV>(2), ez = cf.template e_cart<COV>(3);
  const auto nx = in_plane_rotation(cf.cart(xc), 1., 0.), ny = in_plane_rotation(cf.cart(xc), 0., 1.);
  const auto bx = in_plane_rotation(cf.cart(xb), 1., 0.), by = in_plane_rotation(cf.cart(xb), 0., 1.);
  const double cut = cfg.template eos<double>(HCUT, BCO1);
  int points = cfg.template eos<int>(INTERP_PTS, BCO1);
  std::filesystem::path eos_path = cfg.template eos<std::string>(EOSFILE, BCO1);
  if (check)
    eos_path = std::filesystem::absolute(args.bundle / "eos.table");
  else if (from_fixed)
    eos_path = std::filesystem::absolute(args.fixed_profile_input / "eos.table");
  else if (!eos_path.has_parent_path())
    eos_path = std::filesystem::path(std::getenv("HOME_KADATH")) / "eos" / eos_path;
  if (!std::filesystem::is_regular_file(eos_path))
    throw std::runtime_error("EOS file missing: " + eos_path.string());
  EOS<Eos, PRESSURE>::init(eos_path.string(), cut, points > 0 ? points : 2000);
  MatterTable<Eos>::entries().clear();
  const double hs = cut > 0. ? std::log(cut) : 0.;
  double hscl = 0.;
  if (!check && !from_fixed) {
    orbit.ax = cfg(COM);
    orbit.ay = cfg(COMY);
  }
  if (!check || !equilibrium)
    orbit.orbital = cfg(GOMEGA);
  auto& ax = orbit.ax;
  auto& ay = orbit.ay;
  auto& vz = orbit.vz;
  auto& center = orbit.center;
  auto& bernoulli = orbit.bernoulli;
  auto& orbital = orbit.orbital;
  const auto rns = cf.cart(xc);
  if (target && !check && !from_fixed && !rotating) omega = {0., 0., cfg(OMEGA, BCO1), 0., 0., cfg(OMEGA, BCO2)};
  if (rotating) on_root([&] {
    auto initial = args;
    initial.bundle = args.bundle.parent_path() / "rotated-init.id";
    auto seed_orbit = orbit;
    seed_orbit.initial_guess = true;
    bhns_io::save(initial, eos_path, seed_orbit, [&](FILE* file) { sp.save(file); fields.save(file, false); });
  });
  Param par;
  par.add_int(orbit.interpolant_continuity ? 1 : 0);
  auto build = [&]() {
    auto sys = std::make_unique<System_of_eqs>(sp, 0, last);
    auto& s = *sys;
    flat.set_system(s, "f");
    s.add_var("P", fields.p);
    s.add_var("N", fields.n);
    s.add_var("b", fields.b);
    s.add_var("u", fields.phi);
    if (equilibrium) {
      s.add_var("H", H);
      s.add_var("shape", fields.shape);
      s.add_var("bernoulli", bernoulli);
      s.add_var("ome", orbital);
      if (orbit.vertical_balance) s.add_var("omx", orbit.orbital_x);
      s.add_cst("rns", rns);
      s.add_cst("window", window);
      MatterTable<Eos>::register_ops(s, par);
    } else {
      s.add_var("hscl", hscl);
      s.add_cst("ome", orbital);
    }
    s.add_var("ax", ax);
    s.add_var("ay", ay);
    s.add_var("vz", vz);
    s.add_cst("hs", hs);
    if (!equilibrium) s.add_cst("Hseed", H);
    s.add_cst("Mb", cfg(MB, BCO1) + orbit.volume_mass_shift.value_or(0.));
    s.add_cst("G", cfg(QPIG));
    const std::array<string, 6> spins = {"wnx", "wny", "wn", "wbx", "wby", "wb"};
    for (int i = 0; i < 6; ++i) {
      if (target)
        s.add_var(spins[i].c_str(), omega[i]);
      else
        s.add_cst(spins[i].c_str(), omega[i]);
    }
    if (target) {
      const double chi2 =
          (*target)[3] * (*target)[3] + (*target)[4] * (*target)[4] + (*target)[5] * (*target)[5];
      if (chi2 >= 1.) throw std::runtime_error("black-hole target requires |chi| < 1");
      // M_CH^2 / M_irr^2 on the Kerr branch at the prescribed |chi|.
      s.add_cst("massfactor", 2. / (1. + std::sqrt(1. - chi2)));
      s.add_cst("nsmasssq", std::pow(cfg(MADM, BCO1), 2));
      for (int i = 0; i < 3; ++i) {
        const string axis(1, "xyz"[i]);
        s.add_var(("offset" + axis).c_str(), center[i]);
        s.add_cst(("nstar" + axis).c_str(), (*target)[i]);
        s.add_cst(("bhstar" + axis).c_str(), (*target)[3 + i]);
      }
    }
    s.add_cst("mg", *cv[GLOBAL_ROT]);
    s.add_cst("mn", *cv[BCO1_ROT]);
    s.add_cst("mbh", *cv[BCO2_ROT]);
    s.add_cst("sn", *cv[S_BCO1]);
    s.add_cst("sh", *cv[S_BCO2]);
    s.add_cst("si", *cv[S_INF]);
    s.add_cst("ex", ex);
    s.add_cst("ey", ey);
    s.add_cst("ez", ez);
    if (!equilibrium) s.add_cst("rns", rns);
    s.add_cst("nx", nx);
    s.add_cst("ny", ny);
    s.add_cst("bx", bx);
    s.add_cst("by", by);
    s.add_ope("rho", &EOS<Eos, DENSITY>::action, &par);
    s.add_ope("press", &EOS<Eos, PRESSURE>::action, &par);
    s.add_ope("dh", &EOS<Eos, DHDRHO>::action, &par);
    for (int d = 0; d <= last; ++d) {
      Equations q{s, d};
      const bool star = d <= sp.ADAPTEDNS;
      const bool warped = equilibrium && (d == sp.ADAPTEDNS || d == sp.ADAPTEDNS + 1);
      PhysicalDerivatives derivative{q, warped};
      derivative.geometry();
      if (equilibrium) {
        if (!star) s.add_eq_full(d, "H=hs");
        if (warped) s.add_eq_order(d, 1, "dr(shape)=0");
        else s.add_eq_full(d, "shape=0");
      }
      if (!star) s.add_eq_full(d, "u=0");
      if (d == sp.BH || d == sp.ADAPTEDBH) {
        s.add_eq_full(d, "P=0");
        s.add_eq_full(d, "N=0");
        s.add_eq_full(d, "b^i=0");
        continue;
      }

      q.define("nt", "N/P^6");
      q.define("np", "N*P");
      string shift = "b^i+ome*(mg^i+ax*ey^i+ay*ex^i)+vz*ez^i";
      if (orbit.vertical_balance) shift += "+omx*(nx^i-ay*ez^i)";
      if (warped) {
        shift += "+ome*mn^i*disp";
        if (orbit.vertical_balance) shift += "+omx*nx^i*disp";
      }
      q.define("B^i", shift);
      derivative.diff("g", "b", "^i", "_k", "_k^i");
      q.define("tr", "g_k^k");
      q.define("A^ij", "(g^ij+g^ji-2./3.*tr*f^ij)/(2.*nt)");
      q.define("curv", "A_ij*A^ij/P^7");
      derivative.diff("dnnt", "nt", "", "_j", "_j");
      string hsource = "0.125*curv", nsource = "-0.875*N*curv", bsource = "-2.*A^ij*dnnt_j";
      if (star) {
        if (equilibrium) {
          q.define("h", "enthalpy(H)");
          q.define("den", "density(H)");
          q.define("pfluid", "pressure(H)");
          q.define("sound", "cscoef(H)");
        } else {
          q.define("H", "hs+(Hseed-hs)*(1.+hscl)");
          q.define("h", "exp(H)");
          q.define("den", "rho(h)");
          q.define("pfluid", "press(h)");
          q.define("sound", "dh(h)");
        }
        q.define("w^i", string(warped ? "stretch*" : "") + "(wn*mn^i+wnx*nx^i+wny*ny^i)");
        derivative.diff("dpot", "u", "", "_i", "_i");
        q.define("eta_i", "dpot_i+P^4*w_i");
        q.define("ww", "1.+eta_i*eta^i/(P^4*h^2)");
        q.define("W", "sqrt(ww)");
        q.define("U^i", "eta^i/(h*P^4*W)");
        q.define("V^i", "N*U^i-B^i");
        q.define("massfac", "P^6*W");
        q.define("massweight", warped ? "massfac*voljac" : "massfac");
        q.define("intMb", "den*massweight");
        q.define("dmr^i", warped ? "intMb*stretch*rns^i" : "intMb*rns^i");
        for (string a : {"x", "y", "z"}) q.define("cent" + a, "dmr^i*e" + a + "_i");
        if (equilibrium) {
          q.define("first", "h*N/W+dpot_i*V^i");
          s.add_eq_full(d, "first=bernoulli");
        }
        q.define("flux^i", "massfac*V^i");
        derivative.diff("gradH", "H", "", "_i", "_i");
        derivative.diff("divflux", "flux", "^i", "_i", "");
        q.define("eqpot", string(equilibrium && orbit.interpolant_continuity ? "activeh(H)*" : "") +
                           "flux^i*gradH_i+sound*divflux");
        q.define("rhww", "den*h*ww");
        q.define("energy", "rhww-pfluid");
        q.define("active", "3.*rhww-2.*den*h+5.*pfluid");
        hsource += "+0.5*G*P^5*energy";
        nsource += "-0.5*G*np*P^4*active";
        bsource += "-4.*G*N*P^4*rhww*U^i";
      }
      derivative.diff("gp", "P", "", "^i", "^i");
      derivative.diff("gnp", "np", "", "^i", "^i");
      derivative.diff("lapp", "gp", "^i", "_i", "");
      derivative.diff("lapnp", "gnp", "^i", "_i", "");
      derivative.diff("divg", "g", "^ji", "_j", "^i");
      derivative.diff("dtr", "tr", "", "^i", "^i");
      q.define("eqP", "lapp+" + hsource);
      q.define("eqN", "lapnp" + nsource);
      q.define("eqb^i", "divg^i+dtr^i/3." + bsource);
      for (string a : {"x", "y", "z"}) {
        q.define("beta" + a, "b^i*e" + a + "_i");
        q.define("eqb" + a, "eqb^i*e" + a + "_i");
      }
      if (d == hor) {
        q.define("ah", "sh^i*D_i P+P*D_i sh^i/4.+0.25*A_ij*sh^i*sh^j/P^3");
        q.define("shiftbc^i", "B^i-N*sh^i/P^2-wb*mbh^i-wbx*bx^i-wby*by^i");
        q.define("area", "P^4/(4.*G)");
      }
      if (d == hor || d == sp.ADAPTEDNS + 1) {
        const string normal = d == hor ? "sh" : "sn", rot = d == hor ? "b" : "n";
        for (string a : {"x", "y", "z"}) {
          const string generator = a == "z" ? (d == hor ? "mbh" : "mn") : rot + a;
          q.define("spin" + a, "A_ij*" + generator + "^i*" + normal + "^j/(2.*G)");
          q.define("localp" + a, "A_ij*e" + a + "^i*" + normal + "^j/(2.*G)");
        }
        if (target) {
          // NS intrinsic J is J about the seed centre minus centroid cross local P.
          for (int j = 0; j < 3; ++j) {
            const string a(1, "xyz"[j]), b(1, "xyz"[(j + 1) % 3]), c(1, "xyz"[(j + 2) % 3]);
            if (d == hor)
              q.define("spinbc" + a, "spin" + a + "-bhstar" + a + "*massfactor*area");
            else
              q.define("spinbc" + a, "(spin" + a + "-offset" + b + "*localp" + c + "+offset" + c +
                                     "*localp" + b + ")/nsmasssq");
          }
        }
      }
      if (d == last)
        for (string a : {"x", "y", "z"}) q.define("lin" + a, "A_ij*e" + a + "^i*si^j/(2.*G)");
    }
    auto elliptic = [&](string eq, string field) {
      sp.add_eq(s, (eq + "=0").c_str(), field.c_str(), ("dn(" + field + ")").c_str());
    };
    elliptic("eqP", "P");
    elliptic("eqN", "N");
    for (string a : {"x", "y", "z"}) elliptic("eqb" + a, "beta" + a);
    sp.add_bc_outer(s, "P=1");
    sp.add_bc_outer(s, "N=1");
    sp.add_bc_outer(s, "b^i=0");
    sp.add_bc_sphere_two(s, "ah=0");
    sp.add_bc_sphere_two(s, "sh^i*D_i np=0");
    sp.add_bc_sphere_two(s, "shiftbc^i=0");
    for (int d = sp.NS; d <= sp.ADAPTEDNS; ++d) {
      s.add_eq_vel_pot(d, 2, "eqpot=0", "u=0");
      if (d < sp.ADAPTEDNS) {
        s.add_eq_matching(d, OUTER_BC, "u");
        s.add_eq_matching(d, OUTER_BC, "dn(u)");
      }
    }
    s.add_eq_bc(sp.ADAPTEDNS, OUTER_BC, "V^i*gradH_i=0");
    if (equilibrium) {
      s.add_eq_matching(sp.ADAPTEDNS, OUTER_BC, "shape");
      s.add_eq_bc(sp.ADAPTEDNS, OUTER_BC, "H=hs");
      Index centre(sp.get_domain(sp.NS)->get_nbr_points());
      s.add_eq_val(sp.NS, "ex^i*gradH_i", centre);
      if (orbit.vertical_balance) s.add_eq_val(sp.NS, "ez^i*gradH_i", centre);
    }
    for (string a : {"x", "y", "z"}) {
      if (target) {
        sp.add_eq_int_volume(s, sp.NS, sp.ADAPTEDNS, ("integvolume(cent" + a + ")=Mb*offset" + a).c_str());
        sp.add_eq_int_BH(s, ("integ(spinbc" + a + ")=0").c_str());
        sp.add_eq_int_outer_NS(s, ("integ(spinbc" + a + ")=nstar" + a).c_str());
      }
      sp.add_eq_int_inf(s, ("integ(lin" + a + ")=0").c_str());
    }
    sp.add_eq_int_volume(s, sp.NS, sp.ADAPTEDNS, "integvolume(intMb)=Mb");
    return sys;
  };
  if (equilibrium && !check) {
    auto initial = build();
    Index centre(sp.get_domain(sp.NS)->get_nbr_points());
    bernoulli = initial->give_val_def("first")()(sp.NS)(centre);
  }
  for (int it = 0; it < 40; ++it) {
    auto sys = build();
    auto integral = [&](string name, int d, int side) {
      return sp.get_domain(d)->integ(sys->give_val_def(name.c_str())()(d), side);
    };
    auto volume_integral = [&](const string& name) {
      double value = 0.;
      const auto density = sys->give_val_def(name.c_str());
      for (int d = sp.NS; d <= sp.ADAPTEDNS; ++d) value += density()(d).integ_volume();
      return value;
    };
    if (rotating && it == 0) {
      const double mb = volume_integral("intMb");
      bhns_check::Vec centroid{};
      for (int k = 0; k < 3; ++k) centroid[k] = volume_integral(string("cent") + "xyz"[k]) / mb;
      on_root([&] {
        std::cout << std::setprecision(13) << "INITIAL_SPINS_BEFORE_FIRST_BINARY_RESIDUAL" << std::endl;
        bhns_check::sphere_spin(sp, fields, hor, true, xb, sp.excision_radius(), {}, cfg(MADM, BCO1), cfg(QPIG));
        bhns_check::sphere_spin(sp, fields, sp.ADAPTEDNS+1, false, xc,
                                bco_utils::get_radius(sp.get_domain(sp.ADAPTEDNS+1),OUTER_BC),
                                centroid, cfg(MADM, BCO1), cfg(QPIG));
        std::cout << "END_INITIAL_SPINS" << std::endl;
      });
    }
    const auto residual = sys->sec_member();
    if (residual.get_size(0) != sys->get_nbr_unknowns())
      throw std::runtime_error("non-square system " + std::to_string(residual.get_size(0)) + " vs " +
                               std::to_string(sys->get_nbr_unknowns()));
    const double r = scf::residual_norm(residual);
    OUT << "sweep " << it << " full-grid unknowns " << sys->get_nbr_unknowns()
        << " residual " << std::setprecision(12) << r << std::endl;
    if (!std::isfinite(r)) return 1;
    if (r > 1e-8) {
      if (check) return 1;
      scf::linear_solve(*sys, 71, (equilibrium && it == 0) ? 0.02 : 1e-4);
      continue;
    }
    const double baryons = volume_integral("intMb");
    double physical_mass = baryons;
    if (orbit.volume_mass_shift) {
      const auto weight = sys->give_val_def("massweight");
      physical_mass = bhns_volume::baryon_mass<Eos>(sp, H, weight());
      const double defect = cfg(MB, BCO1) - physical_mass;
      OUT << "oversampled_Mb " << physical_mass << " collocation_Mb " << baryons << " target_error " << -defect << std::endl;
      if (std::abs(defect) > 1.e-8) {
        if (check) return 1;
        *orbit.volume_mass_shift += defect;
        continue;
      }
    }
    const double mirr = std::sqrt(integral("area", hor, INNER_BC));
    OUT << "Mirr " << mirr << " scale " << hscl << " axis " << ax << " " << ay << " vz " << vz << std::endl;
    std::array<double, 3> centroid;
    for (int i = 0; i < 3; ++i) centroid[i] = volume_integral(string("cent") + "xyz"[i]) / baryons;
    OUT << "Mb " << physical_mass << " ADM_P " << integral("linx", last, OUTER_BC) << " "
        << integral("liny", last, OUTER_BC) << " " << integral("linz", last, OUTER_BC) << std::endl;
    OUT << "NS barycentre offset " << centroid[0] << " " << centroid[1] << " " << centroid[2] << std::endl;
    for (int d : {hor, sp.ADAPTEDNS + 1}) {
      std::array<double, 3> S{}, P{};
      for (int i = 0; i < 3; ++i) {
        S[i] = integral(string("spin") + "xyz"[i], d, d == hor ? INNER_BC : OUTER_BC);
        P[i] = integral(string("localp") + "xyz"[i], d, d == hor ? INNER_BC : OUTER_BC);
      }
      if (d != hor)
        for (int i = 0; i < 3; ++i) {
          const int j = (i + 1) % 3, l = (i + 2) % 3;
          S[i] -= centroid[j] * P[l] - centroid[l] * P[j];
        }
      const double mass2 =
          d == hor ? mirr * mirr + bhns_check::dot(S, S) / (4 * mirr * mirr) : std::pow(cfg(MADM, BCO1), 2);
      if (scf::g_rank == 0) {
        const char* body = d == hor ? "BH" : "NS";
        if (target) {
          const int i = d == hor ? 3 : 0;
          bhns_spin::print_angles(std::cout, body, "target_chi",
                                  {(*target)[i], (*target)[i + 1], (*target)[i + 2]});
        }
        const bhns_spin::Components chi{S[0] / mass2, S[1] / mass2, S[2] / mass2};
        std::cout << body << " chi " << std::setprecision(17) << chi[0] << " " << chi[1] << " " << chi[2]
                  << std::setprecision(12) << std::endl;
        bhns_spin::print_angles(std::cout, body, "chi", chi);
      }
    }
    if (equilibrium) {
      double min_jac = std::numeric_limits<double>::infinity(), max_displacement = 0., surface_H = 0.;
      const auto jac = sys->give_val_def("voljac");
      for (int d : {sp.ADAPTEDNS, sp.ADAPTEDNS + 1}) {
        const auto dims = sp.get_domain(d)->get_nbr_points();
        Index index(dims);
        do {
          const double det = scf::valv(jac(), d, index);
          if (!std::isfinite(det) || det <= 0.) throw std::runtime_error("invalid surface map");
          min_jac = std::min(min_jac, det);
          if (d == sp.ADAPTEDNS && index(0) == dims(0) - 1) {
            const double r = sp.get_domain(d)->get_radius()(index);
            max_displacement = std::max(max_displacement, r * std::abs(scf::valv(fields.shape, d, index)));
            surface_H = std::max(surface_H, std::abs(H(d)(index) - hs));
          }
        } while (index.inc());
      }
      OUT << "surface max_displacement " << max_displacement << " min_det_J " << min_jac
          << " max_abs_H_minus_Hs " << surface_H << " orbital_omega " << orbital << " Bernoulli " << bernoulli
          << std::endl;
      if (orbit.vertical_balance) OUT << "orbital_omega_x " << orbit.orbital_x << std::endl;
      if (!(min_jac > 0.) || !std::isfinite(min_jac)) throw std::runtime_error("invalid surface map");
    }
    if (check && scf::g_rank == 0) {
      bhns_check::Surface surface{fields.shape,
                                  window,
                                  xc,
                                  bco_utils::get_radius(sp.get_domain(sp.ADAPTEDNS), INNER_BC),
                                  bco_utils::get_radius(sp.get_domain(sp.ADAPTEDNS + 1), OUTER_BC)};
      if (!args.points.empty())
        bhns_check::write_samples<Eos>(sp, fields, equilibrium ? &surface : nullptr, *sys, args);
      else {
        const auto radii = args.check_radii.value_or(std::array<double, 2>{
            bco_utils::get_radius(sp.get_domain(sp.ADAPTEDNS), OUTER_BC), sp.excision_radius()});
        bhns_check::report<Eos>(sp, fields, xc, xb, {omega[0], omega[1], omega[2]}, cfg(QPIG),
                                equilibrium ? &surface : nullptr, {ax, ay, vz}, orbital, bernoulli,
                                radii[0], radii[1], orbit.orbital_x);
        bhns_check::sphere_spin(sp, fields, hor, true, xb, sp.excision_radius(), {0., 0., 0.},
                                cfg(MADM, BCO1), cfg(QPIG));
        bhns_check::sphere_spin(sp, fields, sp.ADAPTEDNS + 1, false, xc, surface.outer, centroid,
                                cfg(MADM, BCO1), cfg(QPIG));
      }
    }
    if (!check && scf::g_rank == 0) {
      if (!equilibrium)
        for (int d = sp.NS; d <= sp.ADAPTEDNS; ++d) H.set_domain(d) = hs + (H(d) - hs) * (1. + hscl);
      bhns_io::save(args, eos_path, orbit, [&](FILE* f) {
        sp.save(f);
        fields.save(f, equilibrium);
      });
    }
    return 0;
  }
  OUT << "iteration limit reached before the full-grid residual converged" << std::endl;
  return 1;
}
}  // namespace
int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  scf::mpi_layout();
  int status = 1;
  try {
    const auto args = bhns_io::arguments(argc, argv);
    if (args.reading && args.state.archive_version == 1)
      setenv("KADATH_DROP_COS_EVEN_NYQUIST", std::to_string(args.state.dropped_theta_modes).c_str(), 1);
    if (!std::filesystem::is_regular_file(args.config)) throw std::runtime_error("missing seed configuration");
    if (!std::getenv("HOME_KADATH")) throw std::runtime_error("set HOME_KADATH to the Kadath installation");
    Config cfg(args.config.string());
    cfg.open_config();
    if (cfg.eos<string>(EOSTYPE, BCO1) != "Cold_Table")
      throw std::runtime_error("expected a Cold_Table stellar EOS");
    const auto archive = args.reading ? args.bundle : args.fixed_profile_input;
    const auto path = archive.empty() ? cfg.space_filename() : (archive / "fields.dat").string();
    auto close_file = [](FILE* file) { std::fclose(file); };
    std::unique_ptr<FILE, decltype(close_file)> f(fopen(path.c_str(), "rb"), close_file);
    if (!f) throw std::runtime_error("cannot open spectral input " + path);
    status = run<Cold_Table>(cfg, f.get(), args);
  } catch (const std::exception& e) {
    OUT << e.what() << std::endl;
  }
  System_of_eqs::release_cached_lu(71);
  MPI_Allreduce(MPI_IN_PLACE, &status, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  MPI_Finalize();
  return status;
}
