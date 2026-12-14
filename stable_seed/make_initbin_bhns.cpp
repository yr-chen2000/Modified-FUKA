/*
 * make_initbin_bhns: FUKA's from-scratch initial guess of a BHNS binary only (as
 * codes/BHNS/src/solve.cpp: the isolated NS and BH solved, superposed and boosted into
 * the binary space, bhns_setup_boosted_3d), written as initbin.info/.dat at the initial
 * resolution; no binary stage. scf_split_bhns takes it from there.
 *
 * test_tilted cold-start entry: run from a new case directory with the prepared
 * cold.info. binary.res selects the superposition resolution, and each
 * component's res selects its isolated resolution. See run_cold.sbatch.
 */
#include "mpi.h"
#include "Solvers/bhns_xcts/bhns_xcts_solver.hpp"
#include "Solvers/solver_startup.hpp"
#include "EOS/tov_enthalpy.hpp"
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <type_traits>

using namespace Kadath;
using namespace Kadath::Margherita;
using config_t = kadath_config_boost<BIN_INFO>;

template <class eos_t>
void init_eos(const std::string& file, double h_cut, int interp_pts) {
  if constexpr (std::is_same<eos_t, Cold_Table>::value)
    EOS<eos_t, PRESSURE>::init(file, h_cut, interp_pts == 0 ? 2000 : interp_pts);
  else
    EOS<eos_t, PRESSURE>::init(file, h_cut);
}
// The isolated star shrunk for the binary. In the black hole's conformal factor psi_b the
// same star is smaller in the coordinates: x' = x / psi_b^2 leaves psi^4 dx^2 unchanged.
// FUKA's superposition cuts the BH's fields off before the star, so the first metric
// solve of the binary brings psi_b in and the unshrunk star's baryon mass came out 25 %
// high (SFHo 1.35 + BH 4.05, D = 40; FUKA's rescaling pre-stage then lowered H by 29 %
// and the next stage raised it again). The copy has every length times
// s = psi_b^-2 (mb / Mb_isolated)^(1/3) (psi_b: the isolated BH's conformal factor at the
// star's centre) and the fields of the same collocation points (the potential phi times
// s); it is written to ./COs and replaces the star in ns and in the binary's radii.
inline double shrink_star(kadath_config_boost<BCO_NS_INFO>& ns, kadath_config_boost<BCO_BH_INFO>& bh, config_t& bconfig, double mb) {
  FILE* fb = fopen(bh.space_filename().c_str(), "r");
  Space_adapted_bh bhspace(fb);
  Scalar bhconf(bhspace, fb);
  fclose(fb);
  Point at_star(3);
  at_star.set(1) = bconfig(DIST); at_star.set(2) = 0.; at_star.set(3) = 0.;
  const double psi_b = bhconf.val_point(at_star), s = std::cbrt(mb / ns(MB)) / (psi_b * psi_b);

  FILE* ff = fopen(ns.space_filename().c_str(), "r");
  Space_spheric_adapted old(ff);
  Scalar conf(old, ff); Scalar lapse(old, ff); Vector shift(old, ff); Scalar logh(old, ff); Scalar phi(old);
  if (ns.set_field(PHI)) phi = Scalar(old, ff);
  else { phi.annule_hard(); phi.std_base(); }
  fclose(ff);
  const int ndom = old.get_nbr_domains();
  std::vector<double> bounds(ndom - 1);
  for (int d = 0; d < ndom - 1; ++d) bounds[d] = s * bco_utils::get_radius(old.get_domain(d), OUTER_BC);
  Point center(3);
  for (int i = 1; i <= 3; ++i) center.set(i) = 0.;
  Space_spheric_adapted space(old.get_type_base(), center, old.get_domain(0)->get_nbr_points(), bounds);
  // (the surface: both adapted mappings times s)
  auto times_s = [&](int d, const Val_domain& r_old) {
    Val_domain r(space.get_domain(d));
    r.allocate_conf();
    Index p(space.get_domain(d)->get_nbr_points());
    do r.set(p) = s * r_old(p); while (p.inc());
    r.set_base() = r_old.get_base();
    return r;
  };
  dynamic_cast<const Domain_shell_outer_adapted*>(space.get_domain(1))
      ->set_mapping(times_s(1, dynamic_cast<const Domain_shell_outer_adapted*>(old.get_domain(1))->get_outer_radius()));
  dynamic_cast<const Domain_shell_inner_adapted*>(space.get_domain(2))
      ->set_mapping(times_s(2, dynamic_cast<const Domain_shell_inner_adapted*>(old.get_domain(2))->get_inner_radius()));
  Base_tensor basis(space, CARTESIAN_BASIS);
  Scalar nconf(space), nlapse(space), nlogh(space), nphi(space);
  Vector nshift(space, CON, basis);
  auto copy = [&](Scalar& dst, const Scalar& src, double factor) {
    for (int d = 0; d < ndom; ++d) {
      if (src(d).check_if_zero()) { dst.set_domain(d).annule_hard(); continue; }
      Val_domain v(src(d));
      v.coef_i();
      dst.set_domain(d).allocate_conf();
      Index p(space.get_domain(d)->get_nbr_points());
      do dst.set_domain(d).set(p) = factor * v(p); while (p.inc());
    }
  };
  copy(nconf, conf, 1.); copy(nlapse, lapse, 1.); copy(nlogh, logh, 1.); copy(nphi, phi, s);
  for (int i = 1; i <= 3; ++i) copy(nshift.set(i), shift(i), 1.);
  nconf.std_base(); nlapse.std_base(); nshift.std_base(); nlogh.std_base(); nphi.std_base();
  std::filesystem::create_directory("./COs");
  ns.set_outputdir("./COs");
  ns.set_filename("shrunk_ns");
  bco_utils::update_config_NS_radii(space, ns, 1);
  bco_utils::save_to_file(space, ns, nconf, nlapse, nshift, nlogh, nphi);
  bco_utils::update_config_NS_radii(space, bconfig, 1, BCO1);
  std::cout << std::setprecision(10) << "star shrunk by " << s << " (psi_b " << psi_b << "): R " << bconfig(RMID, BCO1) << std::endl;
  return s;
}

// The black hole's conformal factor and lapse as factors of the superposed ones. FUKA's
// superposition, 1 + d1 (psi_NS - 1) + d2 (psi_BH - 1) with the cut-offs d = exp(-(r / w)^4),
// has no BH field left at the star; here psi = (1 + d1 (psi_NS - 1)) psi_BH, and the same
// for the lapse, outside the excision (not in the compactified domain, which FUKA sets
// to 1). With the shrunk star the baryon mass of the guess is then the binary's.
inline void bh_background(kadath_config_boost<BCO_BH_INFO>& bh, config_t& bconfig) {
  FILE* fb = fopen(bh.space_filename().c_str(), "r");
  Space_adapted_bh bhspace(fb);
  Scalar bhconf(bhspace, fb); Scalar bhlapse(bhspace, fb);
  fclose(fb);
  FILE* ff = fopen(bconfig.space_filename().c_str(), "r");
  Space_bhns space(ff);
  Scalar conf(space, ff); Scalar lapse(space, ff); Vector shift(space, ff); Scalar logh(space, ff); Scalar phi(space, ff);
  fclose(ff);
  const double xc2 = bco_utils::get_center(space, space.BH), invw4 = 1. / std::pow(bconfig(DECAY, BCO2), 4);
  for (int d = 0; d < space.get_nbr_domains() - 1; ++d) {
    if (d == space.BH || d == space.BH + 1) continue;
    Val_domain p(conf(d)), n(lapse(d));
    Index pos(space.get_domain(d)->get_nbr_points());
    do {
      Point x(3);
      for (int i = 1; i <= 3; ++i) x.set(i) = space.get_domain(d)->get_cart(i)(pos) - (i == 1 ? xc2 : 0.);
      const double r2 = x(1) * x(1) + x(2) * x(2) + x(3) * x(3), d2 = std::exp(-r2 * r2 * invw4);
      const double pb = bhconf.val_point(x), nb = bhlapse.val_point(x);
      conf.set_domain(d).set(pos) = (p(pos) - d2 * (pb - 1.)) * pb;
      lapse.set_domain(d).set(pos) = (n(pos) - d2 * (nb - 1.)) * nb;
    } while (pos.inc());
  }
  conf.std_base(); lapse.std_base();
  bco_utils::save_to_file(space, bconfig, conf, lapse, shift, logh, phi);
}

// the binary from the isolated objects (rank 0); returns the star's baryon mass: mb_mode
// auto (the TOV value of its ADM mass for chi = 0, else the isolated star's), tov, ns or a number
template <class eos_t>
double superpose(kadath_config_boost<BCO_NS_INFO>& ns, kadath_config_boost<BCO_BH_INFO>& bh, config_t& bconfig, const std::string& mb_mode, double& ns_scale) {
  init_eos<eos_t>(ns.eos<std::string>(EOSFILE), ns.eos<double>(HCUT), ns.eos<int>(INTERP_PTS));
  const double mb_tov = TOV_enthalpy<eos_t>().solve_for_mass(bconfig(MADM, BCO1)).Mb, mb_ns = ns(MB);
  double mb = mb_ns;
  if (mb_mode == "tov" || (mb_mode == "auto" && !(std::fabs(bconfig(CHI, BCO1)) > 0.))) mb = mb_tov;
  else if (mb_mode != "auto" && mb_mode != "ns") mb = std::atof(mb_mode.c_str());
  std::cout << std::setprecision(15) << "Mb " << mb << " (" << mb_mode << "; TOV " << mb_tov << ", isolated star " << mb_ns << ")" << std::endl;
  // KADATH_INITBIN_SHRINK=0: FUKA's superposition of the isolated objects as it is
  const bool shrink = !(std::getenv("KADATH_INITBIN_SHRINK") && std::atoi(std::getenv("KADATH_INITBIN_SHRINK")) == 0);
  if (shrink) ns_scale = shrink_star(ns, bh, bconfig, mb);
  bhns_setup_boosted_3d<eos_t>(ns, bh, bconfig);
  if (shrink) bh_background(bh, bconfig);
  return mb;
}

int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  using InitSolver = Initialize_Solver<config_t>;
  InitSolver::input_configname = "initial_bhns.info";
  InitSolver::rank = rank;
  InitSolver::init_solver(argc, argv);
  config_t bconfig = InitSolver::bconfig;
  bconfig.open_config();
  const int init_res = bconfig(BIN_RES);
  const double requested_mb = bconfig.set(MB, BCO1);
  bconfig.set_filename("initbin");
  bconfig.set(BIN_RES) = init_res;
  // binary parameters (bhns_xcts_setup_bin_config of codes/BHNS/src/solve.cpp)
  check_dist(bconfig(DIST), bconfig(MADM, BCO1), bconfig(MCH, BCO2));
  bconfig.set(REXT) = 2 * bconfig(DIST);
  bconfig.set(Q) = bconfig(MADM, BCO1) / bconfig(MCH, BCO2);
  bconfig.set(COM) = bco_utils::com_estimate(bconfig(DIST), bconfig(MADM, BCO1), bconfig(MCH, BCO2));
  bco_utils::KadathPNOrbitalParams(bconfig, bconfig(MADM, BCO1), bconfig(MCH, BCO2));
  bconfig.set(ADOT) = std::nan("1");
  // These Stable drivers operate in equatorial symmetry and write into this run's COs/.
  config_t rest = bconfig;
  rest.control(USE_BOOSTED_CO) = false;
  const auto nsrest = solve_NS_from_binary(rest, BCO1);
  const auto bhrest = solve_BH_from_binary(rest, BCO2);
  std::string nsfile = nsrest, bhfile = bhrest;
  if (bconfig.control(USE_BOOSTED_CO)) {
    nsfile = solve_NS_from_binary(bconfig, BCO1);
    bhfile = solve_BH_from_binary(bconfig, BCO2);
  } else {
    bconfig = rest;
  }
  if (rank == 0)
    std::cout << "Fresh isolated NS: " << nsfile << "\nFresh isolated BH: " << bhfile << std::endl;
  std::ostringstream mb_mode;
  if (std::isfinite(requested_mb) && requested_mb > 0.) mb_mode << std::setprecision(17) << requested_mb;
  else mb_mode << "auto";
  double mb = 0.;
  if (rank == 0) {
    kadath_config_boost<BCO_NS_INFO> ns(nsfile);
    kadath_config_boost<BCO_BH_INFO> bh(bhfile);
    // the binary's stellar surface is the isolated star's (its h_cut, see EOS.hh Surface_h)
    bconfig.set_eos(HCUT, BCO1) = ns.eos<double>(HCUT);
    const std::string type = ns.eos<std::string>(EOSTYPE);
    double ns_scale = 1.;
    if (type == "Cold_PWPoly") mb = superpose<Cold_PWPoly>(ns, bh, bconfig, mb_mode.str(), ns_scale);
    else if (type == "Cold_Table") mb = superpose<Cold_Table>(ns, bh, bconfig, mb_mode.str(), ns_scale);
    else { std::cerr << "make_initbin_bhns: unknown EOSTYPE " << type << std::endl; MPI_Abort(MPI_COMM_WORLD, 1); }
    std::ofstream manifest("isolated.sources");
    manifest.exceptions(std::ios::badbit | std::ios::failbit);
    manifest << "ROTATED_ISOLATED_V1 " << std::setprecision(17) << ns_scale << "\n";
    for (const auto& file : {nsrest, nsfile, bhrest, bhfile})
      manifest << std::quoted(std::filesystem::relative(file, ".").string()) << "\n";
    manifest.close();
  }
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Bcast(&mb, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  bconfig.open_config();   // (as written by the superposition)
  bconfig.set(MB, BCO1) = mb;
  bconfig.control(SEQUENCES) = false;
  if (rank == 0) {
    bconfig.write_config();
    std::cout << std::setprecision(15) << "initbin written (res " << init_res << "): Mb " << bconfig(MB, BCO1) << ", Mirr " << bconfig(MIRR, BCO2)
              << ", fixed_lapse " << bconfig(FIXED_LAPSE, BCO2) << std::endl;
  }
  MPI_Finalize();
  return EXIT_SUCCESS;
}
