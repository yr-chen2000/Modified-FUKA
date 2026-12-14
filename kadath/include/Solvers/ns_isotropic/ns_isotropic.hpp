#pragma once
/*
 * ns_isotropic: stationary, rigidly rotating (or static) neutron star in 2D,
 * quasi-isotropic coordinates; ns2d's isotropic solver
 * (ns2d/include/Solvers/ns_isotropic, uniform rotation) with its precision fixes
 * as the only path (ns2d's NS2D_UNWEIGHTED, NS2D_FULL_ANGULAR, NS2D_ODD_ANGULAR,
 * NS2D_COMPACT_REGULAR, NS2D_COMPACT_SOURCES, NS2D_REGULAR_CLOSURE,
 * NS2D_PROJECT_CORE, NS2D_MIN_UPDATES=1; dy_EFT/docs/ns2d-convergence-lorene-comparison.md):
 *
 *   ds^2 = -N^2 dt^2 + A^2 (dr^2 + r^2 dth^2) + B^2 r^2 sin^2 th (dphi - w dt)^2,
 *
 * unknowns nu = ln N, lapAterm = ln(A N), lapBterm = (N B - 1) r sin th,
 * wrsint = w r sin th, H = ln h (in the star: domains 0 and 1), and the GRV2
 * factor lamGRV2 of the quadratic source of the A equation (-> 1 with the
 * resolution) with the zero-monopole condition of that source.
 * The surface is H = ln h_s, h_s the specific enthalpy where the pressure
 * vanishes (Surface_h in EOS.hh).
 *
 * Space_polar_adapted: nucleus, the adapted shells inside (1) and outside (2) the
 * surface, [shells], compactified domain. Files: the space and lapAterm, nu, H,
 * lapBterm, wrsint (ns2d's layout of a rotating star).
 */
#include "kadath.hpp"
#include "EOS/EOS.hh"
#include "bco_utilities.hpp"
#include "Solvers/co_solver_utils.hpp"
#include "Solvers/ns_isotropic/ns2d_operators.hpp"
#include "mpi.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace Kadath {
namespace ns2d {

struct Params {
  double madm = std::nan("");   // fixed (Komar volume) ADM mass; NaN: the central enthalpy hc is fixed
  double hc = std::nan("");
  double chi = 0.;              // fixed J / M^2 (with madm); 0: angular frequency omega fixed
  double omega = 0.;
  double qpig = 4. * M_PI;
  int res_init = 9, res = 21;   // resolution (r and theta) of the first solution and the final one
  int nshells = 0;
  double prec = 1e-8;
  int max_iter = 60;
  bool verbose = true;
};

// resolutions from res_init to res (FFT friendly, as ns2d)
inline std::vector<int> ladder(int res_init, int res) {
  std::vector<int> l;
  for (int r : {9, 11, 13, 17, 21, 25, 33, 41, 49, 65, 97})
    if (r >= res_init && r < res) l.push_back(r);
  l.push_back(res);
  return l;
}

template <class eos_t>
class Star {
 public:
  // static star with hc fixed, the surface at r = rmid (FIXED_R) or free (FREE);
  // FINAL: madm (else hc) and chi (else omega) fixed
  enum class Stage { FIXED_R, FREE, FINAL };
  struct Diag { double mb, madm, mk, j, rmin, rmax; };

  explicit Star(const Params& p) : par(p) {
    if (par.chi != 0. && std::isnan(par.madm)) throw std::runtime_error("ns2d: chi is fixed with madm");
  }

  // from the TOV star: at res_init the surface at the TOV radius, then free with hc
  // fixed, then the mass fixing; regrid and solve at each resolution up to res
  void solve() {
    seed();
    stage(Stage::FIXED_R);
    stage(Stage::FREE);
    for (int res : ladder(par.res_init, par.res)) {
      regrid(res);
      stage(Stage::FINAL);
    }
  }

  // continue from a file of this layout (or ns2d's static one: no wrsint); the
  // central enthalpy from its H
  void load(const std::string& dat) {
    FILE* ff = std::fopen(dat.c_str(), "r");
    if (!ff) throw std::runtime_error("ns2d: cannot open " + dat);
    space.reset(new Space_polar_adapted(ff));
    lapA.reset(new Scalar(*space, ff));
    nu.reset(new Scalar(*space, ff));
    logh.reset(new Scalar(*space, ff));
    lapB.reset(new Scalar(*space, ff));
    const long here = std::ftell(ff);
    std::fseek(ff, 0, SEEK_END);
    const bool has_w = std::ftell(ff) > here;
    std::fseek(ff, here, SEEK_SET);
    if (has_w) wrsint.reset(new Scalar(*space, ff));
    else { wrsint.reset(new Scalar(*space)); wrsint->annule_hard(); }
    std::fclose(ff);
    hc = std::exp(bco_utils::get_boundary_val(0, *logh, INNER_BC));
    setup_fields();
  }

  void save(const std::string& dat) const {
    FILE* ff = std::fopen(dat.c_str(), "w");
    space->save(ff);
    lapA->save(ff); nu->save(ff); logh->save(ff); lapB->save(ff); wrsint->save(ff);
    std::fclose(ff);
  }

  // one Newton solve on the current space
  void stage(Stage st) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    const int ndom = space->get_nbr_domains();
    Scalar one(*space);   // (constants and parameters must outlive syst)
    one = 1.;
    one.std_base();
    const double fixedR = rmid;
    const bool fix_madm = (st == Stage::FINAL) && !std::isnan(par.madm);
    const bool fix_chi = (st == Stage::FINAL) && par.chi != 0.;
    double ome = (st == Stage::FINAL) ? par.omega : 0.;
    Param p;
    System_of_eqs syst(*space, 0, ndom - 1);
    init_system(syst, p);
    if (fix_madm) {
      syst.add_var("hc", hc);
      syst.add_cst("Madm", par.madm);
    } else
      syst.add_cst("hc", hc);
    if (fix_chi) {
      syst.add_cst("chi", par.chi);
      syst.add_var("ome", ome);
    } else
      syst.add_cst("ome", ome);
    if (st == Stage::FIXED_R) {
      syst.add_cst("one", one);
      syst.add_cst("fixedR", fixedR);
      syst.add_def("lev = multr(multr(one)) - fixedR * fixedR");
    }
    syst.add_var("lamGRV2", lamGRV2);

    for (int d = 0; d < ndom; ++d) {
      if (d < 2) {   // the star
        syst.add_def(d, "U = multrsint(B / N * (ome - w))");
        syst.add_def(d, "Usq = U*U");
        syst.add_def(d, "Wsq = 1 / (1 - Usq)");
        syst.add_def(d, "W = sqrt(Wsq)");
        syst.add_def(d, "E = Wsq * rho * h - press");
        syst.add_def(d, "Srrtt = press");
        syst.add_def(d, "Spp = press * (1 + Usq) + E * Usq");
        syst.add_def(d, "S = 2 * Srrtt + Spp");
        syst.add_def(d, "pphi = (E + Srrtt) * U");
        syst.add_def(d, "eqnu  = (lap(nu) + angfix3(nu)) + scal(grad(nu), grad(nu + log(B))) "
                        "- B^2 / 2 / N^2 * multrsint(multrsint(scal(grad(w), grad(w)))) - 4piG * A^2 * (E + S)");
        syst.add_def(d, "eqwrsint = (lap(wrsint) + angfixw(wrsint)) - multrsint(scal(grad(w), grad(nu - 3 * log(B))))"
                        "+ 4 * 4piG * N * A^2 / B * pphi");
        syst.add_def(d, "eqBterm = (lap2(lapBterm) + angfixb(lapBterm)) - 2 * 4piG * N * A^2 * multrsint(B) * (2 * Srrtt)");
        syst.add_def(d, "eqAterm = (lap2(lapAterm) + angfix2(lapAterm)) + lamGRV2 * (scal(grad(nu), grad(nu))"
                        "- 3 * B^2 / 4 / N^2 * multrsint(multrsint(scal(grad(w), grad(w))))) - 2 * 4piG * A^2 * Spp");
        // total source of the flat 2D Poisson equation of lapAterm (zero monopole)
        syst.add_def(d, "sigA = 2 * 4piG * A^2 * Spp + lamGRV2 * (3 * B^2 / 4 / N^2 * "
                        "multrsint(multrsint(scal(grad(w), grad(w)))) - scal(grad(nu), grad(nu)))");
        // baryon mass, Komar mass and angular momentum as volume integrals over the star
        syst.add_def(d, "intMb = W * rho * A^2 * B * 4piG / 2");
        syst.add_def(d, "intMkVol = (N * (Wsq * rho * h * (1 + Usq) + 2 * press)"
                        " + 2 * B * Wsq * rho * h * multrsint(w) * U) * A^2 * B * 4piG / 2");
        syst.add_def(d, "intJvol = rho * h * Wsq * Brsint * U * A^2 * B * 4piG / 2");
        syst.add_def(d, "firstint = H + log(N) - 0.5 * log(Wsq)");
      } else {
        syst.add_eq_full(d, "H = Hs");
        if (d < ndom - 1) {
          syst.add_def(d, "eqnu  = lap(nu) + scal(grad(nu), grad(nu + log(B))) "
                          "- B^2 / 2 / N^2 * multrsint(multrsint(scal(grad(w), grad(w))))");
          syst.add_def(d, "eqwrsint = lap(wrsint) - multrsint(scal(grad(w), grad(nu - 3 * log(B))))");
          syst.add_def(d, "eqBterm = lap2(lapBterm)");
          syst.add_def(d, "eqAterm = lap2(lapAterm) + lamGRV2 * (scal(grad(nu), grad(nu))"
                          "- 3 * B^2 / 4 / N^2 * multrsint(multrsint(scal(grad(w), grad(w)))))");
          syst.add_def(d, "sigA = lamGRV2 * (3 * B^2 / 4 / N^2 * multrsint(multrsint(scal(grad(w), grad(w))))"
                          " - scal(grad(nu), grad(nu)))");
        } else {
          // compactified domain: r^2 times the equations, without divisions by r
          // (shiftsq = r^4 sin^2 th |grad w|^2, nusq = r^2 |grad nu|^2)
          syst.add_def(d, "shiftsq = (regdr(wrsint)-wrsint)^2 + (regdt(wrsint)-regct(wrsint))^2");
          syst.add_def(d, "nusq = regdr(nu)^2 + regdt(nu)^2");
          syst.add_def(d, "eqnu = creg3(nu) + regdr(nu)*regdr(nu+log(B)) + regdt(nu)*regdt(nu+log(B)) - B^2 / 2 / N^2 * shiftsq");
          syst.add_def(d, "eqwrsint = cregv(wrsint) - (regdr(wrsint)-wrsint)*regdr(nu-3*log(B)) "
                          "- (regdt(wrsint)-regct(wrsint))*regdt(nu-3*log(B))");
          syst.add_def(d, "eqBterm = creg2(lapBterm)");
          syst.add_def(d, "eqAterm = creg2(lapAterm) + lamGRV2 * (nusq - 3 * B^2 / 4 / N^2 * shiftsq)");
          syst.add_def(d, "sigA = lamGRV2 * (3 * B^2 / 4 / N^2 * shiftsq - nusq)");
        }
      }
    }

    space->add_eq(syst, "eqnu=0", "nu", "dn(nu)");
    space->add_eq(syst, "eqAterm=0", "lapAterm", "dn(lapAterm)");
    space->add_eq(syst, "eqBterm=0", "lapBterm", "dn(lapBterm)");
    space->add_eq(syst, "eqwrsint=0", "wrsint", "dn(wrsint)");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "nu=0");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "lapAterm=0");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "lapBterm=0");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "wrsint=0");
    syst.add_eq_bc(1, OUTER_BC, (st == Stage::FIXED_R) ? "lev = 0" : "H = Hs");
    syst.add_eq_first_integral(0, 1, "firstint", "h - hc");
    space->add_eq_int_volume(syst, ndom, "regplane(sigA) = 0");
    if (fix_madm)
      space->add_eq_int_volume(syst, 2, "integvolume(intMkVol) = Madm");
    if (fix_chi)
      space->add_eq_int_volume(syst, 2, "integvolume(intJvol) = chi * Madm * Madm");

    if (rank == 0 && par.verbose)
      std::cout << "ns2d: res " << space->get_domain(1)->get_nbr_points()(0) << ", "
                << (st == Stage::FIXED_R ? "static, surface at r = " + std::to_string(fixedR)
                    : st == Stage::FREE ? "static, hc " + std::to_string(hc)
                    : (fix_madm ? "M_ADM " + std::to_string(par.madm) : "hc " + std::to_string(hc))
                      + (fix_chi ? ", chi " + std::to_string(par.chi) : ", Omega " + std::to_string(ome)))
                << std::endl;
    double conv = 0.;
    for (int ite = 1;; ++ite) {
      // (at least one update: a solution read or regridded is not converged at prec)
      const bool done = syst.do_newton(ite == 1 ? 0. : par.prec, conv);
      diagnostics(syst);
      if (rank == 0 && par.verbose)
        std::cout << std::setprecision(12) << "ns2d it " << ite << ": error " << conv << ", Mb " << diag.mb
                  << ", Madm " << diag.madm << ", Mk " << diag.mk << ", J " << diag.j << ", R " << diag.rmin
                  << " " << diag.rmax << ", hc " << hc << ", Omega " << ome << ", lamGRV2 " << lamGRV2 << std::endl;
      if (done) break;
      if (ite >= par.max_iter) throw std::runtime_error("ns2d: maximum number of iterations reached");
    }
    if (st == Stage::FINAL) omega = ome;
  }

  // the solution interpolated on a new space at resolution res, built from its surface
  // (ns2d's regrid: inner radius rmin / 2, outer radius of the adapted shell gold * rmax)
  void regrid(int res) {
    const Space_polar_adapted& old = *space;
    const int ndom = 4 + par.nshells;
    const auto [r_min, r_max] = bco_utils::get_rmin_rmax(old, 1);
    rin = 0.5 * r_min; rmid = r_max; rout = bco_utils::gold_ratio * r_max;
    Array<double> bounds(ndom - 1);
    bounds.set(0) = rin; bounds.set(1) = rmid; bounds.set(2) = rout;
    for (int b = 3; b < ndom - 1; ++b) bounds.set(b) = 2. * bounds(b - 1);
    Dim_array nbr(2);
    nbr.set(0) = res; nbr.set(1) = res;
    std::unique_ptr<Space_polar_adapted> sp(new Space_polar_adapted(old.get_type_base(), old.get_domain(0)->get_center(), nbr, bounds, nbr));
    {
      const Scalar old_radius(radius_field());
      bco_utils::interp_adapted_mapping(dynamic_cast<const Domain_polar_shell_outer_adapted*>(sp->get_domain(sp->ADAPTED_OUTER)), 1, old_radius);
      bco_utils::interp_adapted_mapping(dynamic_cast<const Domain_polar_shell_inner_adapted*>(sp->get_domain(sp->ADAPTED_INNER)), 1, old_radius);
    }

    Scalar A(*sp);
    A.annule_hard(); A.std_base();
    Scalar B(A), W(A), n(A), H(A);
    A.import(*lapA); n.import(*nu); H.import(*logh); B.import(*lapB); W.import(*wrsint);
    A.std_base(); n.std_base(); H.std_base();
    Scalar one(*sp);
    one = 1.;
    one.std_base();
    const Scalar rsint(one.mult_r().mult_sin_theta());
    for (int d = 0; d < ndom; ++d) {
      B.set_domain(d).set_base() = rsint(d).get_base();
      W.set_domain(d).set_base() = rsint(d).get_base();
    }
    lapA.reset(new Scalar(A)); nu.reset(new Scalar(n)); logh.reset(new Scalar(H));
    lapB.reset(new Scalar(B)); wrsint.reset(new Scalar(W));
    space = std::move(sp);
    setup_fields();
  }

  // the radius in each domain, the surface R(theta) in the outer adapted shell (for
  // the mapping of adapted domains of a new space, also a 3D one)
  Scalar radius_field() const {
    Scalar r(*space);
    r = 0.;
    for (int d = 0; d < space->get_nbr_domains(); ++d) r.set_domain(d) = space->get_domain(d)->get_radius();
    r.set_domain(space->ADAPTED_OUTER) = dynamic_cast<const Domain_polar_shell_outer_adapted*>(space->get_domain(space->ADAPTED_OUTER))->get_outer_radius();
    r.std_base();
    return r;
  }

  // a definition of the system (N, A, B, w, ...) for the current solution
  Scalar value(const char* name) {
    Param p;
    System_of_eqs syst(*space, 0, space->get_nbr_domains() - 1);
    init_system(syst, p);
    return Scalar(syst.give_val_def(name)());
  }

  Params par;
  double hc = 0., omega = 0., lamGRV2 = 1.;
  double rin = 0., rmid = 0., rout = 0.;
  Diag diag{};
  std::unique_ptr<Space_polar_adapted> space;
  std::unique_ptr<Scalar> lapA, nu, logh, lapB, wrsint;

  // TOV star (M_ADM or hc) interpolated on the space of res_init (ns2d's setup)
  void seed() {
    using namespace Kadath::Margherita;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::streambuf* out = std::cout.rdbuf();
    if (rank != 0) std::cout.rdbuf(nullptr);   // (the TOV solver prints)
    MargheritaTOV<eos_t> tov;
    const bool above_max = !std::isnan(par.madm) && tov.solve_for_MADM(par.madm);
    if (std::isnan(par.madm)) tov.solve(EOS<eos_t, DENSITY>::get(par.hc));
    std::cout.rdbuf(out);
    if (above_max) throw std::runtime_error("ns2d: M_ADM above the maximum TOV mass");
    rmid = tov.radius; rin = 0.5 * rmid; rout = bco_utils::gold_ratio * rmid;
    const int ndom = 4 + par.nshells;
    Array<double> bounds(ndom - 1);
    bounds.set(0) = rin; bounds.set(1) = rmid; bounds.set(2) = rout;
    for (int b = 3; b < ndom - 1; ++b) bounds.set(b) = 2. * bounds(b - 1);
    Dim_array nbr(2);
    nbr.set(0) = par.res_init; nbr.set(1) = par.res_init;
    Point center(2);
    center.set(1) = 0.; center.set(2) = 0.;
    space.reset(new Space_polar_adapted(CHEB_TYPE, center, nbr, bounds));
    const Space_polar_adapted& sp = *space;

    Scalar lapse(sp), conf(sp), H(sp), r(sp);
    lapse = 1.; conf = 1.;
    H.annule_hard(); r.annule_hard();
    for (int d = 0; d < ndom; ++d) r.set_domain(d) = sp.get_domain(d)->get_radius();
    const Dim_array npts = sp.get_domain(ndom - 1)->get_nbr_points();
    Index pc(npts);
    pc.set(0) = npts(0) - 1;
    for (int j = 0; j < npts(1); ++j) { pc.set(1) = j; r.set_domain(ndom - 1).set(pc) = 1e10; }
    auto lintp = setup_interpolator_from_TOV(tov);
    enum { LAPSE = 0, RHO, CONF };
    hc = par.hc;
    for (int d = 0; d < ndom; ++d) {
      Index pos(sp.get_domain(d)->get_nbr_points());
      do {
        const auto v = lintp.interpolate_all(r(d)(pos));
        const double h = EOS<eos_t, DENSITY>::h_cold__rho((v[RHO] <= 0) ? 1e-15 : v[RHO]);
        if (!std::isnan(par.madm) && d == 0 && pos(0) == 0 && pos(1) == 0) hc = h;
        H.set_domain(d).set(pos) = std::log(std::max(h, Surface_h<eos_t>::value()));
        lapse.set_domain(d).set(pos) = v[LAPSE];
        conf.set_domain(d).set(pos) = v[CONF];
      } while (pos.inc());
    }
    for (int d = sp.ADAPTED_INNER; d < ndom; ++d) H.set_domain(d) = std::log(Surface_h<eos_t>::value());
    // outside the TOV radius: 1 + c / r from the inner boundary of the domain (shells:
    // of the previous one)
    for (int d = 3; d < ndom; ++d) {
      pc.set_start();
      const Val_domain decay(r(d)(pc) / r(d));
      if (d > 3) pc.set(0) = npts(0) - 1;
      const int ds = (d > 3) ? d - 1 : d;
      conf.set_domain(d) = 1 + (conf(ds)(pc) - 1) * decay;
      lapse.set_domain(d) = 1 + (lapse(ds)(pc) - 1) * decay;
    }
    Scalar A(conf * conf);
    A.std_base(); lapse.std_base();
    auto slog = [](const Scalar& s) { Scalar l(s, false); for (int d = 0; d < s.get_nbr_domains(); ++d) l.set_domain(d) = log(s(d)); return l; };
    nu.reset(new Scalar(slog(lapse)));
    lapA.reset(new Scalar(*nu + slog(A)));
    logh.reset(new Scalar(H));
    logh->std_base(); nu->std_base(); lapA->std_base();
    const Scalar tmp(lapse * A - 1);
    lapB.reset(new Scalar(tmp.mult_r().mult_sin_theta()));
    wrsint.reset(new Scalar(sp));
    wrsint->annule_hard();
    setup_fields();
  }

 private:
  // bases, and the fields of the nucleus projected on the Galerkin (regular) subspace
  // that the Newton corrections preserve (ns2d: NS2D_PROJECT_CORE)
  void setup_fields() {
    ns_iso_project_core(*nu); ns_iso_project_core(*lapA);
    ns_iso_project_core(*logh); ns_iso_project_core(*lapB);
    wrsint->affect_parameters();
    wrsint->set_parameters()->set_m_quant() = 1;
    wrsint->std_base();
    ns_iso_project_core(*wrsint);
  }

  void init_system(System_of_eqs& syst, Param& p) {
    const int ndom = space->get_nbr_domains();
    syst.add_ope("angfix2", &ns_iso_angular_action<false>, nullptr);
    syst.add_ope("angfix3", &ns_iso_angular_action<true>, nullptr);
    syst.add_ope("angfixb", &ns_iso_angular_action<2>, nullptr);
    syst.add_ope("angfixw", &ns_iso_angular_action<3>, nullptr);
    syst.add_ope("creg2", &ns_iso_compact_action<0>, nullptr);
    syst.add_ope("creg3", &ns_iso_compact_action<1>, nullptr);
    syst.add_ope("cregv", &ns_iso_compact_action<2>, nullptr);
    syst.add_ope("regdr", &ns_iso_compact_first<0>, nullptr);
    syst.add_ope("regdt", &ns_iso_compact_first<1>, nullptr);
    syst.add_ope("regct", &ns_iso_compact_first<2>, nullptr);
    syst.add_ope("regplane", &ns_iso_regular_plane, nullptr);
    syst.add_cst("4piG", par.qpig);
    syst.add_cst("Hs", std::log(Surface_h<eos_t>::value()));
    syst.add_var("H", *logh);
    syst.add_var("nu", *nu);
    syst.add_var("lapAterm", *lapA);
    syst.add_var("lapBterm", *lapB);
    syst.add_var("wrsint", *wrsint);
    syst.add_def("N = exp(nu)");
    syst.add_def("A = exp(lapAterm - nu)");
    syst.add_def("B = (divrsint(lapBterm) + 1) / N");
    syst.add_def("w = divrsint(wrsint)");
    syst.add_def("Brsint = multrsint(B)");
    syst.add_def(ndom - 1, "intMk = dr(N) / 4piG");
    syst.add_def("h = exp(H)");
    syst.add_ope("press", &EOS<eos_t, PRESSURE>::action, &p);
    syst.add_ope("rho", &EOS<eos_t, DENSITY>::action, &p);
    syst.add_def("rho = rho(h)");
    syst.add_def("press = press(h)");
  }

  void diagnostics(System_of_eqs& syst) {
    auto star = [&](const char* name) {
      const Scalar f(syst.give_val_def(name)());
      return f(0).integ_volume() + f(1).integ_volume();
    };
    const int ndom = space->get_nbr_domains();
    const Val_domain mk(syst.give_val_def("intMk")()(ndom - 1));
    const auto rs = bco_utils::get_rmin_rmax(*space, 1);
    diag = Diag{star("intMb"), star("intMkVol"), space->get_domain(ndom - 1)->integ(mk, OUTER_BC), star("intJvol"), rs[0], rs[1]};
  }
};

}  // namespace ns2d
}  // namespace Kadath
