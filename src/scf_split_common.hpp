#pragma once
// Helpers shared by the split SCF solvers (scf_split_bns, scf_split_bhns): MPI layout,
// point-wise field operations, the chord iteration on a cached LU, the run profile and
// the parallel import used by the regrids.
#include "mpi.h"
#include "kadath.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <initializer_list>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace scf {
using namespace Kadath;

inline int g_rank = 0, g_nproc = 1, g_nnodes = 1;
inline MPI_Comm g_node_comm = MPI_COMM_NULL;
#define OUT if (scf::g_rank == 0) std::cout

// rank, size, node communicator and node count (after MPI_Init)
inline void mpi_layout() {
  MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &g_nproc);
  MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &g_node_comm);
  int node_rank, leader;
  MPI_Comm_rank(g_node_comm, &node_rank);
  leader = (node_rank == 0);
  MPI_Allreduce(&leader, &g_nnodes, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
}

inline double env_or(const char* name, double def) { const char* e = std::getenv(name); return e ? std::atof(e) : def; }

// Check each norm individually: std::max can hide a NaN in one of its operands.
inline bool finite_below(double tolerance, std::initializer_list<double> norms) {
  if (!std::isfinite(tolerance) || tolerance <= 0.) return false;
  for (double x : norms) if (!std::isfinite(x) || x < 0. || x >= tolerance) return false;
  return true;
}

inline bool convergence_met(double field_tol, double residual_tol,
                            std::initializer_list<double> changes,
                            std::initializer_list<double> residuals, bool matter_done) {
  return matter_done && finite_below(field_tol, changes) && finite_below(residual_tol, residuals);
}

inline double residual_norm(const Array<double>& residual) {
  double norm = 0.;
  for (int i = 0; i < residual.get_size(0); ++i) {
    if (!std::isfinite(residual(i))) return std::numeric_limits<double>::infinity();
    norm = std::max(norm, std::fabs(residual(i)));
  }
  return norm;
}

// f <- f_old + w (f - f_old), point-wise
inline void relax_scalar(Scalar& f, const Scalar& f_old, double w) {
  const Space& space = f.get_space();
  for (int d = 0; d < space.get_nbr_domains(); ++d) {
    if (f(d).check_if_zero() && f_old(d).check_if_zero()) continue;
    Index pos(space.get_domain(d)->get_nbr_points());
    const bool zn = f(d).check_if_zero(), zo = f_old(d).check_if_zero();
    Val_domain vn(f(d)), vo(f_old(d));
    f.set_domain(d).allocate_conf();
    do {
      const double n = zn ? 0. : vn(pos), o = zo ? 0. : vo(pos);
      f.set_domain(d).set(pos) = o + w * (n - o);
    } while (pos.inc());
  }
}
// max |a - b| / max |b| over the domains dmin..dmax (collocation points)
inline double max_rel_diff(const Scalar& a, const Scalar& b, int dmin, int dmax) {
  double m = 0., scale = 0.;
  for (int d = dmin; d <= dmax; ++d) {
    const bool za = a(d).check_if_zero(), zb = b(d).check_if_zero();
    Index pos(a.get_space().get_domain(d)->get_nbr_points());
    do {
      const double va = za ? 0. : a(d)(pos), vb = zb ? 0. : b(d)(pos);
      if (!std::isfinite(va) || !std::isfinite(vb)) return std::numeric_limits<double>::infinity();
      m = std::max(m, std::fabs(va - vb));
      scale = std::max(scale, std::fabs(vb));
    } while (pos.inc());
  }
  return m / (scale > 0. ? scale : 1.);
}
// point-wise values of a Scalar that may be flagged zero in a domain
inline double valv(const Scalar& f, int d, const Index& pos) { return f(d).check_if_zero() ? 0. : f(d)(pos); }

// chord iteration on the cached LU of a linear system: the LU of the first call is
// kept across iterations (the operators change little once the surfaces settle)
// and rebuilt when the residual stalls. The first call sets the target to
// max(1e-11, eta * residual) (inexact solves while the SCF is far from its fixed
// point). Returns the residual before the last correction when that was taken at the
// round-off floor (not re-evaluated: the next iteration solves a new system), else
// the final residual.
inline double linear_solve(System_of_eqs& syst, int tag, double eta) {
  const double prec = 1.e-11;
  System_of_eqs::reset_cached_step(tag);
  double target = prec, err = 1., best = 1.e300; bool done = false; int slow = 0, refact = 0, bounce = 0;
  for (int k = 0; k < 24 && !done; ++k) {
    const bool rebuild = (slow >= 2 && refact < 3 && best > 1.e-7);
    if (rebuild) { ++refact; slow = 0; }
    done = syst.do_linear_cached(target, err, tag, rebuild);
    if (k == 0) target = std::max(prec, eta * err);
    if (done || err < 3.e-9) return err;   // round-off floor (~4e-10 for N at res 17)
    if (err < best) { slow = (err > 0.3 * best) ? slow + 1 : 0; best = err; bounce = 0; }
    else if (++bounce > 8) break;
  }
  // (stalled: the residual after the last correction, which do_linear_cached halves
  // back when it made the residual grow)
  for (int k = 0; k < 6 && !done; ++k) done = syst.do_linear_cached(1.e300, err, tag, false);
  return err;
}

// ---------------- run profile: wall-clock time per stage, memory ----------------
inline double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// memory in GiB: max over the ranks of the process peak (VmHWM); per node the sum
// over its ranks of the current resident size (VmRSS) and of the peaks (an upper
// bound on the node's peak), max over the nodes. Collective.
struct Mem_report { double rank_hwm = 0., node_rss = 0., node_hwm = 0.; };
inline Mem_report mem_report() {
  double rss = 0., hwm = 0.;
  std::ifstream f("/proc/self/status");
  std::string line;
  while (std::getline(f, line)) {
    if (line.rfind("VmRSS:", 0) == 0) rss = std::atof(line.c_str() + 6) / 1048576.;
    else if (line.rfind("VmHWM:", 0) == 0) hwm = std::atof(line.c_str() + 6) / 1048576.;
  }
  double loc[2] = {rss, hwm}, node[2];
  MPI_Allreduce(loc, node, 2, MPI_DOUBLE, MPI_SUM, g_node_comm);
  double v[3] = {hwm, node[0], node[1]}, mx[3];
  MPI_Allreduce(v, mx, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return {mx[0], mx[1], mx[2]};
}

// stage times of one iteration and of the whole run (rank 0's clock)
struct Stage_clock {
  std::vector<std::pair<std::string, double>> it, total;
  double t_last = 0.;
  static void add(std::vector<std::pair<std::string, double>>& v, const std::string& n, double dt) {
    for (auto& e : v) if (e.first == n) { e.second += dt; return; }
    v.emplace_back(n, dt);
  }
  void start() { it.clear(); t_last = now_s(); }
  void lap(const std::string& n) { const double t = now_s(); add(it, n, t - t_last); add(total, n, t - t_last); t_last = t; }
};

using Lu_stats = System_of_eqs::Cached_lu_stats;
inline std::string lu_delta(const Lu_stats& a, const Lu_stats& b) {   // b - a, as text
  std::ostringstream o;
  o << std::setprecision(3) << "res " << b.n_resid - a.n_resid << "x " << b.t_resid - a.t_resid << " s, solve " << b.n_solve - a.n_solve
    << "x " << b.t_solve - a.t_solve << " s";
  if (b.n_factor > a.n_factor)
    o << ", factor " << b.n_factor - a.n_factor << "x n=" << b.n << " (columns " << b.t_columns - a.t_columns << " s, redist "
      << b.t_redist - a.t_redist << " s, pdgetrf " << b.t_lu - a.t_lu << " s)";
  return o.str();
}

// Profile of one SCF run: iteration times, stage times, the linear systems' costs
// (by tag) and the memory peaks
struct Run_profile {
  std::vector<std::pair<int, const char*>> tags;
  Stage_clock clock;
  std::vector<double> t_iter;
  std::vector<Lu_stats> lu_start, lu_it0;
  Mem_report mem_max;
  explicit Run_profile(std::vector<std::pair<int, const char*>> t) : tags(std::move(t)) {
    for (const auto& [tag, name] : tags) lu_start.push_back(System_of_eqs::cached_lu_stats(tag));
  }
  void start_iteration() {
    clock.start();
    lu_it0.clear();
    for (const auto& [tag, name] : tags) lu_it0.push_back(System_of_eqs::cached_lu_stats(tag));
  }
  // after an iteration started at t0 (collective: memory)
  void end_iteration(int it, double t0) {
    const Mem_report mem = mem_report();
    mem_max.rank_hwm = std::max(mem_max.rank_hwm, mem.rank_hwm);
    mem_max.node_rss = std::max(mem_max.node_rss, mem.node_rss);
    mem_max.node_hwm = std::max(mem_max.node_hwm, mem.node_hwm);
    t_iter.push_back(now_s() - t0);
    if (g_rank != 0) return;
    std::ostringstream o;
    o << std::setprecision(3) << "TIME it " << it + 1 << ": " << t_iter.back() << " s |";
    for (const auto& [n, t] : clock.it) o << " " << n << " " << t;
    for (size_t k = 0; k < tags.size(); ++k) o << " | " << tags[k].second << ": " << lu_delta(lu_it0[k], System_of_eqs::cached_lu_stats(tags[k].first));
    std::cout << o.str() << std::endl;
    std::cout << std::setprecision(3) << "MEM it " << it + 1 << ": max process peak " << mem.rank_hwm << " GiB | node resident " << mem.node_rss
              << " GiB | node sum of process peaks " << mem.node_hwm << " GiB (max over nodes)" << std::endl;
  }
  void summary(std::ostringstream& o, bool converged) const {
    const int niter = (int)t_iter.size();
    double t_all = 0.;
    for (double t : t_iter) t_all += t;
    std::vector<double> rest(t_iter.begin() + std::min<size_t>(1, t_iter.size()), t_iter.end());
    std::sort(rest.begin(), rest.end());
    double t_rest = 0.;
    for (double t : rest) t_rest += t;
    o << std::setprecision(4);
    o << "PROFILE scf: " << niter << " iterations, " << (converged ? "converged" : "NOT converged") << ", " << t_all << " s"
      << " (iteration 1: " << (t_iter.empty() ? 0. : t_iter[0]) << " s; iterations 2.." << niter << ": mean "
      << (rest.empty() ? 0. : t_rest / rest.size()) << " s, median " << (rest.empty() ? 0. : rest[rest.size() / 2]) << " s)\n";
    o << "PROFILE stages (s, % of the iterations):";
    for (const auto& [n, t] : clock.total) o << " " << n << " " << t << " (" << std::setprecision(3) << 100. * t / t_all << "%)" << std::setprecision(4);
    o << "\n";
    for (size_t k = 0; k < tags.size(); ++k) {
      const Lu_stats& a = lu_start[k];
      const Lu_stats& b = System_of_eqs::cached_lu_stats(tags[k].first);
      // (dense factors: redistribution and pdgetrf; by blocks: the blocks and the border system)
      o << "PROFILE system " << tags[k].second << ": n = " << b.n << ", " << b.n_factor - a.n_factor << " factorisations: columns "
        << b.t_columns - a.t_columns << " s, redistribution or blocks " << b.t_redist - a.t_redist << " s, LU (dense or border) "
        << b.t_lu - a.t_lu << " s | " << b.n_resid - a.n_resid << " residuals " << b.t_resid - a.t_resid << " s | "
        << b.n_solve - a.n_solve << " back-substitutions " << b.t_solve - a.t_solve << " s\n";
    }
    o << "PROFILE memory (GiB, sampled after every iteration): max process peak " << mem_max.rank_hwm << ", max node resident "
      << mem_max.node_rss << ", max node sum of process peaks " << mem_max.node_hwm << "\n";
  }
};

// Anderson acceleration of the SCF map x -> G(x): the next state is
// G(x_k) - sum_j gamma_j (G(x_j+1) - G(x_j)), gamma the least-squares fit (weights w) of
// the residual f_k = G(x_k) - x_k by the differences of the last m residuals (modified
// Gram-Schmidt, newest first; nearly dependent differences dropped). The history
// restarts when the residual grew by more than 2, and the step is refused (G(x_k)
// kept) when it exceeds 10 residuals. The coefficients are rank 0's on every rank.
// From the first growth on the mixing is damped (KADATH_SCF_ANDERSON_BETA, default 0.3; 1 = off):
// x_k+1 = (1 - beta) (x_k - sum gamma dx) + beta (G(x_k) - sum gamma dG), and x_k + beta (G(x_k) - x_k)
// with an empty history. Near mass shedding the split map of a table NS has an oscillating mode
// (eigenvalue ~ -3: the surface follows small changes of H) that the undamped restart x -> G(x) amplifies.
class Anderson {
 public:
  explicit Anderson(int m) : m(m), beta_damp(env_or("KADATH_SCF_ANDERSON_BETA", 0.3)) {}
  void clear() { hx.clear(); hg.clear(); }
  // true with xn set when it extrapolates
  bool step(const std::vector<double>& xk, const std::vector<double>& gk, const std::vector<double>& w, std::vector<double>& xn, int it) {
    const size_t L = xk.size();
    auto wnorm = [&](const std::vector<double>& a, const std::vector<double>& b) {
      double sum = 0.; for (size_t i = 0; i < L; ++i) { const double d = w[i] * (a[i] - b[i]); sum += d * d; } return std::sqrt(sum);
    };
    const double fk = wnorm(gk, xk);
    if (!hx.empty() && fk > 2. * wnorm(hg.back(), hx.back())) {
      clear(); OUT << "ANDERSON reset (residual grew)" << std::endl;
      if (beta_damp < 1. && !damped) { damped = true; OUT << "ANDERSON damped mixing from now on, beta " << beta_damp << std::endl; }
    }
    hx.push_back(xk); hg.push_back(gk);
    while ((int)hx.size() > m + 1) { hx.erase(hx.begin()); hg.erase(hg.begin()); }
    const int nh = (int)hx.size() - 1;
    const double beta = damped ? beta_damp : 1.;
    if (nh < 1) {
      if (beta == 1.) return false;
      xn.resize(L); for (size_t l = 0; l < L; ++l) xn[l] = xk[l] + beta * (gk[l] - xk[l]);
      OUT << std::setprecision(4) << "ANDERSON it " << it + 1 << ": damped step beta " << beta << ", |f| " << fk << std::endl;
      return true;
    }
    std::vector<std::vector<double>> q;
    std::vector<int> col;
    std::vector<std::vector<double>> R(nh, std::vector<double>(nh, 0.));
    for (int j = nh - 1; j >= 0; --j) {
      std::vector<double> a(L);
      for (size_t i = 0; i < L; ++i) a[i] = w[i] * ((hg[j + 1][i] - hx[j + 1][i]) - (hg[j][i] - hx[j][i]));
      double an = 0.; for (double x : a) an += x * x; an = std::sqrt(an);
      const int c = (int)q.size();
      for (int i = 0; i < c; ++i) { double r = 0.; for (size_t l = 0; l < L; ++l) r += q[i][l] * a[l]; R[i][c] = r; for (size_t l = 0; l < L; ++l) a[l] -= r * q[i][l]; }
      double rn = 0.; for (double x : a) rn += x * x; rn = std::sqrt(rn);
      if (!(rn > 1e-8 * an)) break;
      R[c][c] = rn;
      for (double& x : a) x /= rn;
      q.push_back(a); col.push_back(j);
    }
    int nc = (int)q.size();
    std::vector<double> gamma(nc, 0.), qb(nc, 0.);
    for (int i = 0; i < nc; ++i) for (size_t l = 0; l < L; ++l) qb[i] += q[i][l] * w[l] * (gk[l] - xk[l]);
    for (int i = nc - 1; i >= 0; --i) { double t = qb[i]; for (int k = i + 1; k < nc; ++k) t -= R[i][k] * gamma[k]; gamma[i] = t / R[i][i]; }
    MPI_Bcast(&nc, 1, MPI_INT, 0, MPI_COMM_WORLD);
    gamma.resize(nc); col.resize(nc);
    MPI_Bcast(gamma.data(), nc, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(col.data(), nc, MPI_INT, 0, MPI_COMM_WORLD);
    xn = gk;
    for (int i = 0; i < nc; ++i) { const int j = col[i]; for (size_t l = 0; l < L; ++l) xn[l] -= gamma[i] * (hg[j + 1][l] - hg[j][l]); }
    if (beta < 1.) {
      std::vector<double> xa(xk);
      for (int i = 0; i < nc; ++i) { const int j = col[i]; for (size_t l = 0; l < L; ++l) xa[l] -= gamma[i] * (hx[j + 1][l] - hx[j][l]); }
      for (size_t l = 0; l < L; ++l) xn[l] = (1. - beta) * xa[l] + beta * xn[l];
    }
    const double stepn = wnorm(xn, gk);
    OUT << std::setprecision(4) << "ANDERSON it " << it + 1 << ": " << nc << " differences, |f| " << fk << ", |x_new - G(x)| " << stepn << ", gamma";
    for (double gm : gamma) OUT << " " << gm;
    OUT << std::endl;
    if (stepn > 10. * fk) {
      hx.erase(hx.begin(), hx.end() - 1); hg.erase(hg.begin(), hg.end() - 1);
      OUT << "ANDERSON reset (step too large)" << std::endl;
      return false;
    }
    return true;
  }
 private:
  int m;
  double beta_damp;
  bool damped = false;
  std::vector<std::vector<double>> hx, hg;
};

// Scalar::import with the points dealt out over the ranks (collective, for the
// regrids on every rank). The points at infinity, which Scalar::import leaves unset
// (whatever the memory pool held), take the value at r = 1e12 in their direction
// (P^-7 appears in the first sources: 0 there gave NaN).
inline void import_parallel(Scalar& dst, const Scalar& src) {
  const Space& sp = dst.get_space();
  const int ndom = sp.get_nbr_domains();
  long total = 0;
  for (int d = 0; d < ndom; ++d) {
    const Dim_array& np = sp.get_domain(d)->get_nbr_points();
    long c = 1;
    for (int k = 0; k < np.get_ndim(); ++k) c *= np(k);
    total += c;
  }
  std::vector<double> buf(total, 0.);
  long n = 0;
  for (int d = 0; d < ndom; ++d) {
    const Dim_array& np = sp.get_domain(d)->get_nbr_points();
    Index pos(np);
    do {
      if (n % g_nproc == g_rank) {
        Point xx(3);
        if (d == ndom - 1 && pos(0) == np(0) - 1) {
          Index pin(pos);
          pin.set(0) = np(0) - 2;
          const Point c = sp.get_domain(d)->get_center();
          double r = 0.;
          for (int i = 1; i <= 3; ++i) { xx.set(i) = sp.get_domain(d)->get_cart(i)(pin) - c(i); r += xx(i) * xx(i); }
          r = std::sqrt(r);
          for (int i = 1; i <= 3; ++i) xx.set(i) = c(i) + 1e12 * xx(i) / r;
        } else
          for (int i = 1; i <= 3; ++i) xx.set(i) = sp.get_domain(d)->get_cart(i)(pos);
        buf[n] = src.val_point(xx);
      }
      ++n;
    } while (pos.inc());
  }
  MPI_Allreduce(MPI_IN_PLACE, buf.data(), (int)total, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  n = 0;
  for (int d = 0; d < ndom; ++d) {
    dst.set_domain(d).allocate_conf();
    Index pos(sp.get_domain(d)->get_nbr_points());
    do dst.set_domain(d).set(pos) = buf[n++]; while (pos.inc());
  }
}

// Fields of `src_space` onto `dst_space` (the same domains; grids differ only in the
// domains listed in `moved`, by moved boundaries): there each field is evaluated with
// the expansion of the SAME domain of the source space (Scalar::val_point takes the
// highest-index domain containing a point, i.e. a neighbour for every boundary point,
// whose expansion agrees there only to the matching accuracy), the points dealt out
// over the ranks; elsewhere copied by index. Collective.
inline void copy_fields_onto(const Space& src_space, const std::vector<const Scalar*>& src, const Space& dst_space,
                             const std::vector<Scalar*>& dst, const std::vector<int>& moved) {
  auto is_moved = [&](int d) { return std::find(moved.begin(), moved.end(), d) != moved.end(); };
  const size_t nf = src.size();
  std::vector<double> buf;
  for (int pass = 0; pass < 2; ++pass) {
    long n = 0;
    for (int d = 0; d < dst_space.get_nbr_domains(); ++d) {
      Index pos(dst_space.get_domain(d)->get_nbr_points());
      for (size_t f = 0; f < nf; ++f) if (pass == 1) dst[f]->set_domain(d).allocate_conf();
      std::vector<Array<double>> cfs;
      if (pass == 0 && is_moved(d))
        for (size_t f = 0; f < nf; ++f) {
          if (!(*src[f])(d).check_if_zero()) (*src[f])(d).coef();
          cfs.push_back((*src[f])(d).check_if_zero() ? Array<double>(1) : (*src[f])(d).get_coef());
        }
      do {
        Point p(3);
        const bool mine = is_moved(d) && (n % g_nproc == g_rank);
        if (pass == 0 && mine) for (int k = 1; k <= 3; ++k) p.set(k) = dst_space.get_domain(d)->get_cart(k)(pos);
        const Point num = (pass == 0 && mine) ? src_space.get_domain(d)->absol_to_num(p) : Point(3);
        for (size_t f = 0; f < nf; ++f) {
          if (is_moved(d)) {
            if (pass == 0) {
              buf.resize(nf * (n + 1), 0.);
              if (mine && !(*src[f])(d).check_if_zero()) buf[nf * n + f] = (*src[f])(d).get_base().summation(num, cfs[f]);
            } else
              dst[f]->set_domain(d).set(pos) = buf[nf * n + f];
          } else if (pass == 1)
            dst[f]->set_domain(d).set(pos) = valv(*src[f], d, pos);
        }
        if (is_moved(d)) ++n;
      } while (pos.inc());
    }
    if (pass == 0) MPI_Allreduce(MPI_IN_PLACE, buf.data(), (int)buf.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
}
// The surface mappings of the adapted shells (domains d and d + 1 for each d in outer_doms) without
// the phi modes m > mcut: the unknowns of a run with KADATH_SURF_MCUT cannot change those modes, so
// a loaded state must not carry them. The same applies to cos-even theta
// coefficients omitted by the Nyquist option: freezing a seed coefficient
// instead of projecting it makes the sequence depend on its history.
inline void filter_surface_modes(const Space& sp, std::initializer_list<int> outer_doms, int mcut) {
  for (int d0 : outer_doms)
    for (int d : {d0, d0 + 1}) {
      const bool outer = (d == d0);
      Val_domain r = outer ? dynamic_cast<const Domain_shell_outer_adapted*>(sp.get_domain(d))->get_outer_radius()
                           : dynamic_cast<const Domain_shell_inner_adapted*>(sp.get_domain(d))->get_inner_radius();
      r.coef();
      const Array<double> c = r.get_coef();
      Val_domain f(sp.get_domain(d));
      f.set_base() = r.get_base();
      f.allocate_coef();
      Index p(c.get_dimensions());
      do {
        const int k = p(2), mm = (k % 2 == 0) ? k / 2 : (k - 1) / 2;
        f.set_coef(p) = (mcut >= 0 && mm > mcut) ? 0. : c(p);
      } while (p.inc());
      if (drop_cos_even_nyquist()) {
        const Dim_array dims(c.get_dimensions());
        const auto* theta_base = f.get_base().get_base_1d(1);
        for (int k = 0; k < dims(2); ++k) if ((*theta_base)(k) == COS_EVEN)
          for (int i = 0; i < dims(0); ++i) {
            p.set(0) = i; p.set(2) = k;
            for (int j = std::max(0, dims(1) - drop_cos_even_nyquist_n()); j < dims(1); ++j) {
              p.set(1) = j; f.set_coef(p) = 0.;
            }
            if (k >= 2 && dims(1) > drop_cos_even_nyquist_n()) {
              double sum = 0.;
              for (int j = 1; j < dims(1); ++j) { p.set(1) = j; sum += f.get_coef(p); }
              p.set(1) = 0; f.set_coef(p) = -sum;
            }
          }
      }
      f.coef_i();
      if (outer) dynamic_cast<const Domain_shell_outer_adapted*>(sp.get_domain(d))->set_mapping(f);
      else dynamic_cast<const Domain_shell_inner_adapted*>(sp.get_domain(d))->set_mapping(f);
    }
}
}  // namespace scf
