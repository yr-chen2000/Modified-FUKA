/*
    Copyright 2017 Philippe Grandclement & Gregoire Martinon

    This file is part of Kadath.

    Kadath is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Kadath is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Kadath.  If not, see <http://www.gnu.org/licenses/>.
*/

#include "mpi.h"
#include "system_of_eqs.hpp"
#include "matrice.hpp"
#include "scalar.hpp"
#include "metric.hpp"
#include "ope_eq.hpp"
#include "array.hpp"
#include "block_lu.hpp"

#include <chrono>
#include <map>
#include <vector>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <string>
#include <fstream>

namespace Kadath {
extern "C" {
    void sl_init_ (int*, int*, int*);
    void blacs_gridexit_ (int*);
    void blacs_gridinfo_ (int*, int*, int*, int*, int*);
    void blacs_gridinit_ (int*, char*, int*, int*);
    int numroc_ (int*, int*, int*, int*, int*);
    int indxl2g_ (int*, int*, int*, int*, int*);
    void descinit_ (int*, int*, int*, int*, int* , int*, int*, int*, int*, int*);

    void pdgesv_ (int*, int*, double*, int*, int*, int*, int*, double*, int*, int*, int*, int*);
    void pdgetrf_ (int*, int*, double*, int*, int*, int*, int*, int*);
    void pdgetrs_ (char*, int*, int*, double*, int*, int*, int*, int*, double*, int*, int*, int*, int*);
    void pdtran_ (int*, int*, double*, double*, int*, int*, int*, double*, double*, int*, int*, int*);
    void pdgemv_ (char*, int*, int*, double*, double*, int*, int*, int*, double*, int*, int*, int*, int*, double*, double*, int*, int*, int*, int*);
    void pdgemm_ (char* transa, char* transb, int* m, int* n, int* k, double* alpha, double* a, int* ia, int* ja, int* desc_a, double* b, int* ib, int* jb, int* desc_b, double* beta, double* c, int* ic, int* jc, int* desc_c);

    int blacs_pnum_ (int*, int*, int*);
    void pdgemr2d_ (int *m , int *n , double *a , int *ia , int *ja , int *desca , double *b , int *ib , int *jb , int *descb , int *ictxt );
    void Cpdgemr2d (int, int, double*, int, int, int*, double*, int, int, int*, int);
}

double elapsed_time(std::chrono::time_point<std::chrono::system_clock> const & begin) {
  auto end = std::chrono::system_clock::now();
  std::chrono::duration<double> diff = end - begin;
  return diff.count();
}

void split_2d (int target, int& low, int& up) {
  up = std::ceil(std::sqrt(target));

  while(target % up)
    ++up;

  low = target / up;
}

// the compute grid: KADATH_GRID_NPROW x KADATH_GRID_NPCOL when given (product nproc), else split_2d
void compute_grid (int nproc, int& nprow, int& npcol) {
  const char* r = std::getenv("KADATH_GRID_NPROW");
  const char* c = std::getenv("KADATH_GRID_NPCOL");
  if(r && c && std::atoi(r) > 0 && std::atoi(c) > 0 && std::atoi(r) * std::atoi(c) == nproc) { nprow = std::atoi(r); npcol = std::atoi(c); }
  else split_2d(nproc, nprow, npcol);
}

bool System_of_eqs::do_newton(double precision, double& error, System_of_eqs::SOLVER solver) {
	// rank and nproc from MPI :
	int rank, nproc;
	MPI_Comm_rank (MPI_COMM_WORLD, &rank);
	MPI_Comm_size (MPI_COMM_WORLD, &nproc);

	vars_to_terms();
	Array<double> second (sec_member());
	Array<double> abs_errs(check_equations());
  error = max(abs_errs);

  // All ranks must agree on the convergence verdict: the per-rank round-off
  // spread in the residual makes the error < precision test diverge exactly
  // at the tolerance, deadlocking the collectives below (from ns2d).
  MPI_Allreduce(MPI_IN_PLACE, &error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

	if (rank==0) {
    if(abs_errs.nbr != eq_list.size() + eq_int_list.size()) {
      std::cout << "There is a mismatch between the number of eqs and the registered eq strings."
                   "Please check the add_eq routines of your space." << std::endl;
  		//abort();
    }

    double max = abs_errs.data[0];
    int i_max = 0;

  	for (int i=0; i<abs_errs.nbr; i++)
  		if (abs_errs.data[i] > max) {
  			max = abs_errs.data[i];
  			i_max = i;
  		}

		std::cout << "Error init = " << error << ",";

		if(i_max < neq_int && neq_int > 0) {
      auto [ eq, dom, boundary ] = eq_int_list[i_max];
      std::cout << " Eq: " << eq << " Dom: " << dom << " Bounday: " << boundary << std::endl;
		}
		else {
      i_max -= neq_int;
      auto [ eq, dom, boundary ] = eq_list[i_max];
      std::cout << " Eq: " << eq << " Dom: " << dom << " Bounday: " << boundary << std::endl;
		}
	}

	if (error < precision) {
		return true;
	}
	else {

	int m = second.get_size(0);
  int n = nbr_unknowns;

	if (solver == NEWTON_RAPHSON && n != m) {
		cerr << "Number of unknowns is different from the number of equations" << endl;
		cerr << "nbr equations = " << m << endl;
		cerr << "nbr unknowns  = " << n << endl;
		abort();
	}

	if (rank==0) {
    double size = 1.0 * n * m;
		std::cout << "DOF / rank = " << n << " x " << m << " / " << nproc <<  " = " << size / nproc << endl;
	}

	// Computation in a 1D distributed matrice
	int zero_i = 0;
	int one_i = 1;

	double zero_d = 0.;
	double one_d = 1.;

  // create an input process grid to generate J
  // processor grid context
	int ictxt_in;

  // processor grid extents
  // we want to fill full cols locally, so generate a 1d process grid
  int nprow_in = 1;
  int npcol_in = nproc;

  // init context
  sl_init_ (&ictxt_in, &nprow_in, &npcol_in);

	// Get processor row and col
  int prow_in, pcol_in;
  blacs_gridinfo_ (&ictxt_in, &nprow_in, &npcol_in, &prow_in, &pcol_in);

  // ScaLAPACK block sizes: KADATH_BSIZE on the compute grid (else 256, halved while nproc * bsize > m),
  // KADATH_INPUT_BSIZE on the 1-d input grid (else bsize)
  int bsize = 256;
  if(const char* e = std::getenv("KADATH_BSIZE")) { if(std::atoi(e) > 0) bsize = std::atoi(e); }
  else while(nproc * bsize > m) bsize = bsize / 2;
  int bsize_in = bsize;
  if(const char* e = std::getenv("KADATH_INPUT_BSIZE")) if(std::atoi(e) > 0) bsize_in = std::atoi(e);
  if(rank == 0 && bsize < 64) std::cout << "Block size is " << bsize << ", consider lowering the number of cores." << std::endl;

  // local row and col extent for the 1D input grid that computes Jacobian columns
	int nrow_in = numroc_ (&m, &bsize_in, &prow_in, &zero_i, &nprow_in);
	int ncol_in = numroc_ (&n, &bsize_in, &pcol_in, &zero_i, &npcol_in);

  // collect global columns assigned to this proc, covers full rows because of the linear process grid above
  std::vector<int> globcol_in;
  for(int j = 1; j <= ncol_in; ++j)
    globcol_in.push_back(indxl2g_(&j,&bsize_in,&pcol_in,&zero_i,&npcol_in) - 1);

  auto begin = std::chrono::system_clock::now();

  // actually compute the local cols of J
  std::vector<Array<double>> col_J;
  for(int j = 0; j < ncol_in; ++j) {
    col_J.push_back(do_col_J(globcol_in[j]));
  }

  // distributed storage for local columns of J
  // we need col major order!
	Array<double> J_in (ncol_in, nrow_in);

  // every proc spans all rows in this case because of the 1d processor grid
  for(int j = 0; j < ncol_in; ++j) {
    for(int i = 0; i < nrow_in; ++i) {
      J_in.set(j,i) = col_J[j](i);
    }
  }

  // catching errors
  int info;

  // descriptor of J
  Array<int> J_desc_in(9);
  descinit_ (J_desc_in.set_data(), &m, &n, &bsize_in, &bsize_in, &zero_i, &zero_i, &ictxt_in, &nrow_in, &info);

  // create the compute processor grid
	int ictxt;

  int nprow, npcol;
  compute_grid(nproc, nprow, npcol);

  // init context
  sl_init_ (&ictxt, &nprow, &npcol);

	// Get processor row and col
  int prow, pcol;
  blacs_gridinfo_ (&ictxt, &nprow, &npcol, &prow, &pcol);

  MPI_Barrier(MPI_COMM_WORLD);

  // local row and col extent
	int nrow = numroc_ (&m, &bsize, &prow, &zero_i, &nprow);
	int ncol = numroc_ (&n, &bsize, &pcol, &zero_i, &npcol);

  // local copy of J for the computation
  // we need col major order!
	Array<double> J (ncol, nrow);

  // descriptor of J
  Array<int> J_desc(9);
  descinit_ (J_desc.set_data(), &m, &n, &bsize, &bsize, &zero_i, &zero_i, &ictxt, &nrow, &info);

  // now distribute J_in over the compute grid to J
  pdgemr2d_ (&m, &n,
             J_in.set_data(), &one_i , &one_i, J_desc_in.set_data(),
             J.set_data(), &one_i , &one_i, J_desc.set_data(),
             &ictxt);

  J_in.delete_data();

  // local rows of B
	int nrow_B = numroc_ (&m, &bsize, &prow, &zero_i, &nprow);
	Array<double> B (nrow_B);

  for(int i = 1; i <= nrow_B; ++i) {
    int glob_row = indxl2g_(&i,&bsize,&prow,&zero_i,&nprow) - 1;
    B.set(i-1) = second(glob_row);
  }

  // descriptor of B
  Array<int> B_desc(9);
  descinit_ (B_desc.set_data(), &m, &one_i, &bsize, &one_i, &zero_i, &zero_i, &ictxt, &nrow_B, &info);

  double time = elapsed_time(begin);

  double maxtime;
  double mintime;
  double avgtime;

  MPI_Reduce(&time, &maxtime, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  MPI_Reduce(&time, &mintime, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
  MPI_Reduce(&time, &avgtime, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

  if (rank == 0) {
    avgtime /= nproc;
    std::cout << "Load and redistrib Jacobian: " << avgtime << " / " << mintime << " / " << maxtime << " seconds (avg/min/max)" << endl;
  }

  begin = std::chrono::system_clock::now();

  // local copy of the solution
    Array<double>& X_sol = B;

    if(solver == GAUSS_NEWTON) {
    // local rows of J^T B
  	int nrow_X = numroc_ (&n, &bsize, &prow, &zero_i, &nprow);
  	Array<double> JTB (nrow_X);

    // descriptor of J^T B
    Array<int> JTB_desc(9);
    descinit_ (JTB_desc.set_data(), &n, &one_i, &bsize, &one_i, &zero_i, &zero_i, &ictxt, &nrow_X, &info);

    // local copy of J^T J
  	int nrow_sym = numroc_ (&n, &bsize, &prow, &zero_i, &nprow);
  	int ncol_sym = numroc_ (&n, &bsize, &pcol, &zero_i, &npcol);
  	Array<double> JTJ (ncol_sym, nrow_sym);

    // descriptor of J^T J
    Array<int> JTJ_desc(9);
    descinit_ (JTJ_desc.set_data(), &n, &n, &bsize, &bsize, &zero_i, &zero_i, &ictxt, &nrow_sym, &info);

    // FIXME precomputing J^T and storing it could be a bit faster, since we need it after this again
    // compute J^T B
    char trans = 'T';
    pdgemv_(&trans, &m, &n,
            &one_d,
            J.set_data(), &one_i, &one_i, J_desc.set_data(),
            B.set_data(), &one_i, &one_i, B_desc.set_data(), &one_i,
            &zero_d,
            JTB.set_data(), &one_i, &one_i, JTB_desc.set_data(), &one_i);

    // compute J^T J
    char no_trans = 'N';
    pdgemm_ (&trans, &no_trans,
             &n, &n, &m, &one_d,
             J.set_data(), &one_i, &one_i, J_desc.set_data(),
             J.set_data(), &one_i, &one_i, J_desc.set_data(),
             &zero_d,
             JTJ.set_data(), &one_i, &one_i, JTJ_desc.set_data());

  	// solve the linear system
    Array<int> ipiv (n);

    pdgesv_ (&n, &one_i,
             JTJ.set_data(), &one_i, &one_i, JTJ_desc.set_data(),
             ipiv.set_data(),
             JTB.set_data(), &one_i, &one_i, JTB_desc.set_data(), &info);

    // local copy of the solution
    X_sol = JTB;
  }

  if(solver == NEWTON_RAPHSON) {
  	// solve the linear system
    Array<int> ipiv (n);

    pdgesv_ (&n, &one_i,
             J.set_data(), &one_i, &one_i, J_desc.set_data(),
             ipiv.set_data(),
             B.set_data(), &one_i, &one_i, B_desc.set_data(), &info);
  }

  if(info != 0) {
    if (rank == 0) {
      std::cout << "Jacobian is singular! Stopping." << endl;
    }
    MPI_Barrier(MPI_COMM_WORLD);

    abort();
  }

  if (rank == 0) {
    std::cout << "Inverting the matrix: " << elapsed_time(begin) << " seconds" << endl;
  }

  begin = std::chrono::system_clock::now();

  // map number of elements to rank
  std::vector<int> n_elements(nproc);

  for(int i = 0; i < nprow; ++i) {
    for(int j = 0; j < npcol; ++j) {
      // rank as function of row and col proc number (default ordering)
      int r = i * npcol + j;
      // vectors are only distributed over first proc column
    	int n_elem = j == 0 ? numroc_(&n, &bsize, &i, &zero_i, &nprow) : 0;

      n_elements[r] = n_elem;
    }
  }

  // no displacement
  std::vector<int> disp(nproc, 0);

  int offset = 0;
  for(int r = 0; r < nproc; ++r) {
    disp[r] = offset;
    offset += n_elements[r];
  }

  // recieve buffer
  std::vector<double> recv(n);

  // distribute full solution to all processors
  MPI_Allgatherv(X_sol.set_data(), n_elements[rank], MPI_DOUBLE,
                 recv.data(), n_elements.data(), disp.data(), MPI_DOUBLE,
                 MPI_COMM_WORLD);

  // rearrange data to correct ordering
  Array<double>  X(n);

  for(int i = 0; i < nprow; ++i) {
    for(int j = 0; j < npcol; ++j) {
      // rank as function of row and col proc number (default ordering)
      int r = i * npcol + j;

      if(n_elements[r] > 0) {
        // data is ordered by ranks, so get correct offset
        int pos = 0;
        for(int k = 0; k < r; ++k)
          pos += n_elements[k];

        for(int k = 0; k < n_elements[r]; ++k) {
          int elem = k + 1;
          int glob_row = indxl2g_(&elem,&bsize,&i,&zero_i,&nprow) - 1;

          X.set(glob_row) = recv[pos + k];
        }
      }
    }
  }

	blacs_gridexit_ (&ictxt_in);
	blacs_gridexit_ (&ictxt);

	int conte = 0;
	espace.xx_to_vars_variable_domains (this, X, conte);

	double* old_var_double = (nvar_double==0) ? 0x0 : new double[nvar_double];

	for (int i=0 ; i<nvar_double ; i++)
		old_var_double[i] = *var_double[i];

	Tensor** old_fields = new Tensor* [nvar];
	for (int i=0 ; i<nvar ; i++)
		old_fields[i] = new Tensor(*var[i]);

	xx_to_vars(X, conte);

	for (int i=0 ; i<nvar ; i++)
		*var[i] = *old_fields[i] - *var[i];
	zero_dropped_nyquist_vars() ;

	for (int i=0 ; i<nvar_double ; i++)
		*var_double[i] = old_var_double[i] - *var_double[i];

	if (old_var_double!=0x0)
	    delete [] old_var_double;

	for (int i=0 ; i<nvar ; i++)
		delete old_fields[i];

	delete [] old_fields;

  if (rank == 0) {
    std::cout << "Distributing solution: " << elapsed_time(begin) << " seconds" << endl;
  }

	return false;
  }
}


// ---------------------------------------------------------------------------
// Cached dense LU solve (2026-09-25, for the self-consistent-field solver).
//
// do_linear_cached(precision, error, tag, rebuild):
//   rebuild = true : assemble the Jacobian as do_newton does, LU-factor it
//                    (pdgetrf) and KEEP the distributed factors, pivots,
//                    descriptors and BLACS grid under `tag`;
//   rebuild = false: reuse the stored factors: only the residual is evaluated
//                    and one back-substitution (pdgetrs) is done.
// In both cases the correction is applied to the unknowns (like a Newton
// step). For a LINEAR system the step is exact; for a nonlinear one this is a
// chord (frozen-Jacobian) iteration. The stored factors are only valid while
// the system keeps the same unknown layout (same space, resolution and set
// of variables); the caller must rebuild after any regrid.
// release_cached_lu(tag) frees the factors and the BLACS grid.
// ---------------------------------------------------------------------------
namespace {
struct Cached_lu {
  int n = 0, bsize = 0, nprow = 0, npcol = 0, prow = 0, pcol = 0, ictxt = -1, nrow = 0, ncol = 0;
  Array<double>* J = nullptr;
  Array<int>* J_desc = nullptr;
  Array<int>* ipiv = nullptr;
  std::vector<int> n_elements, disp;
  bool valid = false;
  // the factors by blocks (Block_lu) instead of the dense ones, when the Jacobian has the
  // structure; block_off: it has not (found at the first attempt)
  Block_lu* block = nullptr;
  bool block_off = false;
  void drop() {   // frees the factors
    if(!valid) return;
    if(block) { delete block; block = nullptr; }
    else { delete J; delete J_desc; delete ipiv; blacs_gridexit_(&ictxt); }
    valid = false;
  }
  // chord backtracking: the last correction applied by do_linear_cached, the
  // fraction of it currently applied, the residual of the state it was
  // computed from (the best accepted state) and the number of step halvings
  Array<double>* X_last = nullptr;
  double alpha = 0., last_err = -1.;
  int nback = 0;
};
std::map<int, Cached_lu>& cached_lus() { static std::map<int, Cached_lu> m; return m; }
}

void System_of_eqs::release_cached_lu(int tag) {
  auto it = cached_lus().find(tag);
  if(it == cached_lus().end()) return;
  Cached_lu& c = it->second;
  c.drop();
  delete c.X_last;
  cached_lus().erase(it);
}

namespace {
std::map<int, System_of_eqs::Cached_lu_stats>& lu_stats() { static std::map<int, System_of_eqs::Cached_lu_stats> m; return m; }
}
const System_of_eqs::Cached_lu_stats& System_of_eqs::cached_lu_stats(int tag) { return lu_stats()[tag]; }

void System_of_eqs::reset_cached_step(int tag) {
  auto it = cached_lus().find(tag);
  if(it == cached_lus().end()) return;
  it->second.alpha = 0.; it->second.last_err = -1.; it->second.nback = 0;
}

bool System_of_eqs::do_linear_cached(double precision, double& error, int tag, bool rebuild, double rebuild_above) {
  return do_linear_cached_impl(precision, error, tag, rebuild, rebuild_above, false);
}

void System_of_eqs::rebuild_cached_lu(int tag, double& error) {
  do_linear_cached_impl(0., error, tag, true, -1., true);
}

bool System_of_eqs::do_linear_cached_impl(double precision, double& error, int tag, bool rebuild, double rebuild_above, bool factorize_only) {
  int rank, nproc;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nproc);
  Cached_lu& c = cached_lus()[tag];
  int n = nbr_unknowns;
  static const bool cached_timing = std::getenv("KADATH_CACHED_TIMING") != nullptr;
  // apply a correction Y to the unknowns exactly as a Newton step does (var -= Y)
  auto apply = [&](const Array<double>& Y) {
    int conte = 0;
    espace.xx_to_vars_variable_domains(this, Y, conte);
    std::vector<double> old_var_double(nvar_double);
    for(int i = 0; i < nvar_double; i++) old_var_double[i] = *var_double[i];
    std::vector<Tensor*> old_fields(nvar);
    for(int i = 0; i < nvar; i++) old_fields[i] = new Tensor(*var[i]);
    xx_to_vars(Y, conte);
    for(int i = 0; i < nvar; i++) { *var[i] = *old_fields[i] - *var[i]; delete old_fields[i]; }
    zero_dropped_nyquist_vars();
    for(int i = 0; i < nvar_double; i++) *var_double[i] = old_var_double[i] - *var_double[i];
  };
  // rank 0 reports the residual and the equation carrying its largest entry
  auto report = [&](const Array<double>& second) {
    if(rank != 0 || !cached_timing) return;
    std::cout << "  [cached tag " << tag << "] residual = " << error;
    int i_max = 0;
    for(int i = 1; i < second.get_size(0); ++i) if(fabs(second(i)) > fabs(second(i_max))) i_max = i;
    if(i_max < neq_int) {
      if(i_max < (int) eq_int_list.size()) { auto [eq_s, dom, bnd] = eq_int_list[i_max]; std::cout << "  (" << eq_s << " dom " << dom << " bc " << bnd << ")"; }
    } else {
      int pos = neq_int;
      for(int i = 0; i < neq; ++i) {
        const int nc = eq[i]->get_n_cond_tot();
        if(i_max < pos + nc) { if(i < (int) eq_list.size()) { auto [eq_s, dom, bnd] = eq_list[i]; std::cout << "  (" << eq_s << " dom " << dom << " bc " << bnd << ")"; } break; }
        pos += nc;
      }
    }
    std::cout << std::endl;
  };
  // KADATH_PAR_RESIDUAL=1: the residual with the equations shared out among the ranks
  // (sec_member_distributed) whenever the stored factors are reused; a full evaluation precedes
  // any Jacobian assembly. KADATH_CACHED_TIMING: the residuals and solves printed.
  static const bool par_residual = std::getenv("KADATH_PAR_RESIDUAL") && std::atoi(std::getenv("KADATH_PAR_RESIDUAL")) == 1;
  Cached_lu_stats& st = lu_stats()[tag];
  bool last_full = false;   // (the last residual was a full evaluation on every rank)
  auto residual = [&](bool distributed) {
    auto t0 = std::chrono::system_clock::now();
    ++st.n_resid;
    last_full = !(par_residual && distributed);
    if(par_residual && distributed) {
      Array<double> r(sec_member_distributed());
      st.t_resid += elapsed_time(t0);
      if(cached_timing && rank == 0) std::cout << "  [cached tag " << tag << "] residual (distributed) " << elapsed_time(t0) << " s" << std::endl;
      return r;
    }
    vars_to_terms();
    Array<double> r(sec_member());
    MPI_Bcast(r.set_data(), r.get_size(0), MPI_DOUBLE, 0, MPI_COMM_WORLD);
    st.t_resid += elapsed_time(t0);
    if(cached_timing && rank == 0) std::cout << "  [cached tag " << tag << "] residual (full) " << elapsed_time(t0) << " s" << std::endl;
    return r;
  };
  // residual of the current state, identical on all ranks
  auto evaluate = [&](Array<double>& second) {
    Array<double> fresh(residual(false));
    for(int i = 0; i < fresh.get_size(0); ++i) second.set(i) = fresh(i);
    error = max(fabs(second));
    report(second);
  };
  // the residual (and every return branch below) must be identical on all ranks
  Array<double> second(residual(c.valid && !rebuild));
  error = max(fabs(second));
  report(second);
  // ---- chord backtracking: if the (fraction of the) correction applied by the
  // previous call increased the residual, halve it (up to 3 times); when that
  // fails, restore the best state and refactorise there
  const bool have_step = !factorize_only && c.X_last && c.X_last->get_size(0) == n && c.last_err >= 0. && c.alpha > 0.;
  if(have_step && error > c.last_err) {
    // also when a new Jacobian is requested (full Newton far from the solution): the
    // restore below undoes the step only to first order when the domains moved with
    // it (field f + dR d_r f), so it must follow the halvings, not a full step
    if(c.nback < 3) {
      Array<double> Y(n);
      for(int i = 0; i < n; ++i) Y.set(i) = -0.5 * c.alpha * (*c.X_last)(i);
      apply(Y);
      c.alpha *= 0.5; ++c.nback;
      if(rank == 0) std::cout << "  [cached tag " << tag << "] residual above the last accepted " << c.last_err << ": backtracking to " << c.alpha << " of the last correction" << std::endl;
      return false;
    }
    Array<double> Y(n);
    for(int i = 0; i < n; ++i) Y.set(i) = -c.alpha * (*c.X_last)(i);
    apply(Y);
    c.alpha = 0.; c.nback = 0;
    rebuild = true;
    if(rank == 0) std::cout << "  [cached tag " << tag << "] backtracking failed: restoring the state with residual " << c.last_err << " and refactorising" << std::endl;
    evaluate(second);
  }
  c.last_err = error; c.nback = 0;
  if(error < precision) return true;
  if(rebuild_above > 0. && error > rebuild_above) rebuild = true;
  // (a distributed residual leaves the numbers of conditions of an equation unknown on
  // the ranks that did not apply it: on a new system the columns of the assembly then
  // overflowed there)
  if((rebuild || !c.valid || c.n != n) && !last_full) evaluate(second);
  int m = second.get_size(0);
  if(n != m) {
    if(rank == 0) std::cerr << "do_linear_cached: nbr equations " << m << " != nbr unknowns " << n << std::endl;
    abort();
  }
  int zero_i = 0, one_i = 1, info = 0;
  if(rebuild || !c.valid || c.n != n) {
    c.drop();
    auto begin = std::chrono::system_clock::now();
    // ---- factors by blocks: the unknowns of a domain enter the bulk equations of that
    // domain only (Block_lu). KADATH_CACHED_BLOCK: smallest system it is tried for
    // (20000; 0: never). The dense path below when the matrix has not the structure.
    static const int block_min = std::getenv("KADATH_CACHED_BLOCK") ? std::atoi(std::getenv("KADATH_CACHED_BLOCK")) : 20000;
    if(block_min > 0 && n >= block_min && !c.block_off) {
      // unknowns: those of the variable domains and the scalars (no block), then the
      // fields, variable by variable and domain by domain (xx_to_vars)
      std::vector<int> col_block(n, -1);
      int pos = espace.nbr_unknowns_from_variable_domains() + nvar_double;
      for(int i = 0; i < nvar; ++i)
        for(int dd = dom_min; dd <= dom_max; ++dd)
          for(int k = espace.get_domain(dd)->nbr_unknowns(*var[i], dd); k > 0; --k) col_block[pos++] = dd - dom_min;
      static const bool colj_cache_b = !(std::getenv("KADATH_COLJ_CACHE") && std::atoi(std::getenv("KADATH_COLJ_CACHE")) == 0);
      ++Colj_context::epoch;
      Colj_context::active = colj_cache_b;
      c.block = new Block_lu;
      const bool built = (pos == n) && c.block->build(n, col_block, [&](int j) { return do_col_J(j); });
      Colj_context::active = false;
      if(built) {
        c.valid = true; c.n = n;
        ++st.n_factor; st.n = n; st.t_columns += c.block->t_columns; st.t_redist += c.block->t_blocks; st.t_lu += c.block->t_border;
        if(rank == 0) std::cout << "  [cached tag " << tag << "] assembled and factorised n=" << n << " by blocks in " << elapsed_time(begin)
                                << " s (Jacobian columns " << c.block->t_columns << " s, " << c.block->n_blocks << " blocks up to "
                                << c.block->m_max << " " << c.block->t_blocks << " s [to the owners " << c.block->t_route << ", factorisation "
                                << c.block->t_factor << ", border columns " << c.block->t_spread << "], border system " << c.block->n_border << " "
                                << c.block->t_border << " s)" << std::endl;
      } else {
        delete c.block; c.block = nullptr; c.block_off = true;
        if(rank == 0) std::cout << "  [cached tag " << tag << "] no block structure: dense factors" << std::endl;
      }
    }
    if(!c.valid) {
    // ---- assembly on a 1-d input grid (full columns per rank)
    int ictxt_in, nprow_in = 1, npcol_in = nproc, prow_in, pcol_in;
    sl_init_(&ictxt_in, &nprow_in, &npcol_in);
    blacs_gridinfo_(&ictxt_in, &nprow_in, &npcol_in, &prow_in, &pcol_in);
    // block size of the compute grid: small blocks balance pdgetrf over the ranks
    // (shift system n = 101202 on 16 x 20 ranks: 128 s with 256, 95 s with 128, 77 s
    // with 64, 73 s with 32; perf/lu_scan, 2026-09-30)
    int bsize = 32;
    if(const char* e = std::getenv("KADATH_BSIZE")) { int b = std::atoi(e); if(b > 0) bsize = b; }
    else { while(nproc * bsize > m && bsize > 1) bsize /= 2; }
    // columns dealt out one by one (block 1): with blocks of bsize the ranks got 0.5 to
    // 1 block more than the average, and columns in the bispheric domains cost more,
    // so the slowest rank took 1.6x the mean (P system, 160 ranks, res 15)
    int bsize_in = 1;
    if(const char* e = std::getenv("KADATH_INPUT_BSIZE")) { int b = std::atoi(e); if(b > 0) bsize_in = b; }
    int nrow_in = numroc_(&m, &bsize_in, &prow_in, &zero_i, &nprow_in);
    int ncol_in = numroc_(&n, &bsize_in, &pcol_in, &zero_i, &npcol_in);
    Array<double> J_in(ncol_in, nrow_in);
    auto t_asm = std::chrono::system_clock::now();
    // the values stay those of the current state through the whole assembly: the import
    // operators keep their interpolated values (Colj_context; KADATH_COLJ_CACHE=0 disables)
    static const bool colj_cache = !(std::getenv("KADATH_COLJ_CACHE") && std::atoi(std::getenv("KADATH_COLJ_CACHE")) == 0);
    ++Colj_context::epoch;
    Colj_context::active = colj_cache;
    for(int j = 1; j <= ncol_in; ++j) {
      const int gcol = indxl2g_(&j, &bsize_in, &pcol_in, &zero_i, &npcol_in) - 1;
      Array<double> col(do_col_J(gcol));
      for(int i = 0; i < nrow_in; ++i) J_in.set(j - 1, i) = col(i);
    }
    Colj_context::active = false;
    double dt_cols_max = elapsed_time(t_asm);
    MPI_Allreduce(MPI_IN_PLACE, &dt_cols_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    auto t_redist = std::chrono::system_clock::now();
    Array<int> J_desc_in(9);
    descinit_(J_desc_in.set_data(), &m, &n, &bsize_in, &bsize_in, &zero_i, &zero_i, &ictxt_in, &nrow_in, &info);
    int nprow, npcol;
    compute_grid(nproc, nprow, npcol);
    int ictxt, prow, pcol;
    sl_init_(&ictxt, &nprow, &npcol);
    blacs_gridinfo_(&ictxt, &nprow, &npcol, &prow, &pcol);
    int nrow = numroc_(&m, &bsize, &prow, &zero_i, &nprow);
    int ncol = numroc_(&n, &bsize, &pcol, &zero_i, &npcol);
    c.J = new Array<double>(ncol, nrow);
    c.J_desc = new Array<int>(9);
    descinit_(c.J_desc->set_data(), &m, &n, &bsize, &bsize, &zero_i, &zero_i, &ictxt, &nrow, &info);
    pdgemr2d_(&m, &n, J_in.set_data(), &one_i, &one_i, J_desc_in.set_data(),
              c.J->set_data(), &one_i, &one_i, c.J_desc->set_data(), &ictxt);
    J_in.delete_data();
    blacs_gridexit_(&ictxt_in);
    const double dt_asm = elapsed_time(t_asm), dt_redist = elapsed_time(t_redist);
    if(cached_timing && rank == 0) std::cout << "  [cached tag " << tag << "] redistribution (pdgemr2d) " << dt_redist << " s" << std::endl;
    // ---- LU factorisation, kept
    auto t_lu = std::chrono::system_clock::now();
    c.ipiv = new Array<int>(nrow + bsize);
    pdgetrf_(&m, &n, c.J->set_data(), &one_i, &one_i, c.J_desc->set_data(), c.ipiv->set_data(), &info);
    if(info != 0) { if(rank == 0) std::cout << "do_linear_cached: pdgetrf info = " << info << " (singular)" << std::endl; MPI_Barrier(MPI_COMM_WORLD); abort(); }
    c.n = n; c.bsize = bsize; c.nprow = nprow; c.npcol = npcol; c.prow = prow; c.pcol = pcol; c.ictxt = ictxt; c.nrow = nrow; c.ncol = ncol;
    c.n_elements.assign(nproc, 0); c.disp.assign(nproc, 0);
    for(int i = 0; i < nprow; ++i)
      for(int j = 0; j < npcol; ++j)
        c.n_elements[i * npcol + j] = (j == 0) ? numroc_(&n, &bsize, &i, &zero_i, &nprow) : 0;
    for(int r = 0, off = 0; r < nproc; ++r) { c.disp[r] = off; off += c.n_elements[r]; }
    c.valid = true;
    const double dt_lu = elapsed_time(t_lu);
    double dt_asm_max = dt_asm;   // (columns are assembled rank by rank: the slowest rank counts)
    MPI_Allreduce(MPI_IN_PLACE, &dt_asm_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    ++st.n_factor; st.n = n; st.t_columns += dt_cols_max; st.t_redist += dt_redist; st.t_lu += dt_lu;
    if(rank == 0) std::cout << "  [cached tag " << tag << "] assembled and factorised n=" << n << " in " << elapsed_time(begin)
                            << " s (Jacobian columns + redistribution " << dt_asm_max << " s, pdgetrf " << dt_lu << " s, grid "
                            << nprow << "x" << npcol << ")" << std::endl;
    }
  }
  if(factorize_only) return false;
  // ---- right-hand side on the compute grid and back-substitution
  auto begin_solve = std::chrono::system_clock::now();
  Array<double> X(n);
  if(c.block) c.block->solve(second, X);
  else {
  int cb = c.bsize, cprow = c.prow, cnprow = c.nprow, cictxt = c.ictxt;
  int nrow_B = numroc_(&m, &cb, &cprow, &zero_i, &cnprow);
  Array<double> B(nrow_B);
  for(int i = 1; i <= nrow_B; ++i) {
    const int grow = indxl2g_(&i, &cb, &cprow, &zero_i, &cnprow) - 1;
    B.set(i - 1) = second(grow);
  }
  Array<int> B_desc(9);
  descinit_(B_desc.set_data(), &m, &one_i, &cb, &one_i, &zero_i, &zero_i, &cictxt, &nrow_B, &info);
  char trans = 'N';
  int nn = c.n;
  pdgetrs_(&trans, &nn, &one_i, c.J->set_data(), &one_i, &one_i, c.J_desc->set_data(), c.ipiv->set_data(),
           B.set_data(), &one_i, &one_i, B_desc.set_data(), &info);
  std::vector<double> recv(n);
  MPI_Allgatherv(B.set_data(), c.n_elements[rank], MPI_DOUBLE, recv.data(), c.n_elements.data(), c.disp.data(), MPI_DOUBLE, MPI_COMM_WORLD);
  for(int i = 0; i < c.nprow; ++i)
    for(int j = 0; j < c.npcol; ++j) {
      const int r = i * c.npcol + j;
      for(int k = 0; k < c.n_elements[r]; ++k) {
        int elem = k + 1, ii = i;
        const int grow = indxl2g_(&elem, &cb, &ii, &zero_i, &cnprow) - 1;
        X.set(grow) = recv[c.disp[r] + k];
      }
    }
  }
  // ---- keep the correction for backtracking, then apply it (as do_newton)
  if(!c.X_last || c.X_last->get_size(0) != n) { delete c.X_last; c.X_last = new Array<double>(n); }
  for(int i = 0; i < n; ++i) c.X_last->set(i) = X(i);
  c.alpha = 1.;
  apply(X);
  ++st.n_solve; st.t_solve += elapsed_time(begin_solve);
  if(cached_timing && rank == 0) std::cout << "  [cached tag " << tag << "] solve " << elapsed_time(begin_solve) << " s" << std::endl;
  return false;
}

// (diagnostic, isco branch) smallest singular directions of the dense factors under a tag
std::vector<std::vector<double>>& cached_null_vectors() { static std::vector<std::vector<double>> v; return v; }

std::vector<double> System_of_eqs::cached_null_analysis(int tag, int nit) {
  int rank, nproc;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nproc);
  auto it = cached_lus().find(tag);
  if(it == cached_lus().end() || !it->second.valid || it->second.block) { if(rank == 0) std::cout << "NULL tag " << tag << ": no dense factorisation" << std::endl; return {}; }
  Cached_lu& c = it->second;
  const int n = c.n;
  int zero_i = 0, one_i = 1, info = 0;
  // x -> J^-1 x (trans 'N') or J^-T x ('T'), replicated on all ranks
  auto solve = [&](const std::vector<double>& rhs, char trans) {
    int cb = c.bsize, cprow = c.prow, cnprow = c.nprow, cictxt = c.ictxt, m = n;
    int nrow_B = numroc_(&m, &cb, &cprow, &zero_i, &cnprow);
    Array<double> B(nrow_B > 0 ? nrow_B : 1);
    for(int i = 1; i <= nrow_B; ++i) { const int grow = indxl2g_(&i, &cb, &cprow, &zero_i, &cnprow) - 1; B.set(i - 1) = rhs[grow]; }
    Array<int> B_desc(9);
    descinit_(B_desc.set_data(), &m, &one_i, &cb, &one_i, &zero_i, &zero_i, &cictxt, &nrow_B, &info);
    int nn = n; char tr = trans;
    pdgetrs_(&tr, &nn, &one_i, c.J->set_data(), &one_i, &one_i, c.J_desc->set_data(), c.ipiv->set_data(), B.set_data(), &one_i, &one_i, B_desc.set_data(), &info);
    std::vector<double> recv(n), X(n);
    MPI_Allgatherv(B.set_data(), c.n_elements[rank], MPI_DOUBLE, recv.data(), c.n_elements.data(), c.disp.data(), MPI_DOUBLE, MPI_COMM_WORLD);
    for(int i = 0; i < c.nprow; ++i)
      for(int j = 0; j < c.npcol; ++j) {
        const int r = i * c.npcol + j;
        for(int k = 0; k < c.n_elements[r]; ++k) { int elem = k + 1, ii = i; X[indxl2g_(&elem, &cb, &ii, &zero_i, &cnprow) - 1] = recv[c.disp[r] + k]; }
      }
    return X;
  };
  auto norm = [](const std::vector<double>& v) { double s = 0.; for(double a : v) s += a * a; return std::sqrt(s); };
  auto dot = [](const std::vector<double>& a, const std::vector<double>& b) { double s = 0.; for(size_t i = 0; i < a.size(); ++i) s += a[i] * b[i]; return s; };
  // smallest singular vectors (J non-normal: plain inverse iteration converges to
  // eigenvectors, not singular vectors): power iteration with (J^T J)^-1 for the right
  // vector ('N': x <- J^-1 J^-T x) and with (J J^T)^-1 for the left one ('T': x <- J^-T J^-1 x);
  // sigma = |x| / |J^-1 J^-T x|^(1/2); optionally orthogonal to v1 (second smallest)
  auto inverse_iteration = [&](char trans, const std::vector<double>* v1, double& sigma) {
    std::vector<double> x(n);
    unsigned long long st = 88172645463325252ULL + (v1 ? 7 : 0) + (trans == 'T' ? 13 : 0);
    for(int i = 0; i < n; ++i) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; x[i] = double(st % 2000001) / 1e6 - 1.; }
    double nx = norm(x); for(double& a : x) a /= nx;
    const char first = (trans == 'N') ? 'T' : 'N', second = (trans == 'N') ? 'N' : 'T';
    for(int k = 0; k < nit; ++k) {
      if(v1) { const double p = dot(x, *v1); for(int i = 0; i < n; ++i) x[i] -= p * (*v1)[i]; nx = norm(x); for(double& a : x) a /= nx; }
      std::vector<double> y(solve(solve(x, first), second));
      if(v1) { const double p = dot(y, *v1); for(int i = 0; i < n; ++i) y[i] -= p * (*v1)[i]; }
      const double ny = norm(y);
      sigma = 1. / std::sqrt(ny);
      for(int i = 0; i < n; ++i) x[i] = y[i] / ny;
      if(rank == 0) std::cout << "NULL tag " << tag << " " << (trans == 'N' ? "right" : "left") << (v1 ? " (2nd)" : "") << " iteration " << k + 1 << ": sigma ~ " << sigma << std::endl;
    }
    return x;
  };
  // block power iteration (subspace iteration) for the kb smallest singular triplets,
  // KADATH_NULL_BLOCK = kb (default 2): X <- J^-1 J^-T X (right), Y <- J^-T J^-1 Y (left),
  // Gram-Schmidt in order; sigma_i = |x_i|^(1/2) / |(J^T J)^-1 x_i|^(1/2)
  const int kb = std::getenv("KADATH_NULL_BLOCK") ? std::max(1, std::atoi(std::getenv("KADATH_NULL_BLOCK"))) : 2;
  auto subspace = [&](char trans, std::vector<double>& sig) {
    std::vector<std::vector<double>> X(kb, std::vector<double>(n));
    for(int b = 0; b < kb; ++b) {
      unsigned long long st = 88172645463325252ULL + 7919ULL * (b + 1) + (trans == 'T' ? 13 : 0);
      for(int i = 0; i < n; ++i) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; X[b][i] = double(st % 2000001) / 1e6 - 1.; }
    }
    auto orthonormalise = [&]() {
      for(int b = 0; b < kb; ++b) {
        for(int a = 0; a < b; ++a) { const double p = dot(X[b], X[a]); for(int i = 0; i < n; ++i) X[b][i] -= p * X[a][i]; }
        const double nb = norm(X[b]); for(double& v : X[b]) v /= nb;
      }
    };
    orthonormalise();
    const char first = (trans == 'N') ? 'T' : 'N', second = (trans == 'N') ? 'N' : 'T';
    sig.assign(kb, 0.);
    for(int k = 0; k < nit; ++k) {
      for(int b = 0; b < kb; ++b) {
        X[b] = solve(solve(X[b], first), second);
        sig[b] = 1. / std::sqrt(norm(X[b]));
      }
      orthonormalise();
      if(rank == 0) { std::cout << "NULL tag " << tag << " " << (trans == 'N' ? "right" : "left") << " iteration " << k + 1 << ": sigma ~"; for(double v : sig) std::cout << " " << v; std::cout << std::endl; }
    }
    return X;
  };
  std::vector<double> sr, sl;
  std::vector<std::vector<double>> XR(subspace('N', sr)), YL(subspace('T', sl));
  std::vector<double> xr(XR[0]);
  if(rank == 0) {
    const int nvd = espace.nbr_unknowns_from_variable_domains();
    for(int b = 0; b < kb; ++b) {
      const std::vector<double>& x = XR[b];
      std::cout << "NULL right vector " << b + 1 << " (sigma ~ " << sr[b] << "):";
      // unknown blocks with their share of |x|^2
      std::vector<std::pair<double, std::string>> blk;
      int pos = 0;
      { double s = 0.; for(int i = 0; i < nvd; ++i) s += x[i] * x[i]; blk.emplace_back(s, "surfaces"); pos += nvd; }
      for(int i = 0; i < nvar_double; ++i) { blk.emplace_back(x[pos] * x[pos], names_var_double[i]); ++pos; }
      for(int i = 0; i < nvar; ++i)
        for(int dd = dom_min; dd <= dom_max; ++dd) {
          const int cnt = espace.get_domain(dd)->nbr_unknowns(*var[i], dd);
          double s = 0.; for(int q = 0; q < cnt; ++q) s += x[pos + q] * x[pos + q];
          if(cnt > 0) blk.emplace_back(s, std::string(names_var[i]) + "@" + std::to_string(dd));
          pos += cnt;
        }
      std::sort(blk.begin(), blk.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
      for(int q = 0; q < 8 && q < (int) blk.size(); ++q) std::cout << " " << blk[q].second << ":" << blk[q].first;
      std::cout << std::endl;
    }
    for(int b = 0; b < kb; ++b) {
      const std::vector<double>& y = YL[b];
      std::vector<std::pair<double, std::string>> eqs;
      int row = 0;
      for(int i = 0; i < neq_int; ++i) {
        std::string nm = (i < (int) eq_int_list.size()) ? std::get<0>(eq_int_list[i]) + "@" + std::to_string(std::get<1>(eq_int_list[i])) : "eq_int " + std::to_string(i);
        eqs.emplace_back(y[row] * y[row], nm); ++row;
      }
      for(int i = 0; i < neq; ++i) {
        double s = 0.;
        for(int k = 0; k < eq[i]->get_n_cond_tot(); ++k) { s += y[row] * y[row]; ++row; }
        std::string nm = (i < (int) eq_list.size()) ? std::get<0>(eq_list[i]) + "@" + std::to_string(std::get<1>(eq_list[i])) + " bc " + std::to_string(std::get<2>(eq_list[i])) : "eq " + std::to_string(i);
        eqs.emplace_back(s, nm);
      }
      std::sort(eqs.begin(), eqs.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
      std::cout << "NULL left vector " << b + 1 << " (sigma ~ " << sl[b] << "):";
      for(int q = 0; q < 6 && q < (int) eqs.size(); ++q) std::cout << " [" << eqs[q].second << "]:" << eqs[q].first;
      std::cout << std::endl;
    }
  }
  // all right vectors, for the caller: concatenated
  cached_null_vectors().clear();
  for(auto& v : XR) cached_null_vectors().push_back(v);
  return xr;
}

void split_two_d (int target, int& low, int& up) {
      int start = int(sqrt(target));
      low = start;
      up = start;

      bool endloop = (low*up==target) ? true : false;

      bool first = true;
      while (!endloop) {
	    if (!first)
	      low--;
	    else
	      first= false;

	    up = int(target/low);

	if (low*up==target)
	    endloop = true;
      }

}

bool System_of_eqs::do_newton_with_linesearch(double precision, double& error, int ntrymax, double stepmax)
{
   // Numerical recipes 2007, section 9.7.1
   bool res(false);
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   Array<double> second(sec_member());  // rhs of J.x = F
   error = max(fabs(second));
   if (rank == 0) {
      // report the equation carrying the largest residual entry (as do_newton does)
      int i_max = 0;
      for (int i=1 ; i<second.get_size(0) ; i++) if (fabs(second(i)) > fabs(second(i_max))) i_max = i;
      cout << "Error init = " << error << ",";
      if (i_max < neq_int) {
         if (i_max < (int) eq_int_list.size()) { auto [ eq_s, dom, bnd ] = eq_int_list[i_max]; cout << " Eq: " << eq_s << " Dom: " << dom << " Bounday: " << bnd; }
      } else {
         int pos = neq_int;
         for (int i=0 ; i<neq ; i++) {
            const int nc = eq[i]->get_n_cond_tot();
            if (i_max < pos + nc) { if (i < (int) eq_list.size()) { auto [ eq_s, dom, bnd ] = eq_list[i]; cout << " Eq: " << eq_s << " Dom: " << dom << " Bounday: " << bnd; } break; }
            pos += nc;
         }
      }
      cout << endl;
   }
   if (error < precision) res = true;
   else
   {
      int nn(second.get_size(0));
      check_size_VS_unknowns(nn);
      if (rank == 0) cout << "Size of the system " << nn << endl;

      Array<double> p(nn);             // solution of J.x = F
      double fold, f, slope, f2(0.0);
      double lambda(1.0), lambdatmp(0.0), lambda2(0.0);
      const double lambdamin(1.0e-10);
      const double alpha(1.0e-4);

      fold = compute_f(second);    // old value of f = 0.5*F.F
      slope = -2.0*fold;
      check_negative(slope);
      compute_p(p, second, nn);    // all the parallel inversion of the jacobian is crammed into this function
      double pmax(max(p));
      if (rank == 0) cout << "max(newton step) = " << pmax << endl;

      if (pmax > stepmax) p *= stepmax/pmax;      // rescale in case p is too large
      vector<double> old_var_double, p_var_double;
      vector<Tensor> old_var_fields, p_var_fields;
      compute_old_and_var(p, old_var_double, old_var_fields, p_var_double, p_var_fields);
      for (int itry(1) ; itry <= ntrymax ; ++itry)
      {
         update_fields(lambda, old_var_double, old_var_fields, p_var_double, p_var_fields);    // var now updated
         second = sec_member();
         f = compute_f(second);
         if (f <= 5.0e-13) break; // in double precision, linesearch in spoiled by numerical error as soon as the error is close to 1.0e-7 (f \propto error^2)
         if (f <= fold + alpha*lambda*slope or lambda <= lambdamin) break;
         if (rank == 0) cout << "line search " << itry << " ====> ";
         if (lambda == 1.0) lambdatmp = -0.5*slope/(f - fold - slope);
         else
         {
            double rhs1(f - fold - lambda*slope);
            double rhs2(f2 - fold - lambda2*slope);
            double a((rhs1/pow(lambda,2) - rhs2/pow(lambda2,2))/(lambda-lambda2));
            double b((-lambda2*rhs1/pow(lambda,2) + lambda*rhs2/pow(lambda2,2))/(lambda-lambda2));
            if (a == 0.0) lambdatmp = -0.5*slope/b;
            double delta(pow(b,2) - 3.0*a*slope);
            check_positive(delta);
            lambdatmp = (-b + sqrt(delta))/(3.0*a);
            if (lambdatmp > 0.5*lambda) lambdatmp = 0.5*lambda;
         }
         lambda2 = lambda;
         f2 = f;
         lambda = max(lambdatmp, 0.1*lambda);
         if (rank == 0) cout << "lambda = " << lambda << endl;
         if (itry == ntrymax) update_fields(lambda, old_var_double, old_var_fields, p_var_double, p_var_fields);
      }
   }
   return res;
}

bool System_of_eqs::do_newton_seq(double precision, double &error)
{
   clock_t begin, end;
   vars_to_terms();
   Array<double> second(sec_member());
   error = max(fabs(second));
   cout << "Error init = " << error << endl;
   if (error<precision) return true;
   int nn(second.get_size(0));
   if (nbr_unknowns!=nn)
   {
      cerr << "N unknowns  = " << nbr_unknowns << endl;
      cerr << "N equations = " << nn << endl;
      abort();
   }
   cout << "Size = " << nn << endl;
   cout << "Progression computation : ";
   cout.flush();
   begin = clock();
   Array<double> jx(nn);
   Matrice ope(nn,nn);
   for (int col(nn-1) ; col >= 0 ; col--)
   {
      if ((col != 0) && (col%int(nn/10) == 0))
      {
         cout << "*";
         cout.flush();
      }
      jx = do_col_J(col);
      for (int line(0) ; line < nn ; line++) ope.set(line,col) = jx(line);
   }
   cout << endl;
   end = clock();
   cout << "Loading the matrix : " << static_cast<double>(end - begin)/CLOCKS_PER_SEC << " seconds" << endl;
   begin = clock();
   ope.set_lu();
   Array<double> xx(ope.solve(second));

   end = clock();
   cout << "Inverting the matrix : " << static_cast<double>(end - begin)/CLOCKS_PER_SEC << " seconds" << endl;
   int conte(0);
   espace.xx_to_vars_variable_domains(this, xx, conte);
   double* old_var_double(new double[nvar_double]);
   for (int i(0) ; i < nvar_double ; ++i) old_var_double[i] = *var_double[i];
   Tensor** old_fields(new Tensor* [nvar]);
   for (int i(0) ; i < nvar ; i++) old_fields[i] = new Tensor(*var[i]);
   xx_to_vars(xx, conte);
   for (int i(0) ; i < nvar_double ; i++) *var_double[i] = old_var_double[i] - (*var_double[i]);
   for (int i(0) ; i < nvar ; i++) *var[i] = *old_fields[i] - (*var[i]);
   zero_dropped_nyquist_vars() ;
   delete [] old_var_double;
   for (int i(0) ; i<nvar ; i++) delete old_fields[i];
   delete [] old_fields;
   return false;
}



void System_of_eqs::check_positive(double delta)
{
   if (delta < 0.0)
   {
      cerr << "roundoff error in do_newton_with_linesearch" << endl;
      abort();
   }
}

void System_of_eqs::check_negative(double delta)
{
   if (delta >= 0.0)
   {
      cerr << "roundoff error in do_newton_with_linesearch" << endl;
      abort();
   }
}

double System_of_eqs::compute_f(Array<double> const& second)
{
   double f(0.0);
   for (int i(0) ; i < second.get_nbr() ; ++i) f += pow(second.get_data()[i],2) ;
   return f;
}

void System_of_eqs::check_size_VS_unknowns(int n)
{
   if (n != nbr_unknowns)
   {
      cerr << "Number of unknowns is different from the number of equations" << endl;
      cerr << "nbr equations = " << n << endl;
      cerr << "nbr unknowns  = " << nbr_unknowns << endl;
      abort();
   }
}

void System_of_eqs::check_bsize(int bsize)
{
   if (bsize < 1)
   {
      cerr << "Too many processrs in do_newton" << endl;
      abort();
   }
}

void System_of_eqs::compute_matloc(Array<double>& matloc_in, int nn, int bsize)
{
   int rank, nproc;
   MPI_Comm_rank (MPI_COMM_WORLD, &rank);
   MPI_Comm_size (MPI_COMM_WORLD, &nproc);

   int start(bsize*rank);
   bool done(false);
   int current(0);
   while (!done)
   {
      for (int i(0) ; i < bsize ; ++i)
         if (start+i < nn)
         {
            Array<double> column(do_col_J(start+i));
            for (int j(0) ; j < nn ; ++j) matloc_in.set(current,j) = column(j);
            current++;
         }
      start += nproc*bsize;
      if (start >= nn) done = true;
   }
}

void System_of_eqs::translate_second_member(Array<double>& secloc, Array<double> const& second, int nn, int bsize, int nprow, int myrow, int mycol)
{
   for (int row(0) ; row < nn ; ++row)
   {
      int pi(div(row/bsize, nprow).rem);
      int li(int(row/(nprow*bsize)));
      int xi(div(row, bsize).rem);
      if ((pi == myrow) and (mycol == 0)) secloc.set(li*bsize+xi) = second(row);
   }
}

void System_of_eqs::get_global_solution(Array<double>& auxi, Array<double> const& secloc, int nn, int bsize, int nprow, int myrow, int mycol)
{
   auxi = 0.0;
   for (int row(0) ; row < nn ; ++row)
   {
      int pi(div(row/bsize, nprow).rem);
      int li(int(row/(nprow*bsize)));
      int xi(div(row, bsize).rem);
      if ((pi == myrow) and (mycol == 0)) auxi.set(row) = secloc(li*bsize+xi);
   }
}

void System_of_eqs::update_fields(double lambda, vector<double> const& old_var_double, vector<Tensor> const& old_var_fields, vector<double> const& p_var_double, vector<Tensor> const& p_var_fields)
{
   int rank;
   MPI_Comm_rank (MPI_COMM_WORLD, &rank);
   if (nvar_double > 0) for (int i(0) ; i < nvar_double ; ++i) *var_double[i] = old_var_double[i] - lambda*p_var_double[i];
   for (int i(0) ; i < nvar ; ++i) *var[i] = old_var_fields[i] - lambda*p_var_fields[i];
   zero_dropped_nyquist_vars() ;
}

void System_of_eqs::compute_old_and_var(Array<double> const& xx, vector<double>& old_var_double, vector<Tensor>& old_var_fields, vector<double>& p_var_double, vector<Tensor>& p_var_fields)
{
   int rank;
   MPI_Comm_rank (MPI_COMM_WORLD, &rank);
   int conte(0);
   espace.xx_to_vars_variable_domains(this, xx, conte);
   if (nvar_double > 0) for (int i(0) ; i < nvar_double ; ++i) old_var_double.push_back(*var_double[i]);
   for (int i(0) ; i < nvar ; ++i) old_var_fields.push_back(Tensor(*var[i]));
   xx_to_vars(xx, conte);
   if (nvar_double > 0) for (int i(0) ; i < nvar_double ; ++i) p_var_double.push_back(*var_double[i]);
   for (int i(0) ; i < nvar ; ++i) p_var_fields.push_back(Tensor(*var[i]));
}

void System_of_eqs::compute_p(Array<double>& xx, Array<double> const& second, int nn)
{
   int bsize(64);
   // rank and nproc from MPI :
   int rank, nproc;
   MPI_Comm_rank (MPI_COMM_WORLD, &rank);
   MPI_Comm_size (MPI_COMM_WORLD, &nproc);

   // Computation in a 1D distributed matrice
   int zero(0);
   int ictxt_in;
   int nprow_in(1);
   int npcol_in(nproc);
   sl_init_(&ictxt_in, &nprow_in, &npcol_in);

   // Get my row and mycol
   int myrow_in, mycol_in;
   blacs_gridinfo_ (&ictxt_in, &nprow_in, &npcol_in, &myrow_in, &mycol_in);
   while (bsize*nproc > nn) bsize = div(bsize,2).quot;
   check_bsize(bsize);
   int nrowloc_in(numroc_(&nn, &bsize, &myrow_in, &zero, &nprow_in));
   int ncolloc_in(numroc_(&nn, &bsize, &mycol_in, &zero, &npcol_in));
   Array<double> matloc_in(ncolloc_in, nrowloc_in);
   compute_matloc(matloc_in, nn, bsize);

    // Descriptor of the matrix :
   Array<int> descamat_in(9);
   int info;
   descinit_(descamat_in.set_data(), &nn, &nn, &bsize, &bsize, &zero, &zero, &ictxt_in, &nrowloc_in, &info);

   // Wait for everybody
   MPI_Barrier(MPI_COMM_WORLD);

   // Now translate to a 2D cyclic decomposition
   int npcol, nprow;
   int ictxt;
   int myrow, mycol;
   split_two_d(nproc, npcol, nprow);
   sl_init_(&ictxt, &nprow, &npcol);
   blacs_gridinfo_(&ictxt, &nprow, &npcol, &myrow, &mycol);
   int nrowloc(numroc_(&nn, &bsize, &myrow, &zero, &nprow));
   int ncolloc(numroc_(&nn, &bsize, &mycol, &zero, &npcol));
   Array<double> matloc(ncolloc, nrowloc);
   Array<int> descamat(9);
   descinit_(descamat.set_data(), &nn, &nn, &bsize, &bsize, &zero, &zero, &ictxt, &nrowloc, &info);
   Cpdgemr2d(nn, nn, matloc_in.set_data(), 1, 1, descamat_in.set_data(), matloc.set_data(), 1, 1, descamat.set_data(), ictxt);
   matloc_in.delete_data();

   // Translate the second member :
   Array<double> secloc(nrowloc);
   translate_second_member(secloc, second, nn, bsize, nprow, myrow, mycol);

   // Descriptor of the second member
   Array<int> descsec(9);
   int one(1);
   descinit_(descsec.set_data(), &nn, &one, &bsize, &bsize, &zero, &zero, &ictxt, &nrowloc, &info);

   // Inversion
   Array<int> ipiv(nn);
   pdgesv_(&nn, &one, matloc.set_data(), &one, &one, descamat.set_data(), ipiv.set_data(), secloc.set_data(), &one, &one, descsec.set_data(), &info);

   // Get the global solution
   Array<double> auxi(nn);
   get_global_solution(auxi, secloc, nn, bsize, nprow, myrow, mycol);
   MPI_Allreduce(auxi.set_data(), xx.set_data(), nn, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
   blacs_gridexit_(&ictxt);
   blacs_gridexit_(&ictxt_in);
}
}
