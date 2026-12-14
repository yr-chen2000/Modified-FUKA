#pragma once
/*
 * Block_lu: direct solution of J x = b for a Jacobian that is block diagonal with a
 * border, as that of a multi-domain spectral system: the unknowns of a domain enter the
 * bulk equations of that domain only, and the boundary, matching and integral equations
 * couple the domains (metric block of a BHNS binary at res 11, n = 64932: 10 dense blocks
 * of ~4300 rows, two trivial ones, 12049 coupling rows; 7 % of a column is non-zero).
 *
 * The caller says which block every unknown belongs to (-1: none, e.g. the scalar
 * unknowns). A row belongs to block d when all its entries are in columns of block d or
 * of no block; the other rows are the border. Block d then has m_d rows and n_d >= m_d
 * unknowns, R_d (m_d x n_d). An LU with row pivoting of R_d^T, P R_d^T = L U, picks the
 * m_d interior unknowns x_I (the pivot rows), the others x_B joining the border:
 *     R_d x_d = U^T (L1^T x_I + L2^T x_B),        L = [L1; L2],
 *     x_I = A^-1 (r_d - E_d x_g) - Z^T x_B,       A^-1 = L1^-T U^-T,  Z = L2 L1^-1,
 * (E_d: the columns of no block, x_g their unknowns). With the border rows of the columns
 * of block d split the same way, G_d x_d = C x_I + S x_B, the border system is
 *     sum_d [(S - C Z^T) x_B - C A^-1 E_d x_g] + E_g x_g = r_border - sum_d C A^-1 r_d.
 * The blocks are factorised at the same time, each by its group of ranks (ScaLAPACK on a
 * grid of the group; LAPACK on one rank for a small block or few ranks), and the factors
 * kept by one rank, the owner; the border system (Schur complement) by ScaLAPACK on all
 * ranks. Every call is collective.
 */
#include "mpi.h"
#include "array.hpp"
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <vector>

namespace Kadath {
extern "C" {
    void dgetrf_ (int*, int*, double*, int*, int*, int*);
    void dlaswp_ (int*, double*, int*, int*, int*, int*, int*);
    void dtrsm_ (const char*, const char*, const char*, const char*, int*, int*, double*, double*, int*, double*, int*);
    void dgemm_ (const char*, const char*, int*, int*, int*, double*, double*, int*, double*, int*, double*, double*, int*);
    void dtrsv_ (const char*, const char*, const char*, int*, double*, int*, double*, int*);
    void dgemv_ (const char*, int*, int*, double*, double*, int*, double*, int*, double*, double*, int*);
    void sl_init_ (int*, int*, int*);
    void blacs_gridexit_ (int*);
    void blacs_gridinfo_ (int*, int*, int*, int*, int*);
    int numroc_ (int*, int*, int*, int*, int*);
    int indxl2g_ (int*, int*, int*, int*, int*);
    void descinit_ (int*, int*, int*, int*, int* , int*, int*, int*, int*, int*);
    void pdgetrf_ (int*, int*, double*, int*, int*, int*, int*, int*);
    void pdgetrs_ (char*, int*, int*, double*, int*, int*, int*, int*, double*, int*, int*, int*, int*);
    void pdgemr2d_ (int *m , int *n , double *a , int *ia , int *ja , int *desca , double *b , int *ib , int *jb , int *descb , int *ictxt );
    void pdtrsm_ (const char*, const char*, const char*, const char*, int*, int*, double*, double*, int*, int*, int*, double*, int*, int*, int*);
    int Csys2blacs_handle (MPI_Comm);
    void Cfree_blacs_system_handle (int);
    void Cblacs_gridinit (int*, const char*, int, int);
    void Cblacs_gridinfo (int, int*, int*, int*, int*);
    void Cblacs_gridexit (int);
}
void split_2d (int target, int& low, int& up);

// Dense LU of an m x m matrix kept on a ScaLAPACK grid of all ranks. The matrix is given
// by columns: rank p holds the columns c with c % nproc == p, column c at local index c / nproc.
class Scalapack_lu {
 public:
  ~Scalapack_lu() { if (ictxt >= 0) blacs_gridexit_(&ictxt); }
  // A_in: m x (local number of columns), column major; returns the info of pdgetrf
  int factor(int m_in, std::vector<double>& A_in) {
    int rank, nproc, zero = 0, one = 1, info = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
    m = m_in;
    int ictxt_in, nprow_in = 1, npcol_in = nproc, prow_in, pcol_in, desc_in[9], lld_in = std::max(1, m);
    sl_init_(&ictxt_in, &nprow_in, &npcol_in);
    blacs_gridinfo_(&ictxt_in, &nprow_in, &npcol_in, &prow_in, &pcol_in);
    if (pcol_in != rank) { std::cerr << "Scalapack_lu: process column " << pcol_in << " of rank " << rank << std::endl; MPI_Abort(MPI_COMM_WORLD, 1); }
    descinit_(desc_in, &m, &m, &one, &one, &zero, &zero, &ictxt_in, &lld_in, &info);
    bsize = 32;
    while (nproc * bsize > m && bsize > 1) bsize /= 2;
    split_2d(nproc, nprow, npcol);
    sl_init_(&ictxt, &nprow, &npcol);
    blacs_gridinfo_(&ictxt, &nprow, &npcol, &prow, &pcol);
    const int nrow = numroc_(&m, &bsize, &prow, &zero, &nprow), ncol = numroc_(&m, &bsize, &pcol, &zero, &npcol);
    int lld = std::max(1, nrow);
    A.assign(std::max<size_t>(1, size_t(nrow) * ncol), 0.);
    descinit_(desc, &m, &m, &bsize, &bsize, &zero, &zero, &ictxt, &lld, &info);
    if (A_in.empty()) A_in.resize(1);
    pdgemr2d_(&m, &m, A_in.data(), &one, &one, desc_in, A.data(), &one, &one, desc, &ictxt);
    blacs_gridexit_(&ictxt_in);
    std::vector<double>().swap(A_in);
    ipiv.assign(nrow + bsize, 0);
    pdgetrf_(&m, &m, A.data(), &one, &one, desc, ipiv.data(), &info);
    // (the solution is gathered from the first process column)
    counts.assign(nproc, 0); disp.assign(nproc, 0);
    for (int i = 0; i < nprow; ++i) counts[i * npcol] = numroc_(&m, &bsize, &i, &zero, &nprow);
    for (int r = 0, off = 0; r < nproc; ++r) { disp[r] = off; off += counts[r]; }
    return info;
  }
  // b: the right-hand side (the same on every rank), replaced by the solution
  void solve(std::vector<double>& b) {
    int rank, zero = 0, one = 1, info = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    const int nrow = numroc_(&m, &bsize, &prow, &zero, &nprow);
    int lld = std::max(1, nrow), desc_b[9];
    std::vector<double> B(lld);
    for (int i = 1; i <= nrow; ++i) B[i - 1] = b[indxl2g_(&i, &bsize, &prow, &zero, &nprow) - 1];
    descinit_(desc_b, &m, &one, &bsize, &one, &zero, &zero, &ictxt, &lld, &info);
    char trans = 'N';
    pdgetrs_(&trans, &m, &one, A.data(), &one, &one, desc, ipiv.data(), B.data(), &one, &one, desc_b, &info);
    std::vector<double> recv(m);
    MPI_Allgatherv(B.data(), counts[rank], MPI_DOUBLE, recv.data(), counts.data(), disp.data(), MPI_DOUBLE, MPI_COMM_WORLD);
    for (int i = 0; i < nprow; ++i)
      for (int k = 0; k < counts[i * npcol]; ++k) {
        int elem = k + 1, ii = i;
        b[indxl2g_(&elem, &bsize, &ii, &zero, &nprow) - 1] = recv[disp[i * npcol] + k];
      }
  }

 private:
  int m = 0, bsize = 0, nprow = 0, npcol = 0, prow = 0, pcol = 0, ictxt = -1, desc[9];
  std::vector<double> A;
  std::vector<int> ipiv, counts, disp;
};

class Block_lu {
 public:
  double t_columns = 0., t_blocks = 0., t_border = 0.;   // seconds of the last build (columns: slowest rank)
  double t_columns_local = 0.;                           // this rank's columns
  double t_route = 0., t_factor = 0., t_spread = 0.;     // parts of t_blocks: columns to the owners, factorisation, border columns
  int n_border = 0, n_blocks = 0, m_max = 0;             // size of the border system, blocks, largest block

  // col_block[j]: the block of unknown j (-1: none); column(j): column j of J (called by
  // the rank that computes it). False when the matrix does not have the structure (more
  // than max_free unknowns of no block, a block with more rows than unknowns or a
  // singular one): nothing is kept.
  bool build(int n_in, std::vector<int> col_block, const std::function<Array<double>(int)>& column, int max_free = 64) {
    using clock = std::chrono::steady_clock;
    auto since = [](clock::time_point t) { return std::chrono::duration<double>(clock::now() - t).count(); };
    int rank, nproc;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
    n = n_in;
    blocks.clear(); mine.clear();
    if (std::count(col_block.begin(), col_block.end(), -1) > max_free) return false;
    const int nblk = 1 + *std::max_element(col_block.begin(), col_block.end());

    // ---- this rank's columns (j % nproc == rank), their non-zero entries; per row the
    // lowest and highest block of the columns it has entries in
    auto t0 = clock::now();
    std::vector<int> cols, ri, rlo(n, INT_MAX), rhi(n, -1);
    std::vector<size_t> ptr{0};
    std::vector<double> va;
    for (int j = rank; j < n; j += nproc) {
      Array<double> col(column(j));
      const double* v = col.set_data();
      const int d = col_block[j];
      for (int r = 0; r < n; ++r)
        if (v[r] != 0.) {
          ri.push_back(r); va.push_back(v[r]);
          if (d >= 0) { rlo[r] = std::min(rlo[r], d); rhi[r] = std::max(rhi[r], d); }
        }
      cols.push_back(j); ptr.push_back(ri.size());
    }
    t_columns = t_columns_local = since(t0);
    MPI_Allreduce(MPI_IN_PLACE, &t_columns, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    auto t1 = clock::now();
    MPI_Allreduce(MPI_IN_PLACE, rlo.data(), n, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, rhi.data(), n, MPI_INT, MPI_MAX, MPI_COMM_WORLD);

    // ---- rows and unknowns of the blocks; position of every row and unknown in its list
    std::vector<int> row_block(n, -1), m(nblk, 0), nu(nblk, 0), rpos(n), cpos(n);
    for (int r = 0; r < n; ++r) if (rlo[r] == rhi[r]) row_block[r] = rlo[r];
    for (int r = 0; r < n; ++r) if (row_block[r] >= 0) ++m[row_block[r]];
    for (int j = 0; j < n; ++j) if (col_block[j] >= 0) ++nu[col_block[j]];
    for (int d = 0; d < nblk; ++d) {
      if (m[d] > nu[d]) return false;
      if (m[d] == 0) for (int j = 0; j < n; ++j) if (col_block[j] == d) col_block[j] = -1;   // (no interior)
    }
    std::vector<std::vector<int>> brow(nblk), bcol(nblk);
    brd_rows.clear(); free_cols.clear();
    for (int r = 0; r < n; ++r) { auto& l = (row_block[r] >= 0) ? brow[row_block[r]] : brd_rows; rpos[r] = (int)l.size(); l.push_back(r); }
    for (int j = 0; j < n; ++j) { auto& l = (col_block[j] >= 0) ? bcol[col_block[j]] : free_cols; cpos[j] = (int)l.size(); l.push_back(j); }
    const int ng = (int)free_cols.size(), nB = (int)brd_rows.size();
    if (ng > max_free) return false;
    int nact = 0;
    for (int d = 0; d < nblk; ++d) if (m[d] > 0) ++nact;
    // with enough ranks, block k has the group of ranks r with r * nact / nproc == k
    const bool groups = (nproc >= 4 * nact);
    for (int d = 0, k = 0, off = 0; d < nblk; ++d) {
      if (m[d] == 0) continue;
      Block b;
      b.d = d; b.m = m[d]; b.nb = nu[d] - m[d]; b.off = off;
      b.owner = groups ? int((long(k) * nproc + nact - 1) / nact) : k % nproc;   // (the first rank of its group)
      ++k;
      off += b.nb;
      blocks.push_back(b);
      m_max = std::max(m_max, m[d]);
    }
    n_blocks = nact; n_border = nB;
    const int goff = nB - ng;   // (the unknowns of no block come last in the border system)

    // ---- the columns of no block, on every rank: Eg (n x ng)
    std::vector<double> Eg(size_t(n) * std::max(1, ng), 0.);
    for (size_t lc = 0; lc < cols.size(); ++lc)
      if (col_block[cols[lc]] < 0)
        for (size_t e = ptr[lc]; e < ptr[lc + 1]; ++e) Eg[ri[e] + size_t(n) * cpos[cols[lc]]] = va[e];
    for (int g = 0; g < ng; ++g) MPI_Allreduce(MPI_IN_PLACE, &Eg[size_t(n) * g], n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    // ---- the columns of every block to its owner, all blocks at the same time: T = R_d^T
    // (nd x md, row = unknown, column = bulk row) and Gt (nd x nt), the border rows the
    // block has entries in
    struct Work { std::vector<double> Gt, S; std::vector<int> touched, bidx; int info = 0; };
    std::vector<Work> work;   // (of the blocks this rank owns, as `mine`)
    {
      struct Pack { std::vector<int> ids, fi; std::vector<double> bulk, fv; };
      const int nk = (int)blocks.size();
      std::vector<Pack> out(nk), in;
      std::vector<int> kof(nblk, -1), owned;
      for (int k = 0; k < nk; ++k) { kof[blocks[k].d] = k; if (blocks[k].owner == rank) owned.push_back(k); }
      for (size_t lc = 0; lc < cols.size(); ++lc) {
        const int j = cols[lc], d = col_block[j];
        if (d < 0) continue;
        Pack& p = out[kof[d]];
        const size_t base = p.bulk.size();
        p.bulk.resize(base + m[d], 0.);
        p.ids.push_back(cpos[j]);
        for (size_t e = ptr[lc]; e < ptr[lc + 1]; ++e) {
          if (row_block[ri[e]] == d) p.bulk[base + rpos[ri[e]]] = va[e];
          else { p.fi.push_back(cpos[j]); p.fi.push_back(rpos[ri[e]]); p.fv.push_back(va[e]); }   // (a border row)
        }
      }
      // (numbers of columns and of border entries of every rank for every block)
      std::vector<int> cnt(2 * nk), all(size_t(2) * nk * nproc);
      for (int k = 0; k < nk; ++k) { cnt[2 * k] = (int)out[k].ids.size(); cnt[2 * k + 1] = (int)out[k].fv.size(); }
      MPI_Allgather(cnt.data(), 2 * nk, MPI_INT, all.data(), 2 * nk, MPI_INT, MPI_COMM_WORLD);
      std::vector<MPI_Request> req;
      auto post = [&](bool recv, void* buf, int count, MPI_Datatype type, int peer, int tag) {
        if (count == 0) return;
        req.emplace_back();
        if (recv) MPI_Irecv(buf, count, type, peer, tag, MPI_COMM_WORLD, &req.back());
        else MPI_Isend(buf, count, type, peer, tag, MPI_COMM_WORLD, &req.back());
      };
      in.resize(owned.size());
      for (size_t i = 0; i < owned.size(); ++i) {
        const int k = owned[i], md = blocks[k].m;
        size_t nc = 0, ne = 0;
        for (int p = 0; p < nproc; ++p) { nc += all[2 * k + size_t(2) * nk * p]; ne += all[2 * k + 1 + size_t(2) * nk * p]; }
        in[i].ids.resize(nc); in[i].bulk.resize(nc * md); in[i].fi.resize(2 * ne); in[i].fv.resize(ne);
        nc = ne = 0;
        for (int p = 0; p < nproc; ++p) {
          const int c0 = all[2 * k + size_t(2) * nk * p], c1 = all[2 * k + 1 + size_t(2) * nk * p];
          post(true, in[i].ids.data() + nc, c0, MPI_INT, p, 4 * k);
          post(true, in[i].bulk.data() + nc * md, c0 * md, MPI_DOUBLE, p, 4 * k + 1);
          post(true, in[i].fi.data() + 2 * ne, 2 * c1, MPI_INT, p, 4 * k + 2);
          post(true, in[i].fv.data() + ne, c1, MPI_DOUBLE, p, 4 * k + 3);
          nc += c0; ne += c1;
        }
      }
      for (int k = 0; k < nk; ++k) {
        post(false, out[k].ids.data(), cnt[2 * k], MPI_INT, blocks[k].owner, 4 * k);
        post(false, out[k].bulk.data(), cnt[2 * k] * blocks[k].m, MPI_DOUBLE, blocks[k].owner, 4 * k + 1);
        post(false, out[k].fi.data(), 2 * cnt[2 * k + 1], MPI_INT, blocks[k].owner, 4 * k + 2);
        post(false, out[k].fv.data(), cnt[2 * k + 1], MPI_DOUBLE, blocks[k].owner, 4 * k + 3);
      }
      MPI_Waitall((int)req.size(), req.data(), MPI_STATUSES_IGNORE);
      std::vector<Pack>().swap(out);
      for (size_t i = 0; i < owned.size(); ++i) {
        const Block& b = blocks[owned[i]];
        const int d = b.d, md = b.m, nd = nu[d];
        Pack& g = in[i];
        Own o;
        Work w;
        o.blk = owned[i]; o.nd = nd; o.rows = brow[d];
        o.T.assign(size_t(nd) * md, 0.);
        for (size_t q = 0; q < g.ids.size(); ++q)
          for (int k = 0; k < md; ++k) o.T[g.ids[q] + size_t(nd) * k] = g.bulk[q * md + k];
        std::vector<double>().swap(g.bulk);
        std::vector<int> tmap(nB, -1);
        for (size_t e = 0; e < g.fv.size(); ++e) tmap[g.fi[2 * e + 1]] = 0;
        for (int r = 0; r < nB; ++r) if (tmap[r] == 0) { tmap[r] = (int)w.touched.size(); w.touched.push_back(r); }
        o.nt = (int)w.touched.size();
        w.Gt.assign(std::max<size_t>(1, size_t(nd) * o.nt), 0.);
        for (size_t e = 0; e < g.fv.size(); ++e) w.Gt[g.fi[2 * e] + size_t(nd) * tmap[g.fi[2 * e + 1]]] = g.fv[e];
        mine.push_back(std::move(o));
        work.push_back(std::move(w));
      }
    }

    t_route = since(t1);
    auto tf = clock::now();
    // ---- the blocks are factorised, all at the same time (no communication between them).
    // A large block by the ranks of its group on their own ScaLAPACK grid: T goes from
    // the owner to the grid, P T = L U and Z = L2 L1^-1 there, and back with the pivots.
    std::vector<int> gpiv;   // (owner) the pivots of its block from the grid
    if (groups) {
      const int k = std::min(nact - 1, int(long(rank) * nact / nproc));
      const Block& b = blocks[k];
      MPI_Comm gcomm;
      MPI_Comm_split(MPI_COMM_WORLD, k, rank, &gcomm);
      int gsize, grank;
      MPI_Comm_size(gcomm, &gsize);
      MPI_Comm_rank(gcomm, &grank);
      if (b.m >= 3000) {
        int nd = nu[b.d], md = b.m, nb = b.nb, zero = 0, one = 1, info = 0, bs = 64;
        const int npr = int(std::sqrt(double(gsize))), npc = gsize / npr;
        const int handle = Csys2blacs_handle(gcomm);
        int ctxt = handle, ctxt1 = handle, desc[9], desc1[9];
        Cblacs_gridinit(&ctxt, "R", npr, npc);
        Cblacs_gridinit(&ctxt1, "R", 1, 1);   // (the owner alone)
        std::vector<int> pv;
        if (grank < npr * npc) {
          int np_, nq_, myr, myc;
          Cblacs_gridinfo(ctxt, &np_, &nq_, &myr, &myc);
          const int lr = numroc_(&nd, &bs, &myr, &zero, &np_), lc = numroc_(&md, &bs, &myc, &zero, &nq_);
          int lld = std::max(1, lr);
          std::vector<double> Tl(std::max<size_t>(1, size_t(lr) * lc)), dummy(1);
          descinit_(desc, &nd, &md, &bs, &bs, &zero, &zero, &ctxt, &lld, &info);
          if (grank == 0) descinit_(desc1, &nd, &md, &nd, &md, &zero, &zero, &ctxt1, &nd, &info);
          else desc1[1] = -1;
          double* Town = (grank == 0) ? mine[0].T.data() : dummy.data();
          pdgemr2d_(&nd, &md, Town, &one, &one, desc1, Tl.data(), &one, &one, desc, &ctxt);
          std::vector<int> ip(lr + bs);
          pdgetrf_(&nd, &md, Tl.data(), &one, &one, desc, ip.data(), &info);
          if (info == 0 && nb > 0) {
            int ib = md + 1;
            double one_d = 1.;
            pdtrsm_("R", "L", "N", "U", &nb, &md, &one_d, Tl.data(), &one, &one, desc, Tl.data(), &ib, &one, desc);
          }
          pdgemr2d_(&nd, &md, Tl.data(), &one, &one, desc, Town, &one, &one, desc1, &ctxt);
          // (the pivots of the first process column: global row, row it was exchanged with)
          if (myc == 0)
            for (int i = 1; i <= lr; ++i) {
              const int g = indxl2g_(&i, &bs, &myr, &zero, &np_);
              if (g <= md) { pv.push_back(g); pv.push_back(ip[i - 1]); }
            }
          if (grank == 0) work[0].info = (info != 0) ? info : -1;   // (-1: factorised on the grid)
          Cblacs_gridexit(ctxt);
          if (grank == 0) Cblacs_gridexit(ctxt1);
        }
        Cfree_blacs_system_handle(handle);
        int np2 = (int)pv.size();
        std::vector<int> cnt(grank == 0 ? gsize : 0), dsp(cnt), all;
        MPI_Gather(&np2, 1, MPI_INT, cnt.data(), 1, MPI_INT, 0, gcomm);
        if (grank == 0) { int o = 0; for (int p = 0; p < gsize; ++p) { dsp[p] = o; o += cnt[p]; } all.resize(o); }
        MPI_Gatherv(pv.data(), np2, MPI_INT, all.data(), cnt.data(), dsp.data(), MPI_INT, 0, gcomm);
        if (grank == 0) { gpiv.assign(md, 0); for (size_t e = 0; e < all.size(); e += 2) gpiv[all[e] - 1] = all[e + 1]; }
      }
      MPI_Comm_free(&gcomm);
    }
    std::vector<double> Mg(size_t(nB) * std::max(1, ng), 0.);
    for (size_t q = 0; q < mine.size(); ++q) {
      Own& o = mine[q];
      Work& w = work[q];
      const Block& b = blocks[o.blk];
      int one = 1, nd = o.nd, md = b.m, nb = b.nb, nt = o.nt, ng_ = ng;
      double one_d = 1., mone = -1., zero_d = 0.;
      // P T = L U and Z = L2 L1^-1 (in place of L2), unless done on the grid; the same row
      // exchanges for Gt and for the list of the unknowns
      std::vector<int> ipiv(md), idx(bcol[b.d]);
      if (w.info == -1) { ipiv = gpiv; w.info = 0; }
      else if (w.info == 0) {
        dgetrf_(&nd, &md, o.T.data(), &nd, ipiv.data(), &w.info);
        if (w.info == 0 && nb > 0) dtrsm_("R", "L", "N", "U", &nb, &md, &one_d, o.T.data(), &nd, o.T.data() + md, &nd);
      }
      if (w.info != 0) continue;
      if (nt > 0) dlaswp_(&nt, w.Gt.data(), &nd, &one, &md, ipiv.data(), &one);
      for (int k = 0; k < md; ++k) std::swap(idx[k], idx[ipiv[k] - 1]);
      o.iidx.assign(idx.begin(), idx.begin() + md);
      w.bidx.assign(idx.begin() + md, idx.end());
      // C^T = Gt (rows of the interior unknowns)
      o.Ct.assign(std::max<size_t>(1, size_t(md) * nt), 0.);
      for (int t = 0; t < nt; ++t) std::copy(&w.Gt[size_t(nd) * t], &w.Gt[size_t(nd) * t] + md, &o.Ct[size_t(md) * t]);
      // (S - C Z^T)^T = Gt (rows of the border unknowns) - Z C^T, nb x nt
      if (nb > 0 && nt > 0) dgemm_("N", "N", &nb, &nt, &md, &mone, o.T.data() + md, &nd, o.Ct.data(), &md, &one_d, w.Gt.data() + md, &nd);
      w.S.resize(size_t(nb) * nt);
      for (int t = 0; t < nt; ++t) for (int k = 0; k < nb; ++k) w.S[k + size_t(nb) * t] = w.Gt[md + k + size_t(nd) * t];
      std::vector<double>().swap(w.Gt);
      // Vg = A^-1 E_d (md x ng) and its border rows C Vg
      o.Vg.assign(size_t(md) * std::max(1, ng), 0.);
      for (int g = 0; g < ng; ++g) for (int k = 0; k < md; ++k) o.Vg[k + size_t(md) * g] = Eg[o.rows[k] + size_t(n) * g];
      if (ng > 0) {
        dtrsm_("L", "U", "T", "N", &md, &ng_, &one_d, o.T.data(), &nd, o.Vg.data(), &md);
        dtrsm_("L", "L", "T", "U", &md, &ng_, &one_d, o.T.data(), &nd, o.Vg.data(), &md);
        if (nt > 0) {
          std::vector<double> cv(size_t(nt) * ng);
          dgemm_("T", "N", &nt, &ng_, &md, &one_d, o.Ct.data(), &md, o.Vg.data(), &md, &zero_d, cv.data(), &nt);
          for (int g = 0; g < ng; ++g) for (int t = 0; t < nt; ++t) Mg[w.touched[t] + size_t(nB) * g] -= cv[t + size_t(nt) * g];
        }
      }
      o.touched = w.touched;
    }

    t_factor = since(tf);
    MPI_Allreduce(MPI_IN_PLACE, &t_factor, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    auto ts = clock::now();
    // ---- the blocks' columns of the border matrix to the ranks that hold them (this
    // rank's columns: nB x ncb, column c at local index c / nproc)
    const int ncb = (nB > rank) ? (nB - rank - 1) / nproc + 1 : 0;
    std::vector<double> Min(size_t(nB) * ncb, 0.);
    bool ok = true;
    size_t q = 0;
    for (Block& b : blocks) {
      const bool own = (rank == b.owner);
      const int nb = b.nb;
      Work* w = own ? &work[q++] : nullptr;
      int hdr[2] = {own ? w->info : 0, own ? (int)w->touched.size() : 0};   // info of dgetrf, border rows touched
      MPI_Bcast(hdr, 2, MPI_INT, b.owner, MPI_COMM_WORLD);
      if (hdr[0] != 0) { ok = false; continue; }
      const int nt = hdr[1];
      std::vector<int> touched(nt);
      b.bidx.resize(nb);
      if (own) { touched = w->touched; b.bidx = w->bidx; }
      MPI_Bcast(touched.data(), nt, MPI_INT, b.owner, MPI_COMM_WORLD);
      MPI_Bcast(b.bidx.data(), nb, MPI_INT, b.owner, MPI_COMM_WORLD);
      std::vector<int> sc(own ? nproc : 0, 0), sd(own ? nproc : 0, 0);
      std::vector<double> sbuf;
      if (own) {
        for (int k = 0; k < nb; ++k) sc[(b.off + k) % nproc] += nt;
        for (int p = 1; p < nproc; ++p) sd[p] = sd[p - 1] + sc[p - 1];
        sbuf.resize(std::max<size_t>(1, size_t(nb) * nt));
        std::vector<int> fill(sd);
        for (int k = 0; k < nb; ++k) {
          const int p = (b.off + k) % nproc;
          for (int t = 0; t < nt; ++t) sbuf[fill[p] + t] = w->S[k + size_t(nb) * t];
          fill[p] += nt;
        }
      }
      std::vector<int> myk;
      for (int k = 0; k < nb; ++k) if ((b.off + k) % nproc == rank) myk.push_back(k);
      std::vector<double> rbuf(std::max<size_t>(1, myk.size() * nt));
      MPI_Scatterv(sbuf.data(), sc.data(), sd.data(), MPI_DOUBLE, rbuf.data(), (int)myk.size() * nt, MPI_DOUBLE, b.owner, MPI_COMM_WORLD);
      for (size_t i = 0; i < myk.size(); ++i)
        for (int t = 0; t < nt; ++t) Min[touched[t] + size_t(nB) * ((b.off + myk[i]) / nproc)] = rbuf[i * nt + t];
    }
    if (!ok) { blocks.clear(); mine.clear(); return false; }
    t_blocks = since(t1);
    t_spread = since(ts);

    // ---- the columns of the unknowns of no block, then the LU of the border matrix
    auto t2 = clock::now();
    for (int g = 0; g < ng; ++g) {
      MPI_Allreduce(MPI_IN_PLACE, &Mg[size_t(nB) * g], nB, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      if ((goff + g) % nproc != rank) continue;
      for (int i = 0; i < nB; ++i) Min[i + size_t(nB) * ((goff + g) / nproc)] = Mg[i + size_t(nB) * g] + Eg[brd_rows[i] + size_t(n) * g];
    }
    border.reset(new Scalapack_lu);
    const int info = border->factor(nB, Min);
    t_border = since(t2);
    if (info != 0) { blocks.clear(); mine.clear(); border.reset(); return false; }
    return true;
  }

  // b: the right-hand side, the same on every rank; x: the solution, on every rank
  void solve(const Array<double>& b, Array<double>& x) {
    const int nB = n_border, ng = (int)free_cols.size(), goff = nB - ng;
    int one = 1;
    double one_d = 1., mone = -1., zero_d = 0.;
    // owners: y = A^-1 r_d, and C y off the border right-hand side
    std::vector<double> z(nB, 0.);
    for (Own& o : mine) {
      int md = (int)o.rows.size(), nd = o.nd, nt = o.nt;
      o.y.resize(md);
      for (int k = 0; k < md; ++k) o.y[k] = b(o.rows[k]);
      dtrsv_("U", "T", "N", &md, o.T.data(), &nd, o.y.data(), &one);
      dtrsv_("L", "T", "U", &md, o.T.data(), &nd, o.y.data(), &one);
      if (nt == 0) continue;
      std::vector<double> cy(nt);
      dgemv_("T", &md, &nt, &one_d, o.Ct.data(), &md, o.y.data(), &one, &zero_d, cy.data(), &one);
      for (int t = 0; t < nt; ++t) z[o.touched[t]] -= cy[t];
    }
    MPI_Allreduce(MPI_IN_PLACE, z.data(), nB, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    for (int i = 0; i < nB; ++i) z[i] += b(brd_rows[i]);
    border->solve(z);
    // owners: x_I = y - Vg x_g - Z^T x_B
    std::vector<double> xs(n, 0.);
    for (Own& o : mine) {
      const Block& blk = blocks[o.blk];
      int md = (int)o.rows.size(), nd = o.nd, nb = blk.nb, ng_ = ng;
      if (ng > 0) dgemv_("N", &md, &ng_, &mone, o.Vg.data(), &md, &z[goff], &one, &one_d, o.y.data(), &one);
      if (nb > 0) dgemv_("T", &nb, &md, &mone, o.T.data() + md, &nd, &z[blk.off], &one, &one_d, o.y.data(), &one);
      for (int k = 0; k < md; ++k) xs[o.iidx[k]] = o.y[k];
    }
    MPI_Allreduce(MPI_IN_PLACE, xs.data(), n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    for (const Block& blk : blocks) for (int k = 0; k < blk.nb; ++k) xs[blk.bidx[k]] = z[blk.off + k];
    for (int g = 0; g < ng; ++g) xs[free_cols[g]] = z[goff + g];
    for (int i = 0; i < n; ++i) x.set(i) = xs[i];
  }

 private:
  struct Block {   // known to every rank
    int d, m, nb, owner, off;    // block, interior and border unknowns, owner, offset in the border system
    std::vector<int> bidx;       // its border unknowns
  };
  struct Own {     // the factors, on the owner
    int blk, nd, nt;
    std::vector<double> T, Ct, Vg, y;       // L1, U and Z (nd x m); C^T (m x nt); A^-1 E_d (m x ng); work
    std::vector<int> rows, iidx, touched;   // bulk rows, interior unknowns, border rows of C
  };
  int n = 0;
  std::vector<Block> blocks;
  std::vector<Own> mine;
  std::vector<int> brd_rows, free_cols;
  std::unique_ptr<Scalapack_lu> border;
};
}  // namespace Kadath
