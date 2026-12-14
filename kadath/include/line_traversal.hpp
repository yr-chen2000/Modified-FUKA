/*
 * Flat-offset traversal of the 1d lines of an Array along one dimension (2026-10-05).
 * Base_spectral::ope_1d, coef_dim and coef_i_dim stepped through the lines with
 * Index::inc(after), which carries on every step for dim > 0 (libc div, ~15% of a Jacobian
 * column, plus the Index -> offset arithmetic of every element access). Arrays are stored
 * row-major (the last index fastest), so the stride of dimension d is the product of the
 * sizes after it. The lines are visited in the same order as before (outer dimensions
 * > dim with dim+1 fastest, matching the Index of the 1d bases; inner dimensions < dim with
 * 0 fastest), so the results are identical.
 */
#ifndef __LINE_TRAVERSAL_HPP_
#define __LINE_TRAVERSAL_HPP_
#include <vector>
namespace Kadath {
// Calls body(in_offset, out_offset, outer_index) for every line along `dim`; the elements
// of a line are at offset + k * stride_in / stride_out. new_outer() is called before the
// lines of each outer position (once per outer index, in the order of the 1d bases).
template <class BodyF, class OuterF>
void for_each_line(int ndim, const int* sizes_in, int dim, int size_out_dim, int& stride_in, int& stride_out,
                   OuterF new_outer, BodyF body) {
	std::vector<int> Sin(ndim), Sout(ndim), nout(sizes_in, sizes_in + ndim) ;
	nout[dim] = size_out_dim ;
	Sin[ndim-1] = 1 ; Sout[ndim-1] = 1 ;
	for (int d=ndim-2 ; d>=0 ; d--) { Sin[d] = Sin[d+1]*sizes_in[d+1] ; Sout[d] = Sout[d+1]*nout[d+1] ; }
	stride_in = Sin[dim] ; stride_out = Sout[dim] ;
	int after = 1 ;
	for (int d=0 ; d<dim ; d++) after *= sizes_in[d] ;
	int before = 1 ;
	for (int d=dim+1 ; d<ndim ; d++) before *= sizes_in[d] ;
	std::vector<int> c(ndim, 0) ;
	int oin = 0, oout = 0 ;      // offsets of the outer coordinates (dims > dim)
	for (int i=0 ; i<before ; i++) {
		new_outer() ;
		for (int d=0 ; d<dim ; d++) c[d] = 0 ;
		int iin = 0, iout = 0 ;  // offsets of the inner coordinates (dims < dim)
		for (int j=0 ; j<after ; j++) {
			body(oin + iin, oout + iout) ;
			for (int d=0 ; d<dim ; d++) {   // next inner position, dimension 0 fastest
				if (c[d]+1 < sizes_in[d]) { c[d]++ ; iin += Sin[d] ; iout += Sout[d] ; break ; }
				iin -= c[d]*Sin[d] ; iout -= c[d]*Sout[d] ; c[d] = 0 ;
			}
		}
		for (int d=dim+1 ; d<ndim ; d++) {      // next outer position, dimension dim+1 fastest
			if (c[d]+1 < sizes_in[d]) { c[d]++ ; oin += Sin[d] ; oout += Sout[d] ; break ; }
			oin -= c[d]*Sin[d] ; oout -= c[d]*Sout[d] ; c[d] = 0 ;
		}
	}
}
}
#endif
