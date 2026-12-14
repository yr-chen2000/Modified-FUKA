/*
    Copyright 2017 Philippe Grandclement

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

#include "base_spectral.hpp"
#include "array.hpp"
#include "array.hpp"
#include "array.hpp"

#include "line_traversal.hpp"
namespace Kadath {
int drop_cos_even_nyquist_n() {
	static const int val = (getenv("KADATH_DROP_COS_EVEN_NYQUIST")!=0x0) ? atoi(getenv("KADATH_DROP_COS_EVEN_NYQUIST")) : 0 ;
	return (val>0) ? val : 0 ;
}
bool drop_cos_even_nyquist() {
	return drop_cos_even_nyquist_n()>0 ;
}
void coef_1d (int, Array<double>&) ;

void Base_spectral::coef_dim (int dim, int nbr_coef, Array<double> *& inout) const {

	Dim_array res_out(inout->get_dimensions()) ;
	res_out.set(dim) = nbr_coef ;
	Array<double> res (res_out) ;

	int nbr_conf = inout->get_size(dim) ;
	int nbr = (nbr_coef > nbr_conf) ? nbr_coef : nbr_conf ;
	std::vector<int> sizes(ndim) ;
	for (int d=0 ; d<ndim ; d++) sizes[d] = inout->get_size(d) ;

	Index index_base (bases_1d[dim]->get_dimensions()) ;
	Array<double> tab_1d (nbr) ;
	const double* pin = inout->get_data() ;
	double* pout = res.set_data() ;
	double* tab = tab_1d.set_data() ;
	int stin = 0, stout = 0, base = 0 ;
	bool first = true ;
	for_each_line(ndim, sizes.data(), dim, nbr_coef, stin, stout,
	  [&]() { if (!first) index_base.inc() ; first = false ; base = (*bases_1d[dim])(index_base) ; },
	  [&](int oi, int oo) {
	    for (int k=0 ; k<nbr_conf ; k++) tab[k] = pin[oi + k*stin] ;
	    // Transformation
	    coef_1d(base, tab_1d) ;
	    for (int k=0 ; k<nbr_coef ; k++) pout[oo + k*stout] = tab[k] ;
	  }) ;
	
	delete inout ;
	inout = new Array<double>(res) ;
}

Array<double> Base_spectral::coef (const Dim_array& in_coef, const Array<double>& coloc) const {
	// Recopie
	Array<double>* cf = new Array<double> (coloc) ;
	for (int d=ndim-1 ; d>=0 ; d--) 
	      coef_dim(d, in_coef(d), cf) ;
	Array<double> res (*cf) ;
	delete cf ;
	return res ;
}

}

