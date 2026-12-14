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
void coef_i_1d (int, Array<double>&) ;

void Base_spectral::coef_i_dim (int dim, int nbr_conf, Array<double> *& inout) const {
	
	Dim_array res_out(inout->get_dimensions()) ;
	res_out.set(dim) = nbr_conf ;
	Array<double> res (res_out) ;

	int nbr_coef = inout->get_size(dim) ;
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
	for_each_line(ndim, sizes.data(), dim, nbr_conf, stin, stout,
	  [&]() { if (!first) index_base.inc() ; first = false ; base = (*bases_1d[dim])(index_base) ; },
	  [&](int oi, int oo) {
	    for (int k=0 ; k<nbr_coef ; k++) tab[k] = pin[oi + k*stin] ;
	    // Transformation
	    coef_i_1d(base, tab_1d) ;
	    for (int k=0 ; k<nbr_conf ; k++) pout[oo + k*stout] = tab[k] ;
	  }) ;
	
	delete inout ;
	inout = new Array<double>(res) ;
}

Array<double> Base_spectral::coef_i (const Dim_array& in_conf, const Array<double>& cof) const {
	// Recopie
	Array<double>* conf = new Array<double> (cof) ;
	for (int d=0 ; d<ndim ; d++)
	      coef_i_dim(d, in_conf(d), conf) ;
	Array<double> res (*conf) ;
	delete conf ;
	return res ;
}

}

