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

#include "headcpp.hpp"
#include "val_domain.hpp"
#include "scalar.hpp"

#include "line_traversal.hpp"
namespace Kadath {
Array<double> Base_spectral::ope_1d (int (*func) (int, Array<double>&), 
			int var, const Array<double>& in, Base_spectral& base_out) const {
	
	Array<double> res (in.get_dimensions()) ;
	int nbr = in.get_size(var) ;
	std::vector<int> sizes(ndim) ;
	for (int d=0 ; d<ndim ; d++) sizes[d] = in.get_size(d) ;

	Index index_base (bases_1d[var]->get_dimensions()) ;
	Array<double> tab_1d (nbr) ;
	const double* pin = in.get_data() ;
	double* pout = res.set_data() ;
	double* tab = tab_1d.set_data() ;
	int stin = 0, stout = 0, base = 0 ;
	bool first = true ;
	for_each_line(ndim, sizes.data(), var, nbr, stin, stout,
	  [&]() { if (!first) index_base.inc() ; first = false ; base = (*bases_1d[var])(index_base) ; },
	  [&](int oi, int oo) {
	    for (int k=0 ; k<nbr ; k++) tab[k] = pin[oi + k*stin] ;
	    // Transformation
	    base_out.bases_1d[var]->set(index_base) = func(base, tab_1d) ;
	    for (int k=0 ; k<nbr ; k++) pout[oo + k*stout] = tab[k] ;
	  }) ;
	return res ;
}

}
