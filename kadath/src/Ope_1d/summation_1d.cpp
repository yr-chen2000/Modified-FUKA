// clang-format off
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

#include "point.hpp"
#include "index.hpp"
#include "base_spectral.hpp"
#include "array.hpp"
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
namespace Kadath {
double summation_1d_pasprevu (double, const Array<double>&) {
	cout << "Summation_1d not implemented." << endl ;
	abort() ;
} 

double summation_1d_cheb (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nr = tab.get_size(0) ;
	double tm2 = 1. ;
	double tm1 = xx ;
	double tm ;
	
	double res = tab(0)*tm2 ;
	if (nr>1)
		res += tab(1)*tm1 ;
	for (int i=2 ; i<nr ; i++) {
		tm = 2*xx*tm1 - tm2 ;
		res += tab(i)*tm ;
		tm2 = tm1 ;
		tm1 = tm ;
	}
	return res ;
}

double summation_1d_cheb_even (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nr = tab.get_size(0) ;
	double tm2 = 1. ;
	double tm1 = xx ;
	double tm ;
	
	double res = tab(0)*tm2 ;
	for (int i=1 ; i<nr ; i++) {
		tm = 2*xx*tm1 - tm2 ;
		res += tab(i)*tm ;
		tm2 = tm1 ;
		tm1 = tm ;
		tm = 2*xx*tm1 - tm2 ;
		tm2 = tm1 ;
		tm1 = tm ;
	}
	return res ;
}

double summation_1d_cheb_odd (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nr = tab.get_size(0) ;
	double tm2 = 1. ;
	double tm1 = xx ;
	double tm ;
	
	
	double res = tab(0)*tm1 ;
	for (int i=1 ; i<nr ; i++) {
		tm = 2*xx*tm1 - tm2 ;
		tm2 = tm1 ;
		tm1 = tm ;
		tm = 2*xx*tm1 - tm2 ;
		res += tab(i)*tm ;
		tm2 = tm1 ;
		tm1 = tm ;
	}
	return res ;
}

double summation_1d_leg(double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nr = tab.get_size(0) ;
	double plm2 = 1. ;
	double plm1 = xx ;
	double pl ;
	
	double res = tab(0)*plm2 ;
	if (nr>1)
		res += tab(1)*plm1 ;
	for (int l=2 ; l<nr ; l++) {
		pl = ((2*l-1)*xx*plm1 - (l-1)*plm2)/l ;
		res += tab(l)*pl ;
		plm2 = plm1 ;
		plm1 = pl ;
	}
	return res ;
}

double summation_1d_leg_even (double xx, const Array<double>& tab) {

	assert (tab.get_ndim()==1) ;
	int nr = tab.get_size(0) ;
	double plm2 = 1. ;
	double plm1 = xx ;
	double pl ;
	
	double res = tab(0)*plm2 ;
	int courant ;
	for (int l=1 ; l<nr ; l++) {
		courant = 2*l ;
		pl = ((2*courant-1)*xx*plm1 - (courant-1)*plm2)/courant ;
		res += tab(l)*pl ;
		plm2 = plm1 ;
		plm1 = pl ;
		courant ++ ;
		pl = ((2*courant-1)*xx*plm1 - (courant-1)*plm2)/courant ;
		plm2 = plm1 ;
		plm1 = pl ;
	}

	return res ;
}


double summation_1d_leg_odd (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nr = tab.get_size(0) ;
	double plm2 = 1. ;
	double plm1 = xx ;
	double pl ;
	
	double res = tab(0)*plm1 ;
	int courant ;
	for (int l=1 ; l<nr ; l++) {
		courant = 2*l ;
		pl = ((2*courant-1)*xx*plm1 - (courant-1)*plm2)/courant ;
		plm2 = plm1 ;
		plm1 = pl ;
		courant ++ ;
		pl = ((2*courant-1)*xx*plm1 - (courant-1)*plm2)/courant ;
		res += tab(l)*pl ;
		plm2 = plm1 ;
		plm1 = pl ;
	}
	return res ;
}

double summation_1d_cossin (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=0 ; i<nbr ; i++)
		res += (i%2==0) ? tab(i)*cos((i/2)*xx) : tab(i)*sin((i-1)/2*xx) ;
	return res ;
}


double summation_1d_cossin_even (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=0 ; i<nbr ; i++) 
		res += (i%2==0) ? tab(i)*cos(i*xx) : tab(i)*sin((i-1)*xx);
	return res ;
}

double summation_1d_cossin_odd (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=0 ; i<nbr ; i++) 
		res += (i%2==0) ? tab(i)*cos((i+1)*xx) : tab(i)*sin(i*xx);
	return res ;
}

double summation_1d_cos (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=0 ; i<nbr ; i++) 
		res += tab(i)*cos(i*xx) ;
	return res ;
}

double summation_1d_sin (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=1 ; i<nbr ; i++) 
		res += tab(i)*sin(i*xx) ;
	return res ;
}

double summation_1d_cos_even (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=0 ; i<nbr ; i++) 
		res += tab(i)*cos(2*i*xx) ;
	return res ;
}

double summation_1d_cos_odd (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=0 ; i<nbr ; i++) 
		res += tab(i)*cos((2*i+1)*xx) ;
	return res ;
}

double summation_1d_sin_even (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=1 ; i<nbr ; i++) 
		res += tab(i)*sin(2*i*xx) ;
	return res ;
}

double summation_1d_sin_odd (double xx, const Array<double>& tab) {
	assert (tab.get_ndim()==1) ;
	int nbr = tab.get_size(0) ;
	double res = 0 ;
	for (int i=0 ; i<nbr ; i++) 
		res += tab(i)*sin((2*i+1)*xx) ;
	return res ;
}


double summation_1d (int base, double xx, const Array<double>& tab) {

    static double (*summation_1d[NBR_MAX_BASE])(double, const Array<double>&) ;
    static bool premier_appel = true ;
    // Premier appel
    if (premier_appel) {
	premier_appel = false ;

	for (int i=0; i<NBR_MAX_BASE; i++)
	    summation_1d[i] = summation_1d_pasprevu ;

	summation_1d[CHEB] = summation_1d_cheb ;
	summation_1d[CHEB_EVEN] = summation_1d_cheb_even ;
	summation_1d[CHEB_ODD] = summation_1d_cheb_odd ;
	summation_1d[COSSIN] = summation_1d_cossin ;
	summation_1d[COS_EVEN] = summation_1d_cos_even ;
	summation_1d[COS_ODD] = summation_1d_cos_odd ;
	summation_1d[SIN_ODD] = summation_1d_sin_odd ;
	summation_1d[SIN_EVEN] = summation_1d_sin_even ;
	summation_1d[COS] = summation_1d_cos ;
	summation_1d[SIN] = summation_1d_sin ;
	summation_1d[LEG] = summation_1d_leg ;
	summation_1d[LEG_EVEN] = summation_1d_leg_even ;
	summation_1d[LEG_ODD] = summation_1d_leg_odd ;
	summation_1d[COSSIN_EVEN] = summation_1d_cossin_even ;	
	summation_1d[COSSIN_ODD] = summation_1d_cossin_odd ;
	}
	
        return summation_1d[base](xx, tab) ;
}

// Sums the coefficients cf at the numerical coordinates num, dimension by
// dimension, without Index bookkeeping or heap copies. cf is stored
// row-major (last index fastest), and bases_1d[d] has the shape of
// dimensions d+1..ndim-1 of cf. Each 1d summation is linear in its
// coefficients, so the values of the basis functions at num(d+1) are
// computed once per base (by summing unit vectors with summation_1d), and the
// summation over dimension d becomes a contiguous multiply-add over the
// remaining ones, in the same order as before (the results are identical).
// The basis values depend only on (base, n, x); they are kept in a small
// direct-mapped cache, since callers such as the exporters evaluate many
// fields at the same point one after the other (with other points, e.g. for
// the surfaces of adapted domains, in between). Values are copied out of the
// cache, so an entry evicted later in the same call does no harm.
namespace {
struct Phi_entry {
	int base = -1 ;
	int n = 0 ;
	double x = 0 ;
	std::vector<double> v ;
} ;
const int phi_cache_size = 1024 ;
int phi_slot (int base, int n, double x) {
	std::uint64_t h ;
	std::memcpy(&h, &x, sizeof h) ;
	h ^= (std::uint64_t(base) << 8) ^ std::uint64_t(n) ;
	h *= 0x9e3779b97f4a7c15ULL ;
	return int(h >> 54) ;   // 10 bits
}
}

double Base_spectral::summation (const Point& num, const Array<double>& cf) const {
	thread_local std::vector<double> buf[2] ;
	thread_local std::vector<Phi_entry> cache (phi_cache_size) ;
	thread_local std::vector<double> phil ;
	const double* ptab[NBR_MAX_BASE] ;
	const double* in = cf.get_data() ;
	int mm = cf.get_nbr() ;
	int cur = 0 ;
	for (int d=0 ; d<ndim ; d++) {
		const int n = cf.get_size(d) ;
		const double x = num(d+1) ;
		mm /= n ;
		const Array<int>& bases = *bases_1d[d] ;
		if (bases.get_nbr() != mm) {
			cerr << "Base_spectral::summation: unexpected shape of bases_1d" << endl ;
			abort() ;
		}
		const int* bb = bases.get_data() ;
		for (int b=0 ; b<NBR_MAX_BASE ; b++)
			ptab[b] = nullptr ;
		phil.resize(std::size_t(NBR_MAX_BASE)*n) ;
		for (int m=0 ; m<mm ; m++) {
			const int b = bb[m] ;
			if (ptab[b] != nullptr)
				continue ;
			Phi_entry& e = cache[phi_slot(b, n, x)] ;
			if (!(e.base==b && e.n==n && e.x==x)) {
				e.base = b ;
				e.n = n ;
				e.x = x ;
				e.v.resize(n) ;
				Array<double> unit (n) ;
				for (int k=0 ; k<n ; k++) {
					for (int j=0 ; j<n ; j++)
						unit.set(j) = (j==k) ? 1. : 0. ;
					e.v[k] = summation_1d (b, x, unit) ;
				}
			}
			double* p = phil.data() + std::size_t(b)*n ;
			std::copy(e.v.begin(), e.v.end(), p) ;
			ptab[b] = p ;
		}
		std::vector<double>& out = buf[cur] ;
		out.assign(mm, 0.) ;
		double* po = out.data() ;
		for (int k=0 ; k<n ; k++) {
			const double* row = in + std::size_t(k)*mm ;
			for (int m=0 ; m<mm ; m++)
				po[m] += row[m] * ptab[bb[m]][k] ;
		}
		in = po ;
		cur ^= 1 ;
	}
	return in[0] ;
}
}
