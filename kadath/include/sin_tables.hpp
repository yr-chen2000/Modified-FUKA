/*
 * Cached sine tables of the 1d Chebyshev / Fourier transforms (2026-10-05). coef_1d_* and
 * coef_i_1d_* evaluated sin(M_PI*i/(n-1)) and friends for every element of every line
 * (~5% of a Jacobian column). The tables hold the values of the very same expressions,
 * so the transforms are bit-identical.
 *   kind 0: sin(M_PI*i/(n-1))   kind 1: sin(M_PI/2.*i/(n-1))   kind 2: sin(M_PI*i/2/(n-1))
 */
#ifndef __SIN_TABLES_HPP_
#define __SIN_TABLES_HPP_
#include <cmath>
#include <vector>
namespace Kadath {
inline const double* sin_tab(int kind, int n) {
	static std::vector<std::vector<double>> tabs[3] ;
	std::vector<std::vector<double>>& v = tabs[kind] ;
	if ((int) v.size() <= n) v.resize(n+1) ;
	std::vector<double>& t = v[n] ;
	if (t.empty()) {
		t.assign(n, 0.) ;
		if (n > 1)
			for (int i=0 ; i<n ; i++)
				t[i] = (kind==0) ? sin(M_PI*i/(n-1)) : (kind==1) ? sin(M_PI/2.*i/(n-1)) : sin(M_PI*i/2/(n-1)) ;
	}
	return t.data() ;
}
}
#endif
