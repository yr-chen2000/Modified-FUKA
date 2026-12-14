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

#include "system_of_eqs.hpp"
#include "ope_eq.hpp"
#include "scalar.hpp"
#include "adapted.hpp"
namespace Kadath {
namespace {
// the phi cut of an Eq_bc handed to the adapted shell while it counts or exports the condition
struct Mcut_scope {
	const Domain_shell_outer_adapted* d = 0x0 ;
	Mcut_scope (const Domain* dom, int mcut) {
		if (mcut>=0) { d = dynamic_cast<const Domain_shell_outer_adapted*>(dom) ; if (d!=0x0) d->bc_mcut = mcut ; }
	}
	~Mcut_scope () { if (d!=0x0) d->bc_mcut = -1 ; }
} ;
}
Eq_bc::Eq_bc(const Domain* zedom, int dd, int bb, Ope_eq* so, int nused, Array<int>** pused) : Equation(zedom, dd, 1, nused, pused), bound(bb) {
	parts[0] = so ;
}

Eq_bc::~Eq_bc() {
}

void Eq_bc::export_val(int& conte, Term_eq** residus, Array<double>& sec, int& pos_res) const {
	Mcut_scope scope (dom, mcut) ;
	
	assert (residus[conte]->get_type_data()==TERM_T) ;
	dom->export_tau_boundary (residus[conte]->get_val_t(), ndom, bound, sec, pos_res, *n_cond, n_cmp_used, p_cmp_used) ;
	conte ++ ;
}

void Eq_bc::export_der(int& conte, Term_eq** residus, Array<double>& sec, int& pos_res) const {
	Mcut_scope scope (dom, mcut) ;
	
	assert (residus[conte]->get_type_data()==TERM_T) ;
	dom->export_tau_boundary (residus[conte]->get_der_t(), ndom, bound, sec, pos_res, *n_cond, n_cmp_used, p_cmp_used) ;
	conte ++ ;
}

Array<int> Eq_bc::do_nbr_conditions (const Tensor& tt)  const {
	Mcut_scope scope (dom, mcut) ;
	return dom->nbr_conditions_boundary (tt, ndom, bound, n_cmp_used, p_cmp_used) ;
}

bool Eq_bc::take_into_account (int target) const {
	if (target==ndom)
		return true ;
	else
		return false ;
}
}
