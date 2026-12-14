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
#include "scalar.hpp"
#include "metric.hpp"
#include "ope_eq.hpp"

#include <cstdlib>
#include <vector>

namespace Kadath {
Array<double> System_of_eqs::check_equations() {

	
	Array<double> sec (sec_member()) ;
	Array<double> errors (neq_int + neq) ;
	errors = 0 ;
      
	int pos = 0 ;
	for (int i=0 ; i<neq_int ; i++) {
	  errors.set(i) = fabs(sec(pos)) ;
	  pos ++ ;
	}

	for (int i=0 ; i<neq ; i++) {
	    double max = 0 ;
	    for (int j=0 ; j<eq[i]->get_n_cond_tot() ; j++) {
	      if (fabs(sec(pos)) > max)
		max = fabs(sec(pos)) ;
	      pos ++ ;
	    }
	    errors.set(neq_int+i) = max ;
	}
      return errors ;
}

Array<double> System_of_eqs::sec_member() {

	vars_to_terms() ;

	if (met!=0x0)
	  for (int d=dom_min ; d<=dom_max ; d++)
		met->update(d) ;
	for (int i=0 ; i<ndef ; i++)
		def[i]->compute_res() ;

	int conte = 0 ;
	for (int i=0 ; i<neq ; i++)
	     eq[i]->apply(conte, results) ;

	// Need to assert the size :
	if (nbr_conditions==-1) {
		nbr_conditions = 0 ;
		for (int i=0 ; i<neq_int ; i++)
			nbr_conditions ++ ;
		for (int i=0 ; i<neq ; i++)
		  nbr_conditions += eq[i]->get_n_cond_tot() ;
	}

	// Computation of the second member itself :
	Array<double> res (nbr_conditions) ;
	res = 0 ;
	conte = 0 ;
	int pos_res = 0 ;
	for (int i=0 ; i<neq_int ; i++) {
		res.set(pos_res) = eq_int[i]->get_val() ;
		pos_res ++ ;
	}

	for (int i=0 ; i<neq ; i++)
	    eq[i]->export_val(conte, results, res, pos_res) ;
	return res ;
}

Array<double> System_of_eqs::do_JX (const Array<double>& xx) {

	xx_to_ders(xx) ;	
	if (met!=0x0)  
	  for (int d=dom_min ; d<=dom_max ; d++)
		met->update(d) ;
	// Delete the definitions 
	for (int i=0 ; i<ndef ; i++)
		def[i]->compute_res() ;

	int conte = 0 ;
	for (int i=0 ; i<neq ; i++)  
	    eq[i]->apply(conte, results) ;
	
	if (nbr_conditions==-1) {
		cerr << "Number of conditions unknown ; call sec_member first" << endl ;
		abort() ;
	}
	
	Array<double> res (nbr_conditions) ;
	conte = 0 ;
	int pos_res = 0 ;
	res = 0 ;
	for (int i=0 ; i<neq_int ; i++) {
		res.set(pos_res) = eq_int[i]->get_der() ;
		pos_res ++ ;
	}

	for (int i=0 ; i<neq ; i++)
	    eq[i]->export_der(conte, results, res, pos_res) ;
	return res ;
}

Array<double> System_of_eqs::do_col_J (int cc) {

	assert ((cc>=0) && (cc<nbr_unknowns)) ;

	// Affecte nterms derivatives :
	int conte = 0 ;
	int zedom = -1 ;
	bool is_var_double = false ;
	Array<int> zedoms (2) ;
	zedoms = - 1 ;
	// Variable Domains :
	espace.affecte_coef_to_variable_domains(conte, cc, zedoms) ;
	if (zedoms(0)!=-1) {
	  update_terms_from_variable_domains(zedoms) ;
	  // the Newton update removes what the domain motion puts into the dropped (non-degree
	  // of freedom) cos-even theta Nyquist coefficients of the unknowns (zero_dropped_nyquist):
	  // the variation of the unknowns must not contain it either
	  if (drop_cos_even_nyquist())
	    for (int i=0 ; i<nterm ; i++) {
	      const int dom = term[i]->get_dom() ;
	      if ((dom!=zedoms(0)) && (dom!=zedoms(1))) continue ;
	      if (term[i]->get_p_der_t()==0x0) continue ;
	      Tensor dv (term[i]->get_der_t()) ;
	      zero_dropped_nyquist(dv, dom) ;
	      term[i]->set_der_t(dv) ;
	    }
	}
	else {
	  for (int i=0 ; i<nterm_cst ; i++)
	    cst[i]->set_der_zero() ;
	  for (int i=0 ; i<nterm ; i++)
	    term[i]->set_der_zero() ;
	}
	
	// Double 
	for (int i=0 ; i<nvar_double ; i++) {
		if (conte==cc) {
			for (int dd=dom_min ; dd<=dom_max ; dd++)
				term_double[i*ndom+(dd-dom_min)]->set_der_d(1.) ;
			is_var_double = true ;
		}
		else
			for (int dd=dom_min ; dd<=dom_max ; dd++)
				term_double[i*ndom+(dd-dom_min)]->set_der_d(0.) ;
		conte ++ ;
	}

	// Fields
	for (int i=0 ; i<nterm ; i++) {
		int dom = term[i]->get_dom() ;
		Tensor auxi (term[i]->get_val_t(), false) ;
		espace.get_domain(dom)->affecte_tau_one_coef(auxi, dom, cc, conte) ;
		for (int j=0 ; j<auxi.get_n_comp() ; j++) {
			// Si la base n'est pas affectee on la met
			if ((!auxi(auxi.indices(j))(dom).check_if_zero()) && (!auxi(auxi.indices(j))(dom).get_base().is_def()))
				auxi.set(auxi.indices(j)).set_domain(dom).set_base() = term[i]->get_val_t()(auxi.indices(j))(dom).get_base() ;
			if ((zedom==-1) && (!auxi(auxi.indices(j))(dom).check_if_zero()))
				zedom = dom ;
		}

		term[i]->set_der_t(auxi + term[i]->get_der_t()) ;
	}
	// the domains whose derivatives this column can make non-zero (see Colj_context)
	Colj_context::all = is_var_double ;
	Colj_context::doms[0] = zedom ;
	Colj_context::doms[1] = zedoms(0) ;
	Colj_context::doms[2] = zedoms(1) ;
	
	// Delete the metric derivative terms :
	if (met!=0x0)  
	  for (int d=dom_min ; d<=dom_max ; d++)
		met->update(d) ;
	  
	// Delete the definitions 
	// in an assembly (Colj_context::active) a definition no unknown enters keeps the
	// value of the preceding residual evaluation and a zero derivative
	if (Colj_context::active && !def_const_ready)
	  build_def_const() ;
	const bool skip_const = Colj_context::active && ((int) def_const.size() == ndef) ;
	// (a definition of another domain than the column's keeps a zero derivative)
	for (int i=0 ; i<ndef ; i++) {
	  const int def_dom = def[i]->get_dom() ;
	  if ((!skip_const || !def_const[i]) && (is_var_double || (def_dom == zedom) || (def_dom == zedoms(0)) || (def_dom == zedoms(1))))
	    def[i]->compute_res() ;
	  else
	    def[i]->get_res()->set_der_zero() ;
	}
	
	conte = 0 ;
	for (int i=0 ; i<neq ; i++) {
		if ((is_var_double) || (eq[i]->take_into_account(zedom)) || (eq[i]->take_into_account(zedoms(0))) || (eq[i]->take_into_account(zedoms(1))))
			eq[i]->apply(conte, results) ;
		else
			conte += eq[i]->n_ope ;
	}
		
	if (nbr_conditions==-1) {
		cerr << "Number of conditions unknown ; call sec_member first" << endl ;
		abort() ;
	}
	
	Array<double> res (nbr_conditions) ;
	conte = 0 ;
	int pos_res = 0 ;
	res = 0 ;
	for (int i=0 ; i<neq_int ; i++) {
		res.set(pos_res) = eq_int[i]->get_der() ;
		pos_res ++ ;
	} 
	
	for (int i=0 ; i<neq ; i++) {
		if ((is_var_double) || (eq[i]->take_into_account(zedom))|| (eq[i]->take_into_account(zedoms(0))) || (eq[i]->take_into_account(zedoms(1)))) {
		  eq[i]->export_der(conte, results, res, pos_res) ;
		}
		else
			{
			pos_res += eq[i]->n_cond_tot ;
			conte += eq[i]->n_ope ;
			}  
	}
	return res ;
}

void System_of_eqs::update_terms_from_variable_domains(const Array<int>& zedoms) {
  
	for (int i=0 ; i<nterm ; i++) {
	      int dom = term[i]->get_dom() ;
	      bool  todo = false ;
	      for (int d=0 ; d<zedoms.get_size(0) ; d++)
		  if (zedoms(d)==dom)
		      todo = true ;
	      if (todo)
		espace.get_domain(dom)->update_term_eq (term[i]) ;
	      else
		term[i]->set_der_zero() ;
	}
	  
	  for (int i=0 ; i<nterm_cst ; i++) 
	      if (cst[i]->get_type_data() == TERM_T) {
	      int dom = cst[i]->get_dom() ;
	      bool  todo = false ;
	      for (int d=0 ; d<zedoms.get_size(0) ; d++)
		  if (zedoms(d)==dom)
		      todo = true ;
	      if (todo)
		espace.get_domain(dom)->update_term_eq (cst[i]) ;
	      else
		cst[i]->set_der_zero() ;
	  } 
}}

// ---------------------------------------------------------------------------
// Constant definitions (2026-09-29): a definition whose operator tree reaches only
// constants (user constants, numbers, and other constant definitions) has a zero
// derivative in every Jacobian column and the value of the preceding residual
// evaluation, so do_col_J need not recompute it. Not used when the domains are
// variable (the constants then move with the mapping) or with a metric that is
// not flat (index manipulations would involve it).
// ---------------------------------------------------------------------------
#include <unordered_map>
#include <unordered_set>
namespace Kadath {
void System_of_eqs::build_def_const () {
	def_const_ready = true ;
	def_const.assign(ndef, 0) ;
	if (espace.nbr_unknowns_from_variable_domains() > 0)
	  return ;
	if ((met!=0x0) && (dynamic_cast<const Metric_flat*>(met)==0x0))
	  return ;
	std::unordered_set<const Term_eq*> constants ;
	for (int i=0 ; i<nterm_cst ; i++)
	  constants.insert(cst[i]) ;
	for (int i=0 ; i<ncst_hard ; i++)
	  constants.insert(cst_hard[i]) ;
	std::unordered_map<const Term_eq*, int> def_of ;
	for (int k=0 ; k<ndef ; k++)
	  def_of[def[k]->get_res()] = k ;
	// a definition only refers to earlier ones: one pass in order
	for (int k=0 ; k<ndef ; k++) {
	  std::vector<const Term_eq*> targets ;
	  def[k]->collect_targets(targets) ;
	  bool is_const = !targets.empty() ;
	  for (const Term_eq* t : targets) {
	    if (t==0x0) { is_const = false ; break ; }
	    if (constants.count(t)) continue ;
	    auto it = def_of.find(t) ;
	    if ((it!=def_of.end()) && (it->second<k) && def_const[it->second]) continue ;
	    is_const = false ;
	    break ;
	  }
	  def_const[k] = is_const ? 1 : 0 ;
	}
}}

// ---------------------------------------------------------------------------
// Distributed residual (2026-09-29): the equations are shared out among the MPI
// ranks, every rank evaluates its own equations and the definitions they need,
// and the rows are summed over the ranks. See system_of_eqs.hpp.
// ---------------------------------------------------------------------------
#include <mpi.h>
#include <map>
#include <unordered_map>
#include <algorithm>
namespace Kadath {
void System_of_eqs::build_dist_index () {
	int rank = 0, nproc = 1 ;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank) ;
	MPI_Comm_size(MPI_COMM_WORLD, &nproc) ;
	dist_index_ready = true ;
	dist_possible = (ndef_glob == 0) ;
	std::unordered_map<const Term_eq*, int> def_of ;
	for (int j=0 ; j<ndef ; j++)
		def_of[def[j]->get_res()] = j ;
	// definition -> definitions it references
	std::vector<std::vector<int>> def_deps (ndef) ;
	for (int j=0 ; j<ndef ; j++) {
		std::vector<const Term_eq*> t ;
		def[j]->collect_targets(t) ;
		for (auto p : t) {
			if (p==0x0) { dist_possible = false ; continue ; }
			auto it = def_of.find(p) ;
			if (it!=def_of.end() && it->second!=j) def_deps[j].push_back(it->second) ;
		}
	}
	// transitive closure of the definitions referenced by a list of targets
	auto close = [&](const std::vector<const Term_eq*>& t, std::vector<char>& mark) {
		std::vector<int> stack ;
		for (auto p : t) {
			if (p==0x0) { dist_possible = false ; continue ; }
			auto it = def_of.find(p) ;
			if (it!=def_of.end() && !mark[it->second]) { mark[it->second] = 1 ; stack.push_back(it->second) ; }
		}
		while (!stack.empty()) {
			const int j = stack.back() ; stack.pop_back() ;
			for (int k : def_deps[j]) if (!mark[k]) { mark[k] = 1 ; stack.push_back(k) ; }
		}
	} ;
	// work units: the equations of each domain, and all integral equations together
	struct Unit { std::vector<int> eqs ; bool eqint ; std::vector<char> defs ; long cost ; } ;
	std::map<int, std::vector<int>> by_dom ;
	for (int i=0 ; i<neq ; i++) by_dom[eq[i]->get_ndom_eq()].push_back(i) ;
	std::vector<Unit> units ;
	for (auto& g : by_dom) {
		Unit u ; u.eqs = g.second ; u.eqint = false ; u.defs.assign(ndef, 0) ;
		for (int i : u.eqs) { std::vector<const Term_eq*> t ; eq[i]->collect_targets(t) ; close(t, u.defs) ; }
		u.cost = 1 + std::count(u.defs.begin(), u.defs.end(), 1) ;
		units.push_back(u) ;
	}
	if (neq_int>0) {
		Unit u ; u.eqint = true ; u.defs.assign(ndef, 0) ;
		for (int i=0 ; i<neq_int ; i++) { std::vector<const Term_eq*> t ; eq_int[i]->collect_targets(t) ; close(t, u.defs) ; }
		u.cost = 1 + std::count(u.defs.begin(), u.defs.end(), 1) ;
		units.push_back(u) ;
	}
	// largest first onto the least loaded rank (deterministic: the same on every rank)
	std::stable_sort(units.begin(), units.end(), [](const Unit& a, const Unit& b) { return a.cost > b.cost ; }) ;
	std::vector<long> load (nproc, 0) ;
	dist_def_needed.assign(ndef, 0) ;
	dist_eq_mine.assign(neq, 0) ;
	dist_eqint_mine.assign(neq_int, 0) ;
	for (auto& u : units) {
		const int r = int(std::min_element(load.begin(), load.end()) - load.begin()) ;
		load[r] += u.cost ;
		if (r!=rank) continue ;
		for (int i : u.eqs) dist_eq_mine[i] = 1 ;
		if (u.eqint) for (int i=0 ; i<neq_int ; i++) dist_eqint_mine[i] = 1 ;
		for (int j=0 ; j<ndef ; j++) if (u.defs[j]) dist_def_needed[j] = 1 ;
	}
}

Array<double> System_of_eqs::sec_member_distributed () {
	int nproc = 1 ;
	MPI_Comm_size(MPI_COMM_WORLD, &nproc) ;
	if (nproc==1)
		return sec_member() ;
	if (!dist_index_ready)
		build_dist_index() ;
	if (!dist_possible)
		return sec_member() ;
	// first evaluation of a new system: the numbers of conditions of the equations
	// are only known on the ranks that apply them; they are summed below
	const bool first = (nbr_conditions==-1) ;

	vars_to_terms() ;
	if (met!=0x0)
	  for (int d=dom_min ; d<=dom_max ; d++)
		met->update(d) ;
	for (int i=0 ; i<ndef ; i++)
		if (dist_def_needed[i]) def[i]->compute_res() ;

	int conte = 0 ;
	for (int i=0 ; i<neq ; i++) {
		if (dist_eq_mine[i]) eq[i]->apply(conte, results) ;
		else conte += eq[i]->get_n_ope() ;
	}
	if (first || int(dist_ncond.size())!=neq) {
		dist_ncond.assign(neq, 0) ;
		for (int i=0 ; i<neq ; i++) if (dist_eq_mine[i]) dist_ncond[i] = eq[i]->get_n_cond_tot() ;
		MPI_Allreduce(MPI_IN_PLACE, dist_ncond.data(), neq, MPI_INT, MPI_SUM, MPI_COMM_WORLD) ;
		if (first) {
			nbr_conditions = neq_int ;
			for (int i=0 ; i<neq ; i++) nbr_conditions += dist_ncond[i] ;
		}
	}
	Array<double> res (nbr_conditions) ;
	res = 0 ;
	conte = 0 ;
	int pos_res = 0 ;
	for (int i=0 ; i<neq_int ; i++) {
		if (dist_eqint_mine[i]) res.set(pos_res) = eq_int[i]->get_val() ;
		pos_res ++ ;
	}
	for (int i=0 ; i<neq ; i++) {
		if (dist_eq_mine[i]) eq[i]->export_val(conte, results, res, pos_res) ;
		else { conte += eq[i]->get_n_ope() ; pos_res += dist_ncond[i] ; }
	}
	MPI_Allreduce(MPI_IN_PLACE, res.set_data(), nbr_conditions, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD) ;
	return res ;
}}
