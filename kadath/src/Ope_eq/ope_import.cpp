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

#include "ope_eq.hpp"
#include "scalar.hpp"
#include "tensor.hpp"
#include "system_of_eqs.hpp"
namespace Kadath {
// Linearization preserves the reflection class of each imported component.
// A column with no source on this interface has an exact zero derivative.
static void match_derivative_basis(Tensor& derivative, const Tensor& value, int dom,
                                   int count, const Array<int>& domains, Tensor** sources) {
  for (int c=0; c<value.get_n_comp(); ++c) {
    const Array<int> index=value.indices(c);
    Val_domain& out=derivative.set(index).set_domain(dom);
    bool zero=true;
    for (int i=0; i<count; ++i) {
      if (!(*sources[i])(index)(domains(i)).check_if_zero()) { zero=false; break; }
    }
    if (zero) out.set_zero();
    else if (!out.check_if_zero() && value(index)(dom).get_base().is_def() &&
             (!out.get_base().is_def() || !(out.get_base()==value(index)(dom).get_base()))) {
      out.coef_i();
      out.set_in_conf();
      out.set_base()=value(index)(dom).get_base();
    }
  }
}

bool Colj_context::active = false ;
long Colj_context::epoch = 0 ;
bool Colj_context::all = true ;
int Colj_context::doms[3] = {-1, -1, -1} ;

Ope_import::Ope_import (const System_of_eqs* zesys, int dd, int bb, const char* target) : Ope_eq(zesys, dd), bound(bb),
  others(syst->get_space().get_indices_matching_non_std(dd, bb)), cache_epoch(-1), cache_val(0x0) {
  
	n_ope = others.get_size(1) ;
	parts = new Ope_eq* [n_ope] ;
	for (int i=0 ; i<n_ope ; i++)
	  parts[i] = syst->give_ope (others(0, i), target, others(1, i)) ; 
}

Ope_import::~Ope_import() {
	clear_cache() ;
}

void Ope_import::clear_cache() const {
	if (cache_val!=0x0)
	  delete cache_val ;
	cache_val = 0x0 ;
	for (Tensor* z : cache_zero)
	  delete z ;
	cache_zero.clear() ;
	cache_epoch = -1 ;
}

Term_eq Ope_import::action() const {

	const Domain* zedom = syst->get_space().get_domain(dom) ;

	// Jacobian column with the imported value already known in this assembly: only
	// the parts in a domain the column touches have a non-zero derivative; the value
	// (interpolation at every boundary point, the bulk of the cost) is not redone
	if (Colj_context::active && (cache_epoch==Colj_context::epoch) && (cache_val!=0x0)) {
	    Array<int> zedoms (n_ope) ;
	    Term_eq** res = new Term_eq* [n_ope] ;
	    Tensor** parts_der = new Tensor* [n_ope] ;
	    bool any = false ;
	    for (int i=0 ; i<n_ope ; i++) {
	      zedoms.set(i) = parts[i]->get_dom() ;
	      if (Colj_context::affects(zedoms(i))) {
		res[i] = new Term_eq (parts[i]->action()) ;
		parts_der[i] = res[i]->der_t ;
		if (parts_der[i]==0x0) {
		  // no derivative carried: fall back to the full evaluation below
		  for (int j=0 ; j<=i ; j++) if (res[j]!=0x0) delete res[j] ;
		  delete [] res ; delete [] parts_der ;
		  clear_cache() ;
		  return action() ;
		}
		any = true ;
	      }
	      else {
		res[i] = 0x0 ;
		parts_der[i] = cache_zero[i] ;
	      }
	    }
	    Tensor* der ;
	    if (any) {
	      der = new Tensor (zedom->import(dom, bound, n_ope, zedoms, parts_der)) ;
              match_derivative_basis(*der,*cache_val,dom,n_ope,zedoms,parts_der);
            }
	    else {
	      der = new Tensor (*cache_val, false) ;
	      for (int nc=0 ; nc<der->get_n_comp() ; nc++)
		der->set(der->indices(nc)).set_domain(dom).set_zero() ;
	    }
	    for (int i=0 ; i<n_ope ; i++)
	      if (res[i]!=0x0) delete res[i] ;
	    delete [] res ;
	    delete [] parts_der ;
	    Term_eq result (dom, *cache_val, *der) ;
	    delete der ;
	    return result ;
	}

	Term_eq** res = new Term_eq* [n_ope] ;
	for (int i=0 ; i<n_ope ; i++)
	    res[i] = new Term_eq (parts[i]->action()) ;
	
	Term_eq result (zedom->import(dom, bound, n_ope, res)) ;

        if (result.der_t && result.val_t) {
          Array<int> domains(n_ope);
          std::vector<Tensor*> sources(n_ope);
          for (int i=0; i<n_ope; ++i) {
            domains.set(i)=res[i]->get_dom();
            sources[i]=res[i]->der_t;
          }
          match_derivative_basis(*result.der_t,*result.val_t,dom,n_ope,domains,sources.data());
        }

	if (Colj_context::active && (result.type_data==TERM_T) && (result.der_t!=0x0)) {
	    clear_cache() ;
	    cache_val = new Tensor (*result.val_t) ;
	    for (int i=0 ; i<n_ope ; i++) {
	      Tensor* z = new Tensor (*res[i]->val_t, false) ;
	      for (int nc=0 ; nc<z->get_n_comp() ; nc++)
		z->set(z->indices(nc)).set_domain(parts[i]->get_dom()).set_zero() ;
	      cache_zero.push_back(z) ;
	    }
	    cache_epoch = Colj_context::epoch ;
	}

	for (int i=0 ; i<n_ope ; i++)
	    delete res[i] ;
	delete [] res ;
	
	return result ;
}
}
