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

#include "array.hpp"
#include "adapted_polar.hpp"
#include "val_domain.hpp"
#include "array.hpp"
#include "scalar.hpp"
namespace Kadath {
int mult_cos_1d (int, Array<double>&) ;
int mult_sin_1d (int, Array<double>&) ;
int div_sin_1d (int, Array<double>&) ;
int div_cos_1d (int, Array<double>&) ;
int mult_x_1d (int, Array<double>&) ;

Val_domain Domain_polar_shell_outer_adapted::mult_cos_theta (const Val_domain& so) const {
	if (so.check_if_zero()) 
	  return so ;
	else {so.coef() ;
	Val_domain res(this) ;

	res.base = so.base ;	
	
	res.cf = new Array<double> (so.base.ope_1d(mult_cos_1d, 1, *so.cf, res.base)) ;
	res.in_coef = true ;
	return res ;}
}

Val_domain Domain_polar_shell_outer_adapted::mult_sin_theta (const Val_domain& so) const {
	if (so.check_if_zero()) 
	  return so ;
	else {so.coef() ;
	Val_domain res(this) ;

	res.base= so.base ;
	
	res.cf = new Array<double> (so.base.ope_1d(mult_sin_1d, 1, *so.cf, res.base)) ;
	res.in_coef = true ;
	return res ;}
}

Val_domain Domain_polar_shell_outer_adapted::div_sin_theta (const Val_domain& so) const {
	if (so.check_if_zero()) 
	  return so ;
	else {so.coef() ;
	Val_domain res(this) ;

	res.base = so.base ;	
	
	res.cf = new Array<double> (so.base.ope_1d(div_sin_1d, 1, *so.cf, res.base)) ;
	res.in_coef = true ;
	return res ;}
}



Val_domain Domain_polar_shell_outer_adapted::der_r (const Val_domain& so) const {
  if (so.check_if_zero()) 
	  return so ;
	else {

	return (so.der_var(1) * 2. / (*outer_radius - inner_radius)) ;
	
	}
}

Val_domain Domain_polar_shell_outer_adapted::div_r (const Val_domain& so) const {
  if (so.check_if_zero()) 
	  return so ;
	else {

	return (so/ get_radius()) ;
	
	}
}

Val_domain Domain_polar_shell_outer_adapted::mult_r (const Val_domain& so) const {
  if (so.check_if_zero()) 
	  return so ;
	else {

	return (so* get_radius()) ;
	
	}
}

Val_domain Domain_polar_shell_outer_adapted::laplacian (const Val_domain& so, int m) const {
  Val_domain derr (so.der_r()) ;
  Val_domain dert (so.der_var(2)) ;
  Val_domain res (derr.der_r() + div_r(2*derr + div_r(dert.der_var(2) + dert.mult_cos_theta().div_sin_theta()))) ;
  if (m!=0)
    res -= m * m * div_r(div_r(so.div_sin_theta().div_sin_theta())) ;
  return res ;
}

Val_domain Domain_polar_shell_outer_adapted::laplacian2 (const Val_domain& so, int m) const {
  Val_domain derr (so.der_r()) ;
  Val_domain dert (so.der_var(2)) ;
  Val_domain res (derr.der_r() + div_r(derr + div_r(dert.der_var(2)))) ;
  if (m!=0)
    res -= m * m * div_r(div_r(so.div_sin_theta().div_sin_theta())) ;
  return res ;
}

double Domain_polar_shell_outer_adapted::integrale (const Val_domain& so) const {
  if (so.check_if_zero())
    return 0 ;

  Val_domain r2 (get_radius()*get_radius()) ;
  r2.std_base() ;
  Val_domain integrant (r2*mult_sin_theta(so)*(*der_rad_term_eq->val_t)()(num_dom)) ;
  integrant.coef() ;
 
  long double res = 0 ;  // extended-precision accumulation of the moment table
  Array<double> cf (integrant.get_coef()) ;

  int baset = (*integrant.get_base().bases_1d[1]) (0) ;
  switch (baset) {
    case COS_ODD :
	break ;
    case SIN_EVEN :
	break ;
    case COS_EVEN : {
	// Only m=0 :
	double facttheta = M_PI ;
	int baser = (*integrant.get_base().bases_1d[0]) (0) ;
	switch (baser) {
	      case CHEB : {
		    for (int i=0 ; i<nbr_coefs(0) ; i+=2)
			res += facttheta * (1./double(i+1) - 1./double(i-1)) *cf(i,0) ;
		    break ;
		    }
	      case LEG : {
		   res += facttheta*2*cf(0,0) ;
		   break ;
		  }
	      default :
		  cerr << "Case not yet implemented in Domain_polar_shell_outer_adapted::integrale" << endl ;
		  abort() ;
	}
	break ;
    }
    case SIN_ODD : {
	  for (int j=0 ; j<nbr_coefs(1) ; j++) {
	    double facttheta = 2./double(2*j+1) ;
	    int baser = (*integrant.get_base().bases_1d[0]) (0) ;
	  switch (baser) {
	      case CHEB : {
		    for (int i=0 ; i<nbr_coefs(0) ; i+=2)
			res += facttheta * (1./double(i+1) - 1./double(i-1)) *cf(i,j) ;
		    break ;
		    }
	      case LEG : {
		   res += facttheta*2*cf(0,j) ;
		   break ;
		  }
	      default :
		  cerr << "Case not yet implemented in Domain_polar_shell_outer_adapted::integrale" << endl ;
		  abort() ;
	    }
      }
      break ;
    }
    default : 
      cerr << "Case not yet implemented in Domain_polar_shell_outer_adapted::integrale" << endl ;
      abort() ;
  }
  // Phi contribution :
  // res *= 2*M_PI;
  return res ;
}


double Domain_polar_shell_outer_adapted::integ_volume (const Val_domain& so) const {
  return integrale(so) ;
}

// Meridional-plane integral Int f r dr dtheta: same spectral moment tables
// as integrale, with the plane measure f * r * (dr/dxi) (no extra r, no
// sin(theta)). Needed by the 2D-Poisson monopole (GRV2 lambda) condition.
double Domain_polar_shell_outer_adapted::integ_plane (const Val_domain& so) const {
  if (so.check_if_zero())
    return 0 ;

  Val_domain r1 (get_radius()) ;
  r1.std_base() ;
  return integ_plane_raw (r1*so*(*der_rad_term_eq->val_t)()(num_dom)) ;
}

// raw moment-table sum of a fully assembled integrant (measure included):
// shared by integ_plane and the shape-variation part of integ_plane_term_eq
double Domain_polar_shell_outer_adapted::integ_plane_raw (const Val_domain& so) const {
  if (so.check_if_zero())
    return 0 ;

  Val_domain integrant (so) ;
  integrant.coef() ;

  long double res = 0 ;  // extended-precision accumulation of the moment table
  Array<double> cf (integrant.get_coef()) ;

  int baset = (*integrant.get_base().bases_1d[1]) (0) ;
  switch (baset) {
    case COS_ODD :
	break ;
    case SIN_EVEN :
	break ;
    case COS_EVEN : {
	// Only m=0 :
	double facttheta = M_PI ;
	int baser = (*integrant.get_base().bases_1d[0]) (0) ;
	switch (baser) {
	      case CHEB : {
		    for (int i=0 ; i<nbr_coefs(0) ; i+=2)
			res += facttheta * (1./double(i+1) - 1./double(i-1)) *cf(i,0) ;
		    break ;
		    }
	      case LEG : {
		   res += facttheta*2*cf(0,0) ;
		   break ;
		  }
	      default :
		  cerr << "Case not yet implemented in Domain_polar_shell_outer_adapted::integ_plane" << endl ;
		  abort() ;
	}
	break ;
    }
    case SIN_ODD : {
	  for (int j=0 ; j<nbr_coefs(1) ; j++) {
	    double facttheta = 2./double(2*j+1) ;
	    int baser = (*integrant.get_base().bases_1d[0]) (0) ;
	  switch (baser) {
	      case CHEB : {
		    for (int i=0 ; i<nbr_coefs(0) ; i+=2)
			res += facttheta * (1./double(i+1) - 1./double(i-1)) *cf(i,j) ;
		    break ;
		    }
	      case LEG : {
		   res += facttheta*2*cf(0,j) ;
		   break ;
		  }
	      default :
		  cerr << "Case not yet implemented in Domain_polar_shell_outer_adapted::integ_plane" << endl ;
		  abort() ;
	    }
      }
      break ;
    }
    default :
      cerr << "Case not yet implemented in Domain_polar_shell_outer_adapted::integ_plane" << endl ;
      abort() ;
  }
  return res ;
}

// Full variation of I = Int f r r_xi dxi dth: the generic Domain version
// only chains through f (quasi-Newton); on an adapted domain the mapping
// itself is a Newton unknown, so the measure contributes
// Int f (dr r_xi + r dr_xi).  Without this term the bordered Jacobian of
// integral equations paired with free-surface unknowns is rank-deficient
// along combined (shape, multiplier) directions.
Term_eq Domain_polar_shell_outer_adapted::integ_plane_term_eq (const Term_eq& target) const {
  int dom = target.get_dom() ;

  if (target.type_data != TERM_T) {
    cerr << "integ_plane_term_eq only defined for a tensor" << endl ;
    abort() ;
  }
  if (target.val_t->get_n_comp() != 1) {
    cerr << "integ_plane_term_eq only defined for a scalar" << endl ;
    abort() ;
  }

  Array<int> ind (target.val_t->indices(0)) ;
  Val_domain fval ((*target.val_t)(ind)(dom)) ;
  double const resval = integ_plane (fval) ;

  bool const f_der = (target.der_t != 0x0) ;
  bool const shape_der = (rad_term_eq->der_t != 0x0) &&
                         (der_rad_term_eq->der_t != 0x0) ;
  if (!f_der && !shape_der) {
    Term_eq res (dom, resval) ;
    return res ;
  }

  double resder = 0. ;
  if (f_der) {
    Val_domain fder ((*target.der_t)(ind)(dom)) ;
    resder += integ_plane (fder) ;
  }
  if (shape_der && !fval.check_if_zero()) {
    Val_domain r1 (get_radius()) ;
    r1.std_base() ;
    Val_domain dr ((*rad_term_eq->der_t)()(dom)) ;
    Val_domain rxi ((*der_rad_term_eq->val_t)()(dom)) ;
    Val_domain drxi ((*der_rad_term_eq->der_t)()(dom)) ;
    resder += integ_plane_raw (fval*(dr*rxi + r1*drxi)) ;
  }
  Term_eq res (dom, resval, resder) ;
  return res ;
}

// Full variation of I = Int f r^2 sinth r_xi dxi dth including the mapping
// (measure) variation, delta(r^2 r_xi) = 2 r dr r_xi + r^2 dr_xi -- see the
// inner-adapted twin for the rationale.
Term_eq Domain_polar_shell_outer_adapted::integ_volume_term_eq (const Term_eq& target) const {
  int dom = target.get_dom() ;

  if (target.type_data != TERM_T) {
    cerr << "integ_volume_term_eq only defined for a tensor" << endl ;
    abort() ;
  }
  if (target.val_t->get_n_comp() != 1) {
    cerr << "integ_volume_term_eq only defined for a scalar" << endl ;
    abort() ;
  }

  Array<int> ind (target.val_t->indices(0)) ;
  Val_domain fval ((*target.val_t)(ind)(dom)) ;
  double const resval = integrale (fval) ;

  bool const f_der = (target.der_t != 0x0) ;
  bool const shape_der = (rad_term_eq->der_t != 0x0) &&
                         (der_rad_term_eq->der_t != 0x0) ;
  if (!f_der && !shape_der) {
    Term_eq res (dom, resval) ;
    return res ;
  }

  double resder = 0. ;
  if (f_der) {
    Val_domain fder ((*target.der_t)(ind)(dom)) ;
    resder += integrale (fder) ;
  }
  if (shape_der && !fval.check_if_zero()) {
    Val_domain r1 (get_radius()) ;
    r1.std_base() ;
    Val_domain dr ((*rad_term_eq->der_t)()(dom)) ;
    Val_domain rxi ((*der_rad_term_eq->val_t)()(dom)) ;
    Val_domain drxi ((*der_rad_term_eq->der_t)()(dom)) ;
    resder += integ_plane_raw (mult_sin_theta(fval)*(2.*r1*dr*rxi + r1*r1*drxi)) ;
  }
  Term_eq res (dom, resval, resder) ;
  return res ;
}

}
