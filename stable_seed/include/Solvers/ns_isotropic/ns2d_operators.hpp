#pragma once
// User operators of ns2d's isotropic star solver (from ns2d, ns2d_angular_operator.hpp;
// see ns_isotropic.hpp). Always active here (ns2d: NS2D_FULL_ANGULAR, NS2D_ODD_ANGULAR).
#include "kadath.hpp"
#include <cstdlib>
#include <stdexcept>

namespace Kadath { namespace ns2d {
// Exact angular operator on the stored COS_EVEN coefficients. Successive
// first derivatives lose the Nyquist cosine through its zero sine samples.
inline Val_domain ns_iso_even_angular(const Val_domain& value, bool spherical) {
  if (value.check_if_zero()) return value;
  value.coef();
  if ((*value.get_base().get_base_1d(1))(0) != COS_EVEN)
    throw std::runtime_error("even angular operator requires COS_EVEN");
  Array<double> c(value.get_coef());
  Val_domain result(value); result.annule_hard_coef();
  Index pos(value.get_domain()->get_nbr_coefs());
  for (int i=0;i<c.get_size(0);++i) {
    pos.set(0)=i;
    for (int j=1;j<c.get_size(1);++j) {
      double k=2*j, coeff=c(i,j);
      pos.set(1)=j;
      result.set_coef(pos) += -k*(k+(spherical ? 1 : 0))*coeff;
      if (spherical) {
        pos.set(1)=0; result.set_coef(pos) -= k*coeff;
        for (int l=1;l<j;++l) {pos.set(1)=l; result.set_coef(pos) -= 2*k*coeff;}
      }
    }
  }
  return result;
}
inline Val_domain ns_iso_odd_angular(const Val_domain& value, bool spherical) {
  if (value.check_if_zero()) return value;
  value.coef();
  if ((*value.get_base().get_base_1d(1))(0) != SIN_ODD)
    throw std::runtime_error("odd angular operator requires SIN_ODD");
  Array<double> c(value.get_coef());
  Val_domain result(value); result.annule_hard_coef();
  Index pos(value.get_domain()->get_nbr_coefs());
  for (int i=0;i<c.get_size(0);++i) {
    pos.set(0)=i;
    for (int j=0;j<c.get_size(1);++j) {
      double k=2*j+1, coeff=c(i,j);
      pos.set(1)=j;
      result.set_coef(pos) += -k*(k+(spherical ? 1 : 0))*coeff;
      if (spherical)
        for (int l=0;l<j;++l) {pos.set(1)=l; result.set_coef(pos) -= 2*(2*l+1)*coeff;}
    }
  }
  return result;
}
inline Val_domain ns_iso_angular_correction(const Val_domain& value, bool spherical, bool odd=false) {
  if (value.check_if_zero()) return value;
  Val_domain dtheta(value.der_var(2));
  Val_domain old(dtheta.der_var(2));
  if (spherical) old += dtheta.mult_cos_theta().div_sin_theta();
  if (odd && spherical) old -= value.div_sin_theta().div_sin_theta();
  const Domain* domain=value.get_domain();
  return domain->div_r(domain->div_r((odd ? ns_iso_odd_angular(value,spherical) : ns_iso_even_angular(value,spherical))-old));
}
template<int kind>
Term_eq ns_iso_angular_action(const Term_eq& term, Param*) {
  const int d=term.get_dom();
  constexpr bool odd=kind>=2, spherical=kind%2;
  Scalar field(term.get_val_t()), result(field,false);
  const bool active = (d==0 || d==field.get_space().get_nbr_domains()-1);
  if (active) result.set_domain(d)=ns_iso_angular_correction(field(d),spherical,odd);
  else result.set_domain(d).set_zero();
  if (term.get_p_der_t()) {
    Scalar variation(term.get_der_t()), deriv(variation,false);
    if (active) deriv.set_domain(d)=ns_iso_angular_correction(variation(d),spherical,odd);
    else deriv.set_domain(d).set_zero();
    return Term_eq(d,result,deriv);
  }
  return Term_eq(d,result);
}
// r^2 Delta on the compactified coordinate x, where 1/r=alpha*(x-1).
// Form the regular operator directly, before any truncating r operations.
inline Val_domain ns_iso_compact_lap(const Val_domain& value, int kind) {
  if(value.check_if_zero()) return value;
  Val_domain dx(value.der_var(1));
  Val_domain result(dx.der_var(1).mult_xm1().mult_xm1());
  if(kind==0) result += dx.mult_xm1(); // flat 2D Poisson
  const bool odd=(*value.get_base().get_base_1d(1))(0)==SIN_ODD;
  result += odd ? ns_iso_odd_angular(value,kind!=0) : ns_iso_even_angular(value,kind!=0);
  return result;
}
template<int kind>
Term_eq ns_iso_compact_action(const Term_eq& term, Param*) {
  const int d=term.get_dom();
  Scalar field(term.get_val_t()),result(field,false);
  result.set_domain(d)=ns_iso_compact_lap(field(d),kind);
  if(term.get_p_der_t()) {
    Scalar variation(term.get_der_t()),deriv(variation,false);
    deriv.set_domain(d)=ns_iso_compact_lap(variation(d),kind);
    return Term_eq(d,result,deriv);
  }
  return Term_eq(d,result);
}
// Dimensionless derivatives and cot(theta) multiplication, without r divisions.
template<int kind>
Term_eq ns_iso_compact_first(const Term_eq& term, Param*) {
  const int d=term.get_dom();
  auto action=[](const Val_domain& v) -> Val_domain {
    if(v.check_if_zero()) return v;
    if constexpr(kind==0) return -v.der_var(1).mult_xm1(); // r*d/dr
    if constexpr(kind==1) return v.der_var(2);
    return v.mult_cos_theta().div_sin_theta();
  };
  Scalar field(term.get_val_t()),result(field,false);
  result.set_domain(d)=action(field(d));
  if(term.get_p_der_t()) {
    Scalar variation(term.get_der_t()),deriv(variation,false);
    deriv.set_domain(d)=action(variation(d));
    return Term_eq(d,result,deriv);
  }
  return Term_eq(d,result);
}
// Full-meridian (theta=0..pi, matching the native domain normalization)
// plane integral of a COMPACT source already multiplied by r^2:
// integral S*r*dr*dtheta = -integral (r^2*S)/(x-1) dx dtheta.
inline double ns_iso_compact_plane(const Val_domain& regular) {
  if(regular.check_if_zero()) return 0.;
  Val_domain v(regular.div_xm1());v.coef();
  if((*v.get_base().get_base_1d(1))(0)!=COS_EVEN)
    throw std::runtime_error("compact plane integral requires even scalar");
  Array<double> c(v.get_coef());double answer=0.;
  for(int i=0;i<c.get_size(0);i+=2) answer -= 2*M_PI*c(i,0)/(1.-i*i);
  return answer;
}
inline Term_eq ns_iso_regular_plane(const Term_eq& term, Param*) {
  int d=term.get_dom();const Space& space=term.get_val_t().get_space();
  if(d!=space.get_nbr_domains()-1) return space.get_domain(d)->integ_plane_term_eq(term);
  Scalar val(term.get_val_t());double v=ns_iso_compact_plane(val(d));
  if(term.get_p_der_t()) {
    Scalar der(term.get_der_t());return Term_eq(d,v,ns_iso_compact_plane(der(d)));
  }
  return Term_eq(d,v);
}
// Imported fields need to lie in the same affine space as Newton updates.
// Parity alone does not enforce the nucleus Galerkin origin conditions.
inline double ns_iso_project_core(Scalar& field) {
  const auto* core=dynamic_cast<const Domain_polar_nucleus*>(field.get_space().get_domain(0));
  if(!core) throw std::runtime_error("core projection requires polar nucleus");
  const Val_domain& v=field(0);if(v.check_if_zero()) return 0.;v.coef();
  Array<double> before(v.get_coef());
  const int angular=(*v.get_base().get_base_1d(1))(0);
  const int m=field.is_m_quant_affected() ? field.get_parameters()->get_m_quant() : 0;
  if(m>1 || (angular!=COS_EVEN && angular!=SIN_ODD)) throw std::runtime_error("unsupported core projection parity");
  const bool odd=angular==SIN_ODD;const int nr=before.get_size(0),nt=before.get_size(1);
  Array<double> free(core->nbr_unknowns_val_domain(v,m,0));int pos=0;
  for(int j=0;j<nt-(odd?1:0);++j)
    for(int i=(j==0?0:1);i<nr-(odd?1:0);++i) free.set(pos++)=before(i,j);
  if(pos!=free.get_size(0)) throw std::runtime_error("core projection unknown count mismatch");
  Val_domain projected(v);int used=0;core->affecte_tau_val_domain(projected,m,0,free,used);
  Array<double> after(projected.get_coef());double peak=0.;
  for(int j=0;j<nt;++j) for(int i=0;i<nr;++i) peak=std::max(peak,std::abs(after(i,j)-before(i,j)));
  field.set_domain(0)=projected;return peak;
}
} }
