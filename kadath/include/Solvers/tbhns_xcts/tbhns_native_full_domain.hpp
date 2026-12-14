#pragma once
// TBHNS-private native Kadath domains. No reflection projection, no split fields.
#include "kadath_bhns.hpp"
#include "bhns.hpp"
#include "adapted.hpp"
#include "homothetic.hpp"
#include "bispheric.hpp"
#include <type_traits>
#include <vector>
#include <stdexcept>
#include <cmath>
#include <functional>
#include "native_trial_projection.hpp"
namespace Kadath { namespace tbhns_native {
// Low-level one-dimensional kernels are supplied by libkadath.
} 
int mult_cos_1d(int,Array<double>&); int mult_sin_1d(int,Array<double>&);
int div_sin_1d(int,Array<double>&); int div_cos_1d(int,Array<double>&);
namespace tbhns_native {
struct DomainAccess : Domain { static void clear(Domain&d) { auto p=&DomainAccess::del_deriv; (d.*p)(); } };
// Marker limits state projection to these full-space domains, never legacy domains.
struct NativeTrialTag { virtual ~NativeTrialTag() = default; };
inline native_trial::Geometry trial_geometry(const Domain* d) {
  if(dynamic_cast<const Domain_nucleus*>(d))return native_trial::Geometry::nucleus;
  if(dynamic_cast<const Domain_bispheric_eta_first*>(d))return native_trial::Geometry::bispheric_axis0;
  if(dynamic_cast<const Domain_bispheric_rect*>(d)||dynamic_cast<const Domain_bispheric_chi_first*>(d))return native_trial::Geometry::bispheric_axis1;
  return native_trial::Geometry::shell;
}
inline std::vector<double> trial_coefficients(const Val_domain&v) {
  if(!v.get_base().is_def())throw std::runtime_error("Undefined native state basis");
  const auto dims=v.get_domain()->get_nbr_coefs();const auto geom=trial_geometry(v.get_domain());const bool bi=geom==native_trial::Geometry::bispheric_axis0||geom==native_trial::Geometry::bispheric_axis1;
  const auto&b=v.get_base();
  for(int k=0;k<dims(2);++k) {
    if(!bi){if((*b.get_base_1d(1))(k)!=((k/2)%2?SIN:COS))throw std::runtime_error("State projection requires standard scalar/Cartesian polar basis");
      for(int j=0;j<dims(1);++j)if((*b.get_base_1d(0))(j,k)!=(geom==native_trial::Geometry::nucleus?(j%2?CHEB_ODD:CHEB_EVEN):CHEB))throw std::runtime_error("State projection radial basis mismatch");
    }else if(geom==native_trial::Geometry::bispheric_axis0){if((*b.get_base_1d(1))(k)!=CHEB)throw std::runtime_error("State projection eta basis mismatch");for(int j=0;j<dims(1);++j)if((*b.get_base_1d(0))(j,k)!=((k/2)%2?CHEB_ODD:CHEB_EVEN))throw std::runtime_error("State projection chi-first basis mismatch");}
    else {if((*b.get_base_1d(1))(k)!=((k/2)%2?CHEB_ODD:CHEB_EVEN))throw std::runtime_error("State projection chi basis mismatch");for(int j=0;j<dims(1);++j)if((*b.get_base_1d(0))(j,k)!=CHEB)throw std::runtime_error("State projection eta-first basis mismatch");}
  }
  v.coef();std::vector<double>a(size_t(dims(0))*dims(1)*dims(2));Index p(dims);
  for(int i=0;i<dims(0);++i)for(int j=0;j<dims(1);++j)for(int k=0;k<dims(2);++k){p.set(0)=i;p.set(1)=j;p.set(2)=k;a[(size_t(i)*dims(1)+j)*dims(2)+k]=v.get_coef(p);}return a;
}
inline void project_native_trial_state(Val_domain&v) {
  if(v.check_if_zero()||!dynamic_cast<const NativeTrialTag*>(v.get_domain()))return;
  const auto dims=v.get_domain()->get_nbr_coefs();auto a=trial_coefficients(v);native_trial::project(a,dims(0),dims(1),dims(2),trial_geometry(v.get_domain()));Index p(dims);
  for(int i=0;i<dims(0);++i)for(int j=0;j<dims(1);++j)for(int k=0;k<dims(2);++k){p.set(0)=i;p.set(1)=j;p.set(2)=k;double x=a[(size_t(i)*dims(1)+j)*dims(2)+k];if(v.get_coef(p)!=x)v.set_coef(p)=x;}
}
inline void project_native_trial_state(Tensor&t,int only_domain=-1){for(int c=0;c<t.get_n_comp();++c)for(int d=only_domain<0?0:only_domain;d<=(only_domain<0?t.get_space().get_nbr_domains()-1:only_domain);++d)project_native_trial_state(t.set(t.indices(c)).set_domain(d));}
inline double native_trial_defect(const Val_domain&v) {
  if(v.check_if_zero()||!dynamic_cast<const NativeTrialTag*>(v.get_domain()))return 0.;
  const auto dims=v.get_domain()->get_nbr_coefs();auto a=trial_coefficients(v),raw=a;native_trial::project(a,dims(0),dims(1),dims(2),trial_geometry(v.get_domain()));double worst=0.;for(size_t i=0;i<a.size();++i)worst=std::max(worst,std::abs(a[i]-raw[i]));return worst;
}
inline double native_trial_defect(const Tensor&t){double worst=0.;for(int c=0;c<t.get_n_comp();++c)for(int d=0;d<t.get_space().get_nbr_domains();++d)worst=std::max(worst,native_trial_defect(t(t.indices(c))(d)));return worst;}
// Compatibility name used by the existing seed/reader; now restores all native
// trial-space constraints, including SIN and both polar parities. No reflection.
inline void project_polar_nyquist(Val_domain&v){project_native_trial_state(v);}
inline void project_polar_nyquist(Tensor&t,int only_domain=-1){project_native_trial_state(t,only_domain);}
struct Entry {int i,j,k;};
struct Piece {int i,j,k;double c;};
inline Array<int>& axis(Base_spectral& b,int d) {return *const_cast<Array<int>*>(b.get_base_1d(d));}
inline int bt(const Base_spectral& b,int k) {return (*b.get_base_1d(1))(k);}
inline int br(const Base_spectral& b,int j,int k) {return (*b.get_base_1d(0))(j,k);}
inline int flip(int b) {if(b==COS)return SIN;if(b==SIN)return COS;if(b==CHEB_EVEN)return CHEB_ODD;if(b==CHEB_ODD)return CHEB_EVEN;throw std::runtime_error("Invalid full-space basis flip");}
inline double sign(int n){return n%2?-1.:1.;}

template<class Parent> class FullDomain : public Parent, public NativeTrialTag {
  using D=Domain;
  static constexpr bool ball=std::is_same_v<Parent,Domain_nucleus>;
  static constexpr bool rect=std::is_same_v<Parent,Domain_bispheric_rect>;
  static constexpr bool chi=std::is_same_v<Parent,Domain_bispheric_chi_first>;
  static constexpr bool eta=std::is_same_v<Parent,Domain_bispheric_eta_first>;
  static constexpr bool bi=rect||chi||eta;
  static constexpr bool ia=std::is_base_of_v<Domain_shell_inner_adapted,Parent>;
  static constexpr bool oa=std::is_base_of_v<Domain_shell_outer_adapted,Parent>;
  static constexpr bool hom=std::is_same_v<Parent,Domain_shell_inner_homothetic>||std::is_same_v<Parent,Domain_shell_outer_homothetic>;
  static constexpr int ca=eta?0:1;
  using D::nbr_points; using D::nbr_coefs; using D::coloc; using D::num_dom;
  int nr()const{return nbr_coefs(0);} int nt()const{return nbr_coefs(1);} int nk()const{return nbr_coefs(2);}
  bool kp(int k)const{return k!=1&&k!=nk()-1;}
  void fail(const char*s)const{throw std::runtime_error(std::string("FullDomain: ")+s);}
  void cartesian(const Tensor&t,int d)const{if(t.get_valence()&&t.get_basis().get_basis(d)!=CARTESIAN_BASIS)fail("tau unknown/residual must use Cartesian components");}
  Base_spectral base(int tphase=0,int rphase=0)const {
    Base_spectral b(3);b.set(nbr_coefs,COSSIN,bi?CHEB_EVEN:COS,CHEB);
    for(int k=0;k<nk();++k){
      int m=k/2;
      if constexpr(bi){
        int rb=(m%2)^rphase?CHEB_ODD:CHEB_EVEN;
        if constexpr(ca==1)axis(b,1).set(k)=rb;
        else for(int j=0;j<nt();++j)axis(b,0).set(j,k)=rb;
        if constexpr(ca==0)axis(b,1).set(k)=CHEB;
      }else{
        axis(b,1).set(k)=((m%2)^tphase)?SIN:COS;
        for(int j=0;j<nt();++j)axis(b,0).set(j,k)=ball?(((j%2)^rphase)?CHEB_ODD:CHEB_EVEN):CHEB;
      }
    }return b;
  }
  std::vector<int> angular(const Base_spectral& b,int k,int drop=0)const{
    std::vector<int> a;int m=k/2;
    if constexpr(bi){
      const int n=ca==0?nr():nt();const int rb=ca==0?br(b,0,k):bt(b,k);
      for(int q=0;q<n-drop;++q)if(!(rb==CHEB_ODD&&q>=n-1-drop)&&!(rb==CHEB_EVEN&&m>0&&q==0))a.push_back(q);
    }else{
      int tb=bt(b,k);if(tb!=COS&&tb!=SIN)fail("legacy polar basis reached native full-space tau");
      for(int j=0;j<nt()-drop;++j){
        // On the full [0,pi] Lobatto grid the highest COS polar mode has
        // no independently sampled SIN partner. Keep the trial and test spaces
        // paired: the same endpoint mode is omitted for COS and SIN.
        if(tb==COS&&j==nt()-1)continue;
        if(tb==SIN&&(j==0||j==nt()-1))continue;
        if(tb==COS&&m>0&&j<2)continue;
        if(tb==SIN&&m>1&&j<3)continue;
        a.push_back(j);
      }
    }return a;
  }
  std::vector<std::pair<int,double>> astencil(const Base_spectral& b,int k,int q,bool dual)const{
    std::vector<std::pair<int,double>> a{{q,1.}};int m=k/2;
    if constexpr(bi){int rb=ca==0?br(b,0,k):bt(b,k);if(rb==CHEB_EVEN&&m>0)a.emplace_back(0,-sign(q)*(dual?2.:1.));}
    else if(bt(b,k)==COS&&m>0){int anchor=q%2;a.emplace_back(anchor,-((dual&&anchor==0)?2.:1.));}
    else if(bt(b,k)==SIN&&m>1){int anchor=q%2?1:2;a.emplace_back(anchor,-double(q)/anchor);}
    return a;
  }
  std::vector<std::pair<int,double>> rstencil(const Base_spectral& b,int j,int k,int i,bool dual)const{
    std::vector<std::pair<int,double>> r{{i,1.}};
    if constexpr(ball){int rb=br(b,j,k);if(rb==CHEB_EVEN&&j>0)r.emplace_back(0,-sign(i)*(dual?2.:1.));
      if(rb==CHEB_ODD&&j>1)r.emplace_back(0,-sign(i)*(2*i+1.));}
    return r;
  }
  std::vector<Entry> layout(const Base_spectral& b,int order)const{
    std::vector<Entry> v;
    for(int k=0;k<nk();++k)if(kp(k)){
      if constexpr(bi){int edrop=order?((eta||order==2)?2:1):0;int cdrop=order?1:0;
        for(int q:angular(b,k,cdrop))for(int e=0;e<(ca==0?nt():nr())-edrop;++e)v.push_back(ca==0?Entry{q,e,k}:Entry{e,q,k});
      }else for(int j:angular(b,k)){
        int lo=0,hi=nr();if constexpr(ball){int rb=br(b,j,k);if(rb==CHEB_ODD)--hi;if((rb==CHEB_EVEN&&j>0)||(rb==CHEB_ODD&&j>1))lo=1;if(order)--hi;}
        else hi-=order;
        for(int i=lo;i<hi;++i)v.push_back({i,j,k});
      }
    }return v;
  }
  std::vector<Piece> stencil(const Base_spectral&b,Entry e,bool dual)const{
    std::vector<Piece> a;
    if constexpr(bi){for(auto [q,w]:astencil(b,e.k,ca==0?e.i:e.j,dual))a.push_back(ca==0?Piece{q,e.j,e.k,w}:Piece{e.i,q,e.k,w});}
    else for(auto [j,w]:astencil(b,e.k,e.j,dual))for(auto[i,z]:rstencil(b,e.j,e.k,e.i,dual))a.push_back({i,j,e.k,w*z});
    return a;
  }
  Index index(int i,int j,int k)const{Index p(nbr_coefs);p.set(0)=i;p.set(1)=j;p.set(2)=k;return p;}
  void zero(Val_domain&v,const Base_spectral&b)const{v=0.;v.annule_hard_coef();v.set_base()=b;}
  void add(Val_domain&v,Entry e,double val)const{for(auto p:stencil(v.get_base(),e,false))v.set_coef(index(p.i,p.j,p.k))+=p.c*val;}
  double project(const Val_domain&v,Entry e)const{if(v.check_if_zero())return 0.;v.coef();double s=0;for(auto p:stencil(v.get_base(),e,true))s+=p.c*v.get_coef(index(p.i,p.j,p.k));return s;}
  struct Boundary {Entry e;int mode;}; // mode 0: chi/angle projection, 1: eta projection, 2: corner
  std::vector<Boundary> boundary(const Base_spectral& b,int bound,bool one=false)const{
    std::vector<Boundary> v;
    for(int k=0;k<nk();++k)if(kp(k)){
      if constexpr(!bi){for(int j:angular(b,k))v.push_back({{0,j,k},0});}
      else {
        bool onchi=false,oneta=false,corner=false;int cd=0,ed=0;
        if constexpr(rect){oneta=bound==INNER_BC||bound==ETA_PLUS_BC;onchi=bound==CHI_ONE_BC;corner=bound==OUTER_BC;cd=bound==ETA_PLUS_BC?1:0;ed=one?1:2;}
        if constexpr(chi){oneta=bound==INNER_BC||bound==OUTER_BC;onchi=bound==CHI_ONE_BC;ed=one?1:2;}
        if constexpr(eta){oneta=bound==ETA_MINUS_BC||bound==ETA_PLUS_BC;onchi=bound==OUTER_BC;cd=1;ed=0;}
        if(oneta)for(int q:angular(b,k,cd))v.push_back({ca==0?Entry{q,0,k}:Entry{0,q,k},0});
        if(onchi)for(int q=0;q<(ca==0?nt():nr())-ed;++q)v.push_back({ca==0?Entry{0,q,k}:Entry{q,0,k},1});
        if(corner)v.push_back({{0,0,k},2});
        if(!oneta&&!onchi&&!corner)fail("unknown bispherical boundary");
      }
    }return v;
  }
  double bproject(const Val_domain&v,int bound,Boundary q)const{
    if(v.check_if_zero())return 0.;
    if(!v.get_base().is_def())throw std::runtime_error("Nonzero boundary residual has undefined spectral basis: domain="+std::to_string(num_dom)+" boundary="+std::to_string(bound));
    if(q.mode!=0)return this->val_boundary(bound,v,index(q.e.i,q.e.j,q.e.k));
    double s=0.;int a=bi?(ca==0?q.e.i:q.e.j):q.e.j;
    for(auto [j,w]:astencil(v.get_base(),q.e.k,a,true)){
      Entry e=q.e;if constexpr(bi&&ca==0)e.i=j;else e.j=j;
      s+=w*this->val_boundary(bound,v,index(e.i,e.j,e.k));
    }return s;
  }
  Array<int> counts(const Tensor&t,int d,int order,int bound,int n,Array<int>**cmp,bool one=false)const{
    cartesian(t,d);Array<int> a(n<0?t.get_n_comp():n);
    for(int c=0;c<a.get_size(0);++c){auto ix=n<0?t.indices(c):*cmp[c];const auto&v=t(ix)(d);
      a.set(c)=bound<0?layout(v.get_base(),order).size():boundary(v.get_base(),bound,one).size();}return a;
  }
  Val_domain operation(const Val_domain&v,int dim,int(*fn)(int,Array<double>&),bool polarflip=false,bool radialflip=false)const{
    if(v.check_if_zero())return Val_domain(v);v.coef();Base_spectral b(v.get_base());
    Array<double>a(v.get_base().ope_1d(fn,dim,v.get_coef(),b));
    if(polarflip){for(int k=0;k<nk();++k)axis(b,1).set(k)=flip(bt(v.get_base(),k));}
    if(radialflip){if constexpr(ball||bi){int ax=bi?ca:0;Index p(b.get_base_1d(ax)->get_dimensions());do{axis(b,ax).set(p)=flip((*v.get_base().get_base_1d(ax))(p));}while(p.inc());}}
    Val_domain out(this);out.annule_hard_coef();out.set_base()=b;Index p(nbr_coefs);do{out.set_coef(p)=a(p);}while(p.inc());return out;
  }
  // Full polar moments: NOT twice an integral over the northern hemisphere.
  double moment(int tb,int j)const{
    // Integrate the original interpolant times sin(theta), without truncating
    // a new highest harmonic created by multiplying the angular weight.
    return tb==COS?(j%2?0.:2./(1.-double(j)*j)):(j==1?M_PI/2.:0.);
  }
  double angular_integral(const Val_domain&v,int bound)const{
    if(v.check_if_zero())return 0.;v.coef();double s=0;for(int j=0;j<nt();++j)s+=moment(bt(v.get_base(),0),j)*this->val_boundary(bound,v,index(0,j,0));return 2*M_PI*s;
  }
  double volume_integral(const Val_domain&v)const{
    if(v.check_if_zero())return 0.;v.coef();double s=0;
    for(int j=0;j<nt();++j){double radial=0;int rb=br(v.get_base(),j,0);
      for(int i=0;i<nr();++i){double w=0;if(rb==CHEB)w=i%2?0.:2./(1.-i*i);
        else if(rb==CHEB_EVEN)w=1./(1.-4.*i*i);
        else if(rb==CHEB_ODD){int n=2*i+1; // integral_0^1 T_n(x)
          w=(n==1)?.5:((sign((n-1)/2)*n-1.)/(double(n)*n-1.));
        }else fail("non-Chebyshev volume integral");
        radial+=w*v.get_coef(index(i,j,0));}
      s+=moment(bt(v.get_base(),0),j)*radial;
    }return 2*M_PI*s;
  }
public:
  template<class...Args> FullDomain(int radial,Args&&...args):Parent(std::forward<Args>(args)...){
    // Clear parent caches through the public base interface, before resizing.
    double surface=0.;
    if constexpr(ia) {this->inner_radius->coef();surface=this->inner_radius->get_coef(index(0,0,0));}
    if constexpr(oa) {this->outer_radius->coef();surface=this->outer_radius->get_coef(index(0,0,0));}
    DomainAccess::clear(*this);
    if constexpr(ia){delete this->inner_radius;this->inner_radius=nullptr;}
    if constexpr(oa){delete this->outer_radius;this->outer_radius=nullptr;}
    for(int a=0;a<3;++a){delete coloc[a];coloc[a]=nullptr;}
    nbr_points.set(0)=radial;nbr_points.set(1)=bi?radial:2*radial-1;nbr_points.set(2)=(bi ? 2 : 1)*(radial-1);do_coloc();
    if constexpr(bi){this->do_phi();if constexpr(eta){this->do_eta();this->do_bound_chi();this->do_chi();}else if constexpr(chi){this->do_chi();this->do_bound_eta();this->do_eta();}else{this->do_eta();this->do_chi();}}
    if constexpr(ia){this->inner_radius=new Val_domain(this);*this->inner_radius=surface;this->inner_radius->std_base();}
    if constexpr(oa){this->outer_radius=new Val_domain(this);*this->outer_radius=surface;this->outer_radius->std_base();}
  }
  void do_coloc()override{
    nbr_coefs=nbr_points;nbr_coefs.set(2)+=2;
    for(int a=0;a<3;++a){delete coloc[a];coloc[a]=new Array<double>(nbr_points(a));
      for(int i=0;i<nbr_points(a);++i){double x;
        if(a==2)x=2*M_PI*i/nbr_points(2);
        else if((bi&&a==ca)||(ball&&a==0))x=sin(M_PI*i/2/(nbr_points(a)-1));
        else if(!bi&&a==1)x=M_PI*i/(nbr_points(a)-1);
        else x=-cos(M_PI*i/(nbr_points(a)-1));
        coloc[a]->set(i)=x;
      }
    }
  }
  void set_cheb_base(Base_spectral&b)const override{b=base();}
  void set_anti_cheb_base(Base_spectral&b)const override{b=base();}
  void set_cheb_base_with_m(Base_spectral&b,int)const override{b=base();}
  void set_anti_cheb_base_with_m(Base_spectral&b,int)const override{b=base();}
  void set_cheb_r_base(Base_spectral&b)const override{b=base(0,ball?1:0);}
  void set_cheb_base_x_cart(Base_spectral&b)const override{b=base();}
  void set_cheb_base_y_cart(Base_spectral&b)const override{b=base();}
  void set_cheb_base_z_cart(Base_spectral&b)const override{b=base();}
  void set_cheb_base_xy_cart(Base_spectral&b)const override{b=base();}
  void set_cheb_base_xz_cart(Base_spectral&b)const override{b=base();}
  void set_cheb_base_yz_cart(Base_spectral&b)const override{b=base();}
  void set_cheb_base_r_spher(Base_spectral&b)const override{b=base(0,ball?1:0);}
  void set_cheb_base_t_spher(Base_spectral&b)const override{b=base(1,ball?1:0);}
  void set_cheb_base_p_spher(Base_spectral&b)const override{b=base(1,ball?1:0);}
  void set_cheb_base_rt_spher(Base_spectral&b)const override{b=base(1);}
  void set_cheb_base_rp_spher(Base_spectral&b)const override{b=base(1);}
  void set_cheb_base_tp_spher(Base_spectral&b)const override{b=base();}
  Base_spectral mult(const Base_spectral&a,const Base_spectral&b)const override{
    if(!a.is_def()||!b.is_def()){Base_spectral c(3);return c;}
    if constexpr(bi){int p=(ca==0?br(a,0,0):bt(a,0))==CHEB_ODD;int q=(ca==0?br(b,0,0):bt(b,0))==CHEB_ODD;return base(0,p^q);}
    else{return base((bt(a,0)==SIN)^(bt(b,0)==SIN),ball?((br(a,0,0)==CHEB_ODD)^(br(b,0,0)==CHEB_ODD)):0);}
  }
  Val_domain mult_cos_phi(const Val_domain&v)const override{return operation(v,2,Kadath::mult_cos_1d,!bi,bi);}
  Val_domain mult_sin_phi(const Val_domain&v)const override{return operation(v,2,Kadath::mult_sin_1d,!bi,bi);}
  Val_domain mult_cos_theta(const Val_domain&v)const override{return operation(v,1,Kadath::mult_cos_1d,false,ball);}
  Val_domain mult_sin_theta(const Val_domain&v)const override{return operation(v,1,Kadath::mult_sin_1d,false,ball);}
  Val_domain div_sin_theta(const Val_domain&v)const override{return operation(v,1,Kadath::div_sin_1d,false,ball);}
  // No TOTAL operator divides by cos(theta); reject instead of entering a half-space kernel.
  Val_domain div_cos_theta(const Val_domain&)const override{fail("div_cos_theta requires a full-range regularized kernel");return Val_domain(this);}
  int nbr_unknowns(const Tensor&t,int d)const override{cartesian(t,d);int n=0;for(int c=0;c<t.get_n_comp();++c)n+=layout(t(t.indices(c))(d).get_base(),0).size();return n;}
  Array<int> nbr_conditions(const Tensor&t,int d,int order,int n=-1,Array<int>**c=nullptr)const override{return counts(t,d,order,-1,n,c);}
  Array<int> nbr_conditions_boundary(const Tensor&t,int d,int bd,int n=-1,Array<int>**c=nullptr)const override{return counts(t,d,0,bd,n,c);}
  Array<int> nbr_conditions_boundary_one_side(const Tensor&t,int d,int bd,int n=-1,Array<int>**c=nullptr)const override{return counts(t,d,0,bd,n,c,true);}
  void export_tau(const Tensor&t,int d,int order,Array<double>&res,int&pos,const Array<int>&nc,int n=-1,Array<int>**c=nullptr)const override{
    for(int z=0;z<(n<0?t.get_n_comp():n);++z){auto ix=n<0?t.indices(z):*c[z];const auto&v=t(ix)(d);auto l=layout(v.get_base().is_def()?v.get_base():base(),order);for(auto e:l)res.set(pos++)=project(v,e);}}
  void boundary_export(const Tensor&t,int d,int bd,Array<double>&res,int&pos,const Array<int>&nc,int n,Array<int>**c,bool one)const{
    for(int z=0;z<(n<0?t.get_n_comp():n);++z){auto ix=n<0?t.indices(z):*c[z];const auto&v=t(ix)(d);auto l=boundary(v.get_base().is_def()?v.get_base():base(),bd,one);for(auto e:l)res.set(pos++)=bproject(v,bd,e);}}
  void export_tau_boundary(const Tensor&t,int d,int bd,Array<double>&res,int&pos,const Array<int>&nc,int n=-1,Array<int>**c=nullptr)const override{boundary_export(t,d,bd,res,pos,nc,n,c,false);}
  void export_tau_boundary_one_side(const Tensor&t,int d,int bd,Array<double>&res,int&pos,const Array<int>&nc,int n=-1,Array<int>**c=nullptr)const override{boundary_export(t,d,bd,res,pos,nc,n,c,true);}
  void affecte_tau(Tensor&t,int d,const Array<double>&x,int&pos)const override{
    cartesian(t,d);for(int c=0;c<t.get_n_comp();++c){auto ix=t.indices(c);auto&v=t.set(ix).set_domain(d);auto b=v.get_base();auto l=layout(b,0);zero(v,b);for(auto e:l)add(v,e,x(pos++));}}
  void affecte_tau_one_coef(Tensor&t,int d,int cc,int&pos)const override{
    cartesian(t,d);for(int c=0;c<t.get_n_comp();++c){auto ix=t.indices(c);auto&v=t.set(ix).set_domain(d);auto b=v.get_base();auto l=layout(b,0);zero(v,b);bool nonzero=false;for(auto e:l){if(pos==cc){add(v,e,1.);nonzero=true;}++pos;}if(!nonzero)v=0.;}}
  // Nonstandard pointwise matching is unused by BHNS's import-based TOTAL path.
  int nbr_points_boundary(int,const Base_spectral&)const override{fail("pointwise nonstandard matching must use full-space import matching");return 0;}
  void do_which_points_boundary(int,const Base_spectral&,Index**,int)const override{fail("pointwise nonstandard matching not enabled");}
  int nbr_unknowns_from_adapted()const override{
    if constexpr((ia||oa)&&!hom){int n=0;auto b=base();for(int k=0;k<nk();++k)if(kp(k))n+=angular(b,k).size();return n;}
    else return Parent::nbr_unknowns_from_adapted();
  }
  void affecte_coef(int&pos,int cc,bool&found)const override{
    if constexpr((ia||oa)&&!hom){
      const int count=nbr_unknowns_from_adapted();
      if(cc<pos||cc>=pos+count){pos+=count;found=false;
        const Term_eq* boundary_term;
        if constexpr(ia)boundary_term=this->inner_radius_term_eq;else boundary_term=this->outer_radius_term_eq;
        if(boundary_term->get_p_der_t()&&boundary_term->get_der_t()()(num_dom).check_if_zero()&&this->rad_term_eq&&this->rad_term_eq->get_p_der_t()&&this->rad_term_eq->get_der_t()()(num_dom).check_if_zero())return;
        if constexpr(ia)this->inner_radius_term_eq->set_der_zero();else this->outer_radius_term_eq->set_der_zero();this->update();return;
      }
      Val_domain v(this);zero(v,base());found=false;
      for(int k=0;k<nk();++k)if(kp(k))for(int j:angular(v.get_base(),k)){if(pos==cc){add(v,{0,j,k},1.);found=true;}++pos;}
      if constexpr(ia){if(found){Scalar s(this->sp);s.set_domain(num_dom)=v;this->inner_radius_term_eq->set_der_t(s);}else this->inner_radius_term_eq->set_der_zero();}
      if constexpr(oa){if(found){Scalar s(this->sp);s.set_domain(num_dom)=v;this->outer_radius_term_eq->set_der_t(s);}else this->outer_radius_term_eq->set_der_zero();}this->update();
    }else Parent::affecte_coef(pos,cc,found);
  }
  void xx_to_vars_from_adapted(Val_domain&v,const Array<double>&x,int&pos)const override{
    if constexpr((ia||oa)&&!hom){zero(v,base());for(int k=0;k<nk();++k)if(kp(k))for(int j:angular(v.get_base(),k))add(v,{0,j,k},-x(pos++));}
    else Parent::xx_to_vars_from_adapted(v,x,pos);
  }
  void xx_to_ders_from_adapted(const Array<double>&x,int&pos)const override{
    if constexpr((ia||oa)&&!hom){Val_domain v(this);zero(v,base());for(int k=0;k<nk();++k)if(kp(k))for(int j:angular(v.get_base(),k))add(v,{0,j,k},x(pos++));Scalar s(this->sp);s.set_domain(num_dom)=v;
      if constexpr(ia)this->inner_radius_term_eq->set_der_t(s);else this->outer_radius_term_eq->set_der_t(s);this->update();
    }else Parent::xx_to_ders_from_adapted(x,pos);
  }
  Val_domain mult_r(const Val_domain&v)const override {
    if constexpr(ia||oa){auto r=this->get_radius();r.std_r_base();auto f=v*r;f.set_base()=v.get_base();return f;}else return Parent::mult_r(v);
  }
  Val_domain div_r(const Val_domain&v)const override {
    if constexpr(ia||oa){auto r=this->get_radius();r.std_r_base();auto f=v/r;f.set_base()=v.get_base();return f;}else return Parent::div_r(v);
  }
  double integ(const Val_domain&v,int bd)const override{
    if constexpr((ia||oa)&&!hom)if((oa&&bd==OUTER_BC)||(ia&&bd==INNER_BC))fail("curved NS surface area integral needs its surface Jacobian; TOTAL uses the fixed outer sphere");
    if constexpr(bi){fail("bispherical surface integral not used by TOTAL");return 0.;}
    else return angular_integral(this->mult_r(this->mult_r(v)),bd);
  }
  Term_eq integ_term_eq(const Term_eq&t,int bd)const override {
    if constexpr((ia||oa)&&!hom)if((oa&&bd==OUTER_BC)||(ia&&bd==INNER_BC))fail("curved NS surface area derivative is not used by TOTAL");
    if constexpr(ia||oa){
      auto f=this->mult_r_term_eq(this->mult_r_term_eq(t));
      double a=angular_integral(f.get_val_t()()(num_dom),bd);
      if(f.get_p_der_t())return Term_eq(num_dom,a,angular_integral(f.get_der_t()()(num_dom),bd));return Term_eq(num_dom,a);
    }else return Domain::integ_term_eq(t,bd);
  }
  double integ_volume(const Val_domain&v)const override{
    if constexpr(bi){fail("bispherical volume integral not used by TOTAL");return 0.;}
    else{auto r=this->get_radius();r.std_r_base();auto f=this->mult_r(this->mult_r(v))*r.der_var(1);return volume_integral(f);}
  }
  Term_eq integ_volume_term_eq(const Term_eq&t)const override{
    if constexpr((ia||oa)&&!hom){auto f=this->mult_r_term_eq(this->mult_r_term_eq(t))*(*this->der_rad_term_eq);
      double a=volume_integral(f.get_val_t()()(num_dom));if(f.get_p_der_t())return Term_eq(num_dom,a,volume_integral(f.get_der_t()()(num_dom)));return Term_eq(num_dom,a);
    }else return Domain::integ_volume_term_eq(t);
  }
};
} }
