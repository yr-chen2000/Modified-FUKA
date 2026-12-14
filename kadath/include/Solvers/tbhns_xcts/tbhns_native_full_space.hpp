#pragma once
#include "tbhns_native_full_domain.hpp"
#include "utilities.hpp"
#include <cstring>
namespace Kadath::tbhns_native {
struct Description {double dist;std::vector<double> ns,bh,out;int n,ni;};
class FullSpace : public Space_bhns {
public:
  static constexpr char file_magic[] = "TiltedBHNSFullGrid-v1";
private:
  Description desc_;
  static Description read_description(FILE* f) {
    char header[32]{};
    if (std::fread(header, 1, sizeof(header), f) != sizeof(header) ||
        std::memcmp(header, file_magic, sizeof(file_magic)) != 0)
      throw std::runtime_error("Expected a test4 full-grid spectral file");
    Description p{};
    if (fread_be(&p.dist, sizeof(double), 1, f) != 1 || fread_be(&p.n, sizeof(int), 1, f) != 1 ||
        fread_be(&p.ni, sizeof(int), 1, f) != 1 || p.n < 5 || p.n % 2 == 0 || p.ni < 0)
      throw std::runtime_error("Invalid full-grid resolution or shell count");
    for (auto* radii : {&p.ns, &p.bh, &p.out}) {
      int count = 0;
      if (fread_be(&count, sizeof(int), 1, f) != 1 || count < 1 || count > 100)
        throw std::runtime_error("Invalid full-grid radius count");
      radii->resize(count);
      if (fread_be(radii->data(), sizeof(double), count, f) != count)
        throw std::runtime_error("Truncated full-grid radii");
      double previous = 0.;
      for (double r : *radii) {
        if (!std::isfinite(r) || r <= previous) throw std::runtime_error("Invalid full-grid radii");
        previous = r;
      }
    }
    if (p.ns.size() < 3 || static_cast<size_t>(p.ni) > p.ns.size() - 3 || p.bh.size() < 3 ||
        !std::isfinite(p.dist) || p.dist <= p.ns.back() + p.bh.back())
      throw std::runtime_error("Inconsistent BHNS grid geometry");
    return p;
  }
  FullSpace(const Description&p):FullSpace(p.dist,p.ns,p.bh,p.out,p.n,p.ni){}
public:
  const Description& description()const{return desc_;}
  ~FullSpace() override {
    // Adapted Term_eq tensors contain Val_domain objects for EVERY domain.
    // Destroy these while all domain addresses are still valid, before the
    // base Space destructor starts deleting domains one by one.
    for(int d=0;d<nbr_domains;++d)DomainAccess::clear(*domains[d]);
  }
  explicit FullSpace(FILE*f):FullSpace(read_description(f)) {
    for(int d:{ADAPTEDNS,ADAPTEDNS+1,ADAPTEDBH,ADAPTEDBH+1}){
      Val_domain v(domains[d],f);
      project_polar_nyquist(v);
      if(d==ADAPTEDNS||d==ADAPTEDBH)dynamic_cast<Domain_shell_outer_adapted*>(domains[d])->set_mapping(v);
      else dynamic_cast<Domain_shell_inner_adapted*>(domains[d])->set_mapping(v);
    }
  }
  void save(FILE*f)const override {
    char magic[32]{};std::strcpy(magic,file_magic);fwrite(magic,1,32,f);
    fwrite_be(&desc_.dist,sizeof(double),1,f);fwrite_be(&desc_.n,sizeof(int),1,f);fwrite_be(&desc_.ni,sizeof(int),1,f);
    for(const auto*v:{&desc_.ns,&desc_.bh,&desc_.out}){int n=v->size();fwrite_be(&n,sizeof(int),1,f);fwrite_be(v->data(),sizeof(double),n,f);}
    for(int d:{ADAPTEDNS,ADAPTEDNS+1,ADAPTEDBH,ADAPTEDBH+1}) {
      if(d==ADAPTEDNS||d==ADAPTEDBH)dynamic_cast<const Domain_shell_outer_adapted*>(domains[d])->get_outer_radius().save(f);
      else dynamic_cast<const Domain_shell_inner_adapted*>(domains[d])->get_inner_radius().save(f);
    }
  }

  FullSpace(double dist,const std::vector<double>&ns,const std::vector<double>&bh,const std::vector<double>&out,int n,int ni):Space_bhns(CHEB_TYPE,dist,ns,bh,out,std::max(n,5),ni),desc_{dist,ns,bh,out,n,ni}{
    if(n<5||n%2==0)throw std::runtime_error("Native full-space Chebyshev resolution must be odd and >=5");
    Point c1(domains[NS]->get_center()),c2(domains[BH]->get_center());
    const double a=std::sqrt(c1(1)*c1(1)-ns.back()*ns.back());
    const double em=-asinh(a/ns.back()),ep=asinh(a/bh.back()),rext=out[0];
    const double ec=log((1+rext/a)/(rext/a-1)),elim=ec/2.;
    // chi on the outer coordinate sphere, from r^2 = a^2(cosh eta+cos chi)/(cosh eta-cos chi).
    const double clim=acos((rext*rext-a*a)/(rext*rext+a*a)*cosh(elim));
    Dim_array r(3);r.set(0)=r.set(1)=n;r.set(2)=n-1;
    Dim_array rb(3);rb.set(0)=rb.set(1)=rb.set(2)=n;
    // The parent constructor has already built cross-domain mapping caches.
    // Clear all of them before deleting even the first parent domain.
    for(int d=0;d<nbr_domains;++d)DomainAccess::clear(*domains[d]);
    auto put=[&](int d,Domain*p){delete domains[d];domains[d]=p;};
    put(NS,new FullDomain<Domain_nucleus>(n,NS,CHEB_TYPE,ns[0],c1,r));
    for(int i=0;i<ni;++i)put(NS+1+i,new FullDomain<Domain_shell>(n,NS+1+i,CHEB_TYPE,ns[i],ns[i+1],c1,r));
    put(ADAPTEDNS,new FullDomain<Domain_shell_outer_adapted>(n,*this,ADAPTEDNS,CHEB_TYPE,ns[ni],ns[ni+1],c1,r));
    put(ADAPTEDNS+1,new FullDomain<Domain_shell_inner_adapted>(n,*this,ADAPTEDNS+1,CHEB_TYPE,ns[ni+1],ns[ni+2],c1,r));
    for(int i=0;i<n_shells1;++i)put(ADAPTEDNS+2+i,new FullDomain<Domain_shell>(n,ADAPTEDNS+2+i,CHEB_TYPE,ns[ni+2+i],ns[ni+3+i],c1,r));
    put(BH,new FullDomain<Domain_nucleus>(n,BH,CHEB_TYPE,bh[0],c2,r));
    put(ADAPTEDBH,new FullDomain<Domain_shell_outer_homothetic>(n,*this,ADAPTEDBH,CHEB_TYPE,bh[0],bh[1],c2,r));
    put(ADAPTEDBH+1,new FullDomain<Domain_shell_inner_homothetic>(n,*this,ADAPTEDBH+1,CHEB_TYPE,bh[1],bh[2],c2,r));
    for(int i=0;i<n_shells2;++i)put(BH+3+i,new FullDomain<Domain_shell>(n,BH+3+i,CHEB_TYPE,bh[i+2],bh[i+3],c2,r));
    put(OUTER,new FullDomain<Domain_bispheric_chi_first>(n,OUTER,CHEB_TYPE,a,em,rext,clim,rb));
    put(OUTER+1,new FullDomain<Domain_bispheric_rect>(n,OUTER+1,CHEB_TYPE,a,rext,em,-elim,clim,rb));
    put(OUTER+2,new FullDomain<Domain_bispheric_eta_first>(n,OUTER+2,CHEB_TYPE,a,rext,-elim,elim,rb));
    put(OUTER+3,new FullDomain<Domain_bispheric_rect>(n,OUTER+3,CHEB_TYPE,a,rext,ep,elim,clim,rb));
    put(OUTER+4,new FullDomain<Domain_bispheric_chi_first>(n,OUTER+4,CHEB_TYPE,a,ep,rext,clim,rb));
    Point origin(3);
    for(int i=0;i<n_shells_outer;++i)put(OUTER+5+i,new FullDomain<Domain_shell>(n,OUTER+5+i,CHEB_TYPE,out[i],out[i+1],origin,r));
    put(nbr_domains-1,new FullDomain<Domain_compact>(n,nbr_domains-1,CHEB_TYPE,out.back(),origin,r));
    for(int d:{ADAPTEDNS,ADAPTEDNS+1,ADAPTEDBH,ADAPTEDBH+1})domains[d]->vars_to_terms();
  }
};
}
