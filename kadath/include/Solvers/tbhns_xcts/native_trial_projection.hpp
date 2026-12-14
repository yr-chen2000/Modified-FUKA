#pragma once
// Linear, weighted projection onto the native scalar/Cartesian trial space.
// Weighted orthogonal projection onto the *existing* native scalar/Cartesian
// trial space (FullDomain::layout/astencil/rstencil, order=0).
#include <vector>
#include <cmath>
#include <stdexcept>
namespace native_trial {
enum class Geometry { shell, nucleus, bispheric_axis0, bispheric_axis1 };
inline void project(std::vector<double>&a,int nr,int nt,int nk,Geometry geom) {
  if(nr<5||nt<5||nk<6||a.size()!=size_t(nr)*nt*nk)throw std::invalid_argument("Invalid native coefficient shape");
  auto at=[&](int i,int j,int k)->double&{return a[(size_t(i)*nt+j)*nk+k];};
  for(int i=0;i<nr;++i)for(int j=0;j<nt;++j)at(i,j,1)=at(i,j,nk-1)=0.;
  const bool bi=geom==Geometry::bispheric_axis0||geom==Geometry::bispheric_axis1;
  const bool axis0=geom==Geometry::bispheric_axis0;
  if(bi) {
    const int nc=axis0?nr:nt,no=axis0?nt:nr;
    for(int k=0;k<nk;++k)if(k!=1&&k!=nk-1)for(int o=0;o<no;++o) {
      auto v=[&](int q)->double&{return axis0?at(q,o,k):at(o,q,k);};
      if((k/2)%2) v(nc-1)=0.;
      else if(k/2>0) {
        double g=0.,denom=0.;
        for(int q=0;q<nc;++q){double u=q%2?-1.:1.,iw=q==0?1.:2.;g+=u*v(q);denom+=iw;}
        for(int q=0;q<nc;++q)v(q)-=(q==0?1.:2.)*(q%2?-1.:1.)*g/denom;
      }
    }
    return;
  }
  for(int k=0;k<nk;++k)if(k!=1&&k!=nk-1) {
    const int m=k/2;const bool sine=m%2;
    for(int i=0;i<nr;++i){at(i,nt-1,k)=0.;if(sine)at(i,0,k)=0.;}
    if(geom==Geometry::nucleus)for(int j=0;j<nt-1;++j) {
      const bool odd=j%2;
      if(odd)at(nr-1,j,k)=0.;
      // For m>=2 every independent angular entry has the stricter radial
      // constraint; the angular anchors inherit it too. This makes the radial
      // and polar projections commute within each parity sector.
      const bool strict=m>=2||(odd?j>1:j>0);
      if(!strict)continue;
      const int count=nr-(odd?1:0);double g=0.,denom=0.;
      for(int i=0;i<count;++i){double u=(i%2?-1.:1.)*(odd?2*i+1.:1.);double iw=odd?1.:(i==0?1.:2.);g+=u*at(i,j,k);denom+=iw*u*u;}
      for(int i=0;i<count;++i){double u=(i%2?-1.:1.)*(odd?2*i+1.:1.);double iw=odd?1.:(i==0?1.:2.);at(i,j,k)-=iw*u*g/denom;}
    }
    if(m<2)continue;
    for(int i=0;i<nr;++i)for(int parity=0;parity<2;++parity) {
      const int first=sine?(parity?1:2):parity;double g=0.,denom=0.;
      for(int j=first;j<nt-1;j+=2){double u=sine?j:1.;double iw=sine?1.:(j==0?1.:2.);g+=u*at(i,j,k);denom+=iw*u*u;}
      for(int j=first;j<nt-1;j+=2){double u=sine?j:1.;double iw=sine?1.:(j==0?1.:2.);at(i,j,k)-=iw*u*g/denom;}
    }
  }
}
}
