// Deterministic LLG+SOT on the audited directed triangular bonds.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
using V = std::array<double,3>;
static_assert(sizeof(V)==3*sizeof(double));
inline V add(V a,V b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
inline V scale(V a,double x) { return {a[0]*x,a[1]*x,a[2]*x}; }
inline V cross(V a,V b) { return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}; }
inline double dot(V a,V b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }

struct Solver {
    int n,nb;
    const int *left,*right;
    const V *axes;
    double exchange,dmi,anis,zeeman,mu,gamma,alpha,dl;
    V p;
    std::vector<V> g,w,a,b,c,d;

    Solver(int n,int nb,const int *l,const int *r,const V *axes,const double *pars)
        : n(n),nb(nb),left(l),right(r),axes(axes),exchange(pars[0]),dmi(pars[1]),
          anis(pars[2]),zeeman(pars[3]),mu(pars[4]),gamma(pars[5]),alpha(pars[6]),
          dl(pars[7]),p{pars[8],pars[9],pars[10]},g(n),w(n),a(n),b(n),c(n),d(n) {}
    void rhs(const V *s,V *out) {
        for(int i=0;i<n;++i) g[i]={0,0,-2*anis*s[i][2]-zeeman};
        for(int k=0;k<nb;++k) {
            int i=left[k],j=right[k];
            V axis=axes[k];
            g[i]=add(g[i],add(scale(s[j],-exchange),scale(cross(axis,s[j]),dmi)));
            g[j]=add(g[j],add(scale(s[i],-exchange),scale(cross(axis,s[i]),-dmi)));
        }
        double gg=gamma/(1+alpha*alpha);
        for(int i=0;i<n;++i) {
            V f=add(scale(cross(s[i],g[i]),1/mu),scale(cross(s[i],cross(p,s[i])),dl));
            out[i]=scale(add(f,scale(cross(s[i],f),alpha)),gg);
        }
    }
    double integrate(V *s,double dt,int count) {
        double err=0;
        for(int k=0;k<count;++k) {
            rhs(s,a.data());
            for(int i=0;i<n;++i) w[i]=add(s[i],scale(a[i],dt/2));
            rhs(w.data(),b.data());
            for(int i=0;i<n;++i) w[i]=add(s[i],scale(b[i],dt/2));
            rhs(w.data(),c.data());
            for(int i=0;i<n;++i) w[i]=add(s[i],scale(c[i],dt));
            rhs(w.data(),d.data());
            for(int i=0;i<n;++i) {
                V x=add(s[i],scale(add(add(a[i],d[i]),scale(add(b[i],c[i]),2)),dt/6));
                double norm=std::sqrt(dot(x,x));
                err=std::max(err,std::abs(norm-1));
                s[i]=scale(x,1/norm);
            }
        }
        return err;
    }
};
}

extern "C" void current_rhs(int n,int nb,const int *l,const int *r,const V *axes,
                             const double *pars,const V *s,V *out) {
    Solver solver(n,nb,l,r,axes,pars);
    solver.rhs(s,out);
}
extern "C" double current_integrate(int n,int nb,const int *l,const int *r,const V *axes,
                                     const double *pars,V *s,double dt,int count) {
    Solver solver(n,nb,l,r,axes,pars);
    return solver.integrate(s,dt,count);
}
