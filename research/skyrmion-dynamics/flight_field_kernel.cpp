// Stage-exact field waveform for the independently audited deterministic LLG RHS.
#include "current_kernel.cpp"

extern "C" double flight_field_integrate(int n,int nb,const int *l,const int *r,const V *axes,
                                          const double *pars,V *s,double dt,int count,
                                          double B0,double B1) {
    Solver solver(n,nb,l,r,axes,pars);
    double err=0;
    auto field = [&](double i){solver.zeeman=solver.mu*(B0+(B1-B0)*i/count);};
    for(int k=0;k<count;++k) {
        field(k);
        solver.rhs(s,solver.a.data());
        for(int i=0;i<n;++i) solver.w[i]=add(s[i],scale(solver.a[i],dt/2));
        field(k+.5);
        solver.rhs(solver.w.data(),solver.b.data());
        for(int i=0;i<n;++i) solver.w[i]=add(s[i],scale(solver.b[i],dt/2));
        solver.rhs(solver.w.data(),solver.c.data());
        for(int i=0;i<n;++i) solver.w[i]=add(s[i],scale(solver.c[i],dt));
        field(k+1);
        solver.rhs(solver.w.data(),solver.d.data());
        for(int i=0;i<n;++i) {
            V x=add(s[i],scale(add(add(solver.a[i],solver.d[i]),scale(add(solver.b[i],solver.c[i]),2)),dt/6));
            double norm=std::sqrt(dot(x,x));
            err=std::max(err,std::abs(norm-1));
            s[i]=scale(x,1/norm);
        }
    }
    return err;
}
