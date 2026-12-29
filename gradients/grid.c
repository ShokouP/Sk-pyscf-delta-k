/*
 * Scalar-energy adjoints of a moving, atom-centred GGA grid.
 * Original code for the 2026-12-29 CPU comparison, double precision.
 * Each pair is visited twice. Work storage per block is O(atoms * points).
 * The 1e-14 reciprocal cutoff is part of the reference PySCF model.
 */
#include <math.h>
#include <stddef.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif

static inline double rec(double a) { return fabs(a) > 1.e-14 ? 1./a : 0.; }
static inline double step3(double x) {return 0.5*(3.-x*x)*x;}

API void sk_cell(int n,int ng,int owner,const double *restrict atoms,
    const double *restrict pos,const double *restrict vol,const double *restrict inv,
    const double *restrict adj, double *restrict dist,double *restrict part,
    double *restrict z,double *restrict weight) {
    for(int i=0;i<n;++i){
        double *d=dist+(size_t)i*ng;
        double *p=part+(size_t)i*ng;
        for(int k=0;k<ng;k++){
            const double dx=atoms[3*i]-pos[3*k],dy=atoms[3*i+1]-pos[3*k+1],
                         dz=atoms[3*i+2]-pos[3*k+2];
            d[k]=sqrt(dx*dx+dy*dy+dz*dz);
            p[k]=1.;
        }
        for(int j=0;j<i;++j) {
            const double ir=inv[i*n+j], a=adj[i*n+j];
            const double *e=dist+(size_t)j*ng;
            double *q=part+(size_t)j*ng;
            for(int k=0;k<ng;++k) {
                const double u=(d[k]-e[k])*ir;
                const double b=step3(step3(step3(u+a*(1.-u*u))));
                p[k]*=.5*(1.-b);
                q[k]*=.5*(1.+b);
            }
        }
    }
    for(int k=0;k<ng;++k)z[k]=0.;
    for(int i=0;i<n;++i)for(int k=0;k<ng;++k)
        z[k]+=part[(size_t)i*ng+k];
    for(int k=0;k<ng;++k) {
        z[k]=rec(z[k]);
        weight[k]=part[(size_t)owner*ng+k]*z[k]*vol[k];
    }
}

/* ew = integrated energy per node, including its moving partition fraction.
 * The derivative of each point-atom distance is transferred with opposite
 * signs to that atom and to the owner of the point. Internuclear distance
 * adjoints are reduced to one scalar per pair and never materialized. */
API void sk_back(int n,int ng,int owner,const double *restrict atoms,
    const double *restrict pos,const double *restrict ew,const double *restrict inv,
    const double *restrict adj, const double *restrict dist,const double *restrict part,
    const double *restrict z,double *restrict rad,double *restrict grad) {
    for(int i=0;i<n;++i) {
        const double *d=dist+(size_t)i*ng;
        double *r=rad+(size_t)i*ng;
        for(int k=0;k<ng;++k)r[k]=0.;
        for(int j=0;j<i;++j){
            const double ir=inv[i*n+j], a=adj[i*n+j];
            const double *e=dist+(size_t)j*ng;
            double *s=rad+(size_t)j*ng;
            const double *p=part+(size_t)i*ng, *q=part+(size_t)j*ng;
            const double bi=(i==owner), bj=(j==owner);
            double dij=0.;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#endif
            for(int k=0;k<ng;++k){
                const double u=(d[k]-e[k])*ir;
                const double t0=u+a*(1.-u*u),t1=step3(t0),t2=step3(t1),t3=step3(t2);
                const double der=1.6875*(1.-2.*a*u)*(1.-t0*t0)*(1.-t1*t1)*(1.-t2*t2);
                const double di=(bi-p[k]*z[k])*rec(.5*(1.-t3));
                const double dj=(bj-q[k]*z[k])*rec(.5*(1.+t3));
                const double l=ew[k]*der*(dj-di)*ir;
                r[k]+=l;
                s[k]-=l;
                dij-=u*l;
            }
            for(int h=0;h<3;++h){
                const double force=dij*(atoms[3*i+h]-atoms[3*j+h])*ir;
                grad[3*i+h]+=force;
                grad[3*j+h]-=force;
            }
        }
    }
    for(int i=0;i<n;++i)if(i!=owner){
        const double *d=dist+(size_t)i*ng;
        const double *r=rad+(size_t)i*ng;
        double x=0.,y=0.,z0=0.;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#endif
        for(int k=0;k<ng;++k){
            const double a=r[k]*rec(d[k]);
            x+=a*(atoms[3*i]-pos[3*k]);
            y+=a*(atoms[3*i+1]-pos[3*k+1]);
            z0+=a*(atoms[3*i+2]-pos[3*k+2]);
        }
        grad[3*i]+=x;grad[3*i+1]+=y;grad[3*i+2]+=z0;
        grad[3*owner]-=x;grad[3*owner+1]-=y;grad[3*owner+2]-=z0;
    }
}

/* AO is contiguous as (derivative, AO, node). The density is spin summed.
 * left = phi D, right = [w v_rho phi + sum_i w v_i d_i phi] D.
 * Only three scalars per AO are retained, with no derivative AO-pair table. */
API void sk_pull(int n,int ng,const double *restrict ao,const double *restrict left,
       const double *restrict right,const double *restrict wv,double *restrict out){
    const size_t jump=(size_t)n*ng;
    for(int i=0;i<n;i++){
        const double *restrict a=ao+(size_t)i*ng;
        const double *l=left+(size_t)i*ng,*r=right+(size_t)i*ng;
        double x=0.,y=0.,z=0.;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#endif
        for(int k=0;k<ng;k++) {
            const double gx=l[k]*wv[ng+k],gy=l[k]*wv[2*ng+k],gz=l[k]*wv[3*ng+k];
            x+=r[k]*a[jump+k]+gx*a[4*jump+k]+gy*a[5*jump+k]+gz*a[6*jump+k];
            y+=r[k]*a[2*jump+k]+gx*a[5*jump+k]+gy*a[7*jump+k]+gz*a[8*jump+k];
            z+=r[k]*a[3*jump+k]+gx*a[6*jump+k]+gy*a[8*jump+k]+gz*a[9*jump+k];
        }
        out[3*i]=2.*x;out[3*i+1]=2.*y;out[3*i+2]=2.*z;
    }
}
