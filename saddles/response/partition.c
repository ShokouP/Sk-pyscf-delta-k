/* SPDX-License-Identifier: MIT OR CC-BY-4.0
 * Moving atom-centered Becke weights, gradient and energy-weighted Hessian.
 * One owner per call. Directed contributions in hess are symmetrized at exit.
 */
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#define SK_API __declspec(dllexport)
#else
#define SK_API
#endif

typedef struct {
    double r, ir, unit[3];
} PointAtom;

typedef struct {
    double u, df, ddf, gi[3], gj[3];
} Pair;

/* For i>j, u=(r_i-r_j)/R_ij. Work with the smaller endpoint polynomial.
 * f_i=(1-step3^3(u+a(1-u^2)))/2, f_j=1-f_i. Derivatives are wrt u. */
static inline void switching(double u, double a, double *fi, double *fj, Pair *p)
{
    const double left = 0.5*(1.0-u)*(1.0-a*(1.0+u));
    const double right = 0.5*(1.0+u)*(1.0+a*(1.0-u));
    const int use_left = left <= right;
    const double sign = use_left ? 1.0 : -1.0;
    double t = use_left ? left : right;
    double dt = sign*(a*u-0.5), ddt = sign*a;
    for (int k=0; k<3; ++k) {
        const double s = 6.0*t*(1.0-t);
        ddt = s*ddt + 6.0*(1.0-2.0*t)*dt*dt;
        dt *= s;
        t = t*t*(3.0-2.0*t);
    }
    *fi = use_left ? t : 1.0-t;
    *fj = use_left ? 1.0-t : t;
    p->u = u;
    p->df = sign*dt;
    p->ddf = sign*ddt;
}

/* Deposit the directed cross term grad(f_j) grad(prefix)^T on one
 * contiguous part of the preceding support, then scale that prefix gradient. */
static inline void advance(size_t len, size_t d, double *restrict g,
                           double *restrict hi, double *restrict hj,
                           double f, double a, const double gi[3], const double gj[3])
{
    if (a == 0.0) {
        if (f != 1.0) {
            for (size_t k=0; k<len; ++k) g[k] *= f;
        }
        return;
    }
    const double ix=a*gi[0], iy=a*gi[1], iz=a*gi[2];
    const double jx=a*gj[0], jy=a*gj[1], jz=a*gj[2];
    for (size_t k=0; k<len; ++k) {
        const double v = g[k];
        hi[k] += ix*v;
        hi[d+k] += iy*v;
        hi[2*d+k] += iz*v;
        hj[k] += jx*v;
        hj[d+k] += jy*v;
        hj[2*d+k] += jz*v;
        g[k] = f*v;
    }
}

/* Add one pair's second derivative at fixed grid position.
 * Diagonal blocks have half weight. Store the full mixed block only once. */
static inline void curvature(size_t d, size_t i, size_t j, const double *atoms,
                             const PointAtom *r, const Pair *p, double ir,
                             double scale, double *h)
{
    if (scale == 0.0 || (p->df == 0.0 && p->ddf == 0.0)) return;
    const double f1 = scale*p->df*ir, f2 = scale*p->ddf;
    const double *gi=p->gi, *gj=p->gj;
    const double *ei=r[i].unit, *ej=r[j].unit;
    const size_t ii=3*i, jj=3*j;
    double n[3];
    for (size_t k=0; k<3; ++k) n[k] = (atoms[ii+k]-atoms[jj+k])*ir;
    for (size_t a=0; a<3; ++a) {
        double *hi = h+(ii+a)*d;
        double *hj = h+(jj+a)*d;
        for (size_t b=0; b<3; ++b) {
            const double id = (double)(a==b);
            const double mid = p->u*ir*(id-n[a]*n[b]);
            const double uii = r[i].ir*(id-ei[a]*ei[b])-mid-n[a]*gi[b]-gi[a]*n[b];
            const double ujj = -r[j].ir*(id-ej[a]*ej[b])-mid+n[a]*gj[b]+gj[a]*n[b];
            const double uij = mid-n[a]*gj[b]+gi[a]*n[b];
            hi[ii+b] += 0.5*(f1*uii+f2*gi[a]*gi[b]);
            hj[jj+b] += 0.5*(f1*ujj+f2*gj[a]*gj[b]);
            hi[jj+b] += f1*uij+f2*gi[a]*gj[b];
        }
    }
}

/* Restore the moving-owner rows by the translation sum rules. */
static int finish(size_t d, size_t o, double *h)
{
    for (size_t i=0; i<d; ++i) {
        if (i/3 == o) continue;
        for (size_t j=0; j<=i; ++j) {
            if (j/3 == o) continue;
            const double x = h[i*d+j]+h[j*d+i];
            if (!isfinite(x)) return 4;
            h[i*d+j]=x;
            h[j*d+i]=x;
        }
    }
    for (size_t i=0; i<d; ++i) {
        if (i/3 == o) continue;
        for (size_t b=0; b<3; ++b) {
            double x = 0.0;
            for (size_t j=b; j<d; j+=3) if (j/3 != o) x -= h[i*d+j];
            if (!isfinite(x)) return 4;
            h[i*d+3*o+b]=x;
            h[(3*o+b)*d+i]=x;
        }
    }
    for (size_t a=0; a<3; ++a) {
        for (size_t b=0; b<=a; ++b) {
            double x = 0.0;
            for (size_t j=b; j<d; j+=3) if (j/3 != o) x -= h[(3*o+a)*d+j];
            if (!isfinite(x)) return 4;
            h[(3*o+a)*d+3*o+b]=x;
            h[(3*o+b)*d+3*o+a]=x;
        }
    }
    return 0;
}

SK_API int sk_partition(int n, int ng, int owner,
                        const double *atoms, const double *pos, const double *vol,
                        const double *inv, const double *adj, const double *eps,
                        double *weight, double *dw, double *hess)
{
    if (n<1 || ng<0 || owner<0 || owner>=n || !hess) return 1;
    const size_t m=(size_t)n, g=(size_t)ng, o=(size_t)owner;
    if (m > SIZE_MAX/3) return 1;
    const size_t d=3*m;
    if (m > SIZE_MAX/sizeof(Pair)/m || d > SIZE_MAX/sizeof(double)/d ||
        g > SIZE_MAX/sizeof(double)/d || m > SIZE_MAX/sizeof(PointAtom)) return 1;
    if (g && (!atoms || !pos || !vol || !inv || !adj || !eps || !weight || !dw))
        return 1;
    memset(hess,0,d*d*sizeof(double));
    if (!g) return 0;
    for (size_t i=0; i<d; ++i) if (!isfinite(atoms[i])) return 3;
    for (size_t i=1; i<m; ++i) {
        for (size_t j=0; j<i; ++j) {
            const double ir=inv[i*m+j], a=adj[i*m+j];
            if (!(ir>0.0) || !isfinite(ir) || !(fabs(a)<=0.5)) return 3;
            double norm2=0.0;
            for (size_t k=0; k<3; ++k) {
                const double u=(atoms[3*i+k]-atoms[3*j+k])*ir;
                norm2 += u*u;
            }
            if (!(fabs(norm2-1.0)<=1.e-8)) return 3;
        }
    }

    int status = 0;
    PointAtom *r = malloc(m*sizeof(*r));
    Pair *pair = malloc(m*m*sizeof(*pair));
    double *f = malloc(m*m*sizeof(*f));
    double *omit = malloc(m*m*sizeof(*omit));
    double *prod = malloc(m*sizeof(*prod));
    double *tail = malloc(m*sizeof(*tail));
    double *gp = malloc(d*sizeof(*gp));
    double *dz = malloc(d*sizeof(*dz));
    double *dp = malloc(d*sizeof(*dp));
    if (!r || !pair || !f || !omit || !prod || !tail || !gp || !dz || !dp) {
        status=2;
        goto done;
    }

    for (size_t k=0; k<g; ++k) {
        if (!isfinite(vol[k]) || !isfinite(eps[k]) || !isfinite(pos[3*k]) ||
            !isfinite(pos[3*k+1]) || !isfinite(pos[3*k+2])) {
            status=3;
            goto done;
        }
        size_t coincident=m;
        for (size_t i=0; i<m; ++i) {
            const double x=atoms[3*i]-pos[3*k], y=atoms[3*i+1]-pos[3*k+1],
                         z=atoms[3*i+2]-pos[3*k+2];
            if (x==0.0 && y==0.0 && z==0.0) {
                coincident=i;
                break;
            }
            const double dist=sqrt(x*x+y*y+z*z);
            if (!(dist>0.0) || !isfinite(dist)) {
                status=4;
                goto done;
            }
            r[i].r=dist;
            r[i].ir=1.0/dist;
            r[i].unit[0]=x*r[i].ir;
            r[i].unit[1]=y*r[i].ir;
            r[i].unit[2]=z*r[i].ir;
            prod[i]=1.0;
        }
        if (coincident!=m) {
            /* The switch of every competing atom vanishes through order two. */
            weight[k]=(coincident==o) ? vol[k] : 0.0;
            for (size_t i=0; i<d; ++i) dw[i*g+k]=0.0;
            continue;
        }

        for (size_t i=1; i<m; ++i) {
            for (size_t j=0; j<i; ++j) {
                const size_t ij=i*m+j, ji=j*m+i;
                Pair *p=pair+ij;
                const double ir=inv[ij];
                double u=(r[i].r-r[j].r)*ir;
                if (u>1.0) u=1.0;
                if (u< -1.0) u= -1.0;
                switching(u,adj[ij],f+ij,f+ji,p);
                prod[i] *= f[ij];
                prod[j] *= f[ji];
                for (size_t a=0; a<3; ++a) {
                    const double un=u*(atoms[3*i+a]-atoms[3*j+a])*ir;
                    p->gi[a]=(r[i].unit[a]-un)*ir;
                    p->gj[a]=(un-r[j].unit[a])*ir;
                }
            }
        }
        double other=0.0;
        for (size_t i=0; i<m; ++i) if (i!=o) other+=prod[i];
        const double sum=prod[o]+other;
        if (!(sum>0.0) || !isfinite(sum)) {
            status=4;
            goto done;
        }
        const double iz=1.0/sum, prob=prod[o]*iz, energy=vol[k]*eps[k];
        weight[k]=vol[k]*prob;
        if (!isfinite(iz) || !isfinite(weight[k]) || !isfinite(energy)) {
            status=4;
            goto done;
        }
        memset(dz,0,d*sizeof(*dz));
        memset(dp,0,d*sizeof(*dp));

        for (size_t i=0; i<m; ++i) {
            /* alpha_i = d(prob)/d(prod_i). Form 1-prob without cancellation. */
            const double alpha=(i==o ? other*iz : -prob)*iz;
            const double ealpha=energy*alpha;
            double suffix=1.0;
            for (size_t j=m; j-- > 0;) {
                if (j==i) continue;
                tail[j]=suffix;
                suffix *= f[i*m+j];
            }
            memset(gp,0,d*sizeof(*gp));
            double prefix=1.0;
            for (size_t j=0; j<m; ++j) {
                if (i==j) continue;
                const int high=(i>j);
                const Pair *p=pair+(high ? i*m+j : j*m+i);
                const double *gi=high ? p->gi : p->gj;
                const double *gj=high ? p->gj : p->gi;
                const double df=high ? p->df : -p->df;
                const double factor=f[i*m+j];
                omit[i*m+j]=alpha*prefix*tail[j];
                const double a=ealpha*tail[j]*df;
                double *hi=hess+(3*i)*d;
                double *hj=hess+(3*j)*d;
                /* The prefix is supported on atoms below j, plus i if i>j. */
                advance(3*j,d,gp,hi,hj,factor,a,gi,gj);
                if (high) advance(3,d,gp+3*i,hi+3*i,hj+3*i,factor,a,gi,gj);
                const double q=prefix*df;
                for (size_t t=0; t<3; ++t) {
                    gp[3*i+t] += q*gi[t];
                    gp[3*j+t] = q*gj[t];
                }
                prefix *= factor;
            }
            for (size_t t=0; t<d; ++t) {
                dz[t] += gp[t];
                dp[t] += alpha*gp[t];
            }
        }

        double owner_row[3]={0.0,0.0,0.0};
        for (size_t a=0; a<d; ++a) {
            if (a/3==o) continue;
            const double val=vol[k]*dp[a];
            dw[a*g+k]=val;
            owner_row[a%3] -= val;
            const double scale= -energy*iz*dp[a];
            double *row=hess+a*d;
            for (size_t b=0; b<d; ++b) row[b] += scale*dz[b];
        }
        for (size_t a=0; a<3; ++a) {
            if (!isfinite(owner_row[a])) {
                status=4;
                goto done;
            }
            dw[(3*o+a)*g+k]=owner_row[a];
        }
        for (size_t i=1; i<m; ++i) {
            for (size_t j=0; j<i; ++j) {
                const size_t ij=i*m+j;
                const double a=energy*(omit[ij]-omit[j*m+i]);
                curvature(d,i,j,atoms,r,pair+ij,inv[ij],a,hess);
            }
        }
    }
    status=finish(d,o,hess);

done:
    free(dp);
    free(dz);
    free(gp);
    free(tail);
    free(prod);
    free(omit);
    free(f);
    free(pair);
    free(r);
    return status;
}
