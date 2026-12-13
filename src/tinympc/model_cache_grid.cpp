#include "model_cache_grid.hpp"
#include <cmath>
#include <limits>

namespace {
bool grid_finite(tinytype v) { return std::isfinite(v); }
bool shape(const tinyMatrix &m, int r, int c) { return m.rows()==r && m.cols()==c; }
bool vshape(const tinyVector &v, int n) { return v.size()==n; }
}

int tiny_model_cache_grid_apply(TinySolver *s, const TinyModelCacheGrid *g,
                               tinytype mass, tinytype *pf, size_t scratch_length) {
    if (!s || !g || !s->work || !s->cache || !s->settings)
        return TINY_MODEL_GRID_INVALID_ARGUMENT;
    if (!grid_finite(mass)) return TINY_MODEL_GRID_NONFINITE;
    if (g->nx<=0 || g->nu<=0 || g->anchor_count<2 ||
        !grid_finite(g->mass_min) || !grid_finite(g->mass_step) || !grid_finite(g->rho) ||
        g->mass_min<=0 || g->mass_step<=0 || g->rho<=0 ||
        !g->A_rowmajor || !g->B_fixed_rowmajor || !g->B_scale_rowmajor ||
        !g->Q_work || !g->R_work || !g->f || !g->values || !g->derivatives)
        return TINY_MODEL_GRID_INVALID_BANK;
    const size_t nx=g->nx, nu=g->nu;
    // Bounds also prevent size arithmetic overflow for malformed descriptors.
    if (nx>1024 || nu>1024) return TINY_MODEL_GRID_INVALID_BANK;
    const size_t nk=nu*nx, np=nx*nx, ns=nu*nu, stride=nk+np+ns;
    if (stride>std::numeric_limits<size_t>::max()/size_t(g->anchor_count) ||
        g->scalar_count != stride*size_t(g->anchor_count)) return TINY_MODEL_GRID_INVALID_BANK;
    const tinytype upper=g->mass_min+g->mass_step*tinytype(g->anchor_count-1);
    if (!grid_finite(upper)) return TINY_MODEL_GRID_INVALID_BANK;
    if (mass<g->mass_min || mass>upper) return TINY_MODEL_GRID_OUT_OF_RANGE;
    if (s->settings->adaptive_rho) return TINY_MODEL_GRID_ADAPTIVE_RHO;
    TinyWorkspace &w=*s->work; TinyCache &c=*s->cache;
    if (w.nx!=g->nx || w.nu!=g->nu || c.rho!=g->rho)
        return TINY_MODEL_GRID_MODEL_MISMATCH;
    if (!shape(w.Adyn,g->nx,g->nx) || !shape(w.Bdyn,g->nx,g->nu) ||
        !vshape(w.Q,g->nx) || !vshape(w.R,g->nu) || !vshape(w.fdyn,g->nx) ||
        !shape(c.Kinf,g->nu,g->nx) || !shape(c.Pinf,g->nx,g->nx) ||
        !shape(c.Quu_inv,g->nu,g->nu) || !shape(c.AmBKt,g->nx,g->nx) ||
        !shape(c.C1,g->nu,g->nu) || !shape(c.C2,g->nx,g->nx) ||
        !vshape(c.APf,g->nx) || !vshape(c.BPf,g->nu)) return TINY_MODEL_GRID_INVALID_STORAGE;
    bool affine=false;
    for (int i=0;i<g->nx;++i) {
        if (!grid_finite(g->Q_work[i]) || !grid_finite(g->f[i]) ||
            w.Q(i)!=g->Q_work[i] || w.fdyn(i)!=g->f[i]) return TINY_MODEL_GRID_MODEL_MISMATCH;
        affine=affine || g->f[i]!=0;
        for(int j=0;j<g->nx;++j)
            if (!grid_finite(g->A_rowmajor[i*nx+j]) || w.Adyn(i,j)!=g->A_rowmajor[i*nx+j])
                return TINY_MODEL_GRID_MODEL_MISMATCH;
    }
    for (int i=0;i<g->nu;++i)
        if (!grid_finite(g->R_work[i]) || w.R(i)!=g->R_work[i]) return TINY_MODEL_GRID_MODEL_MISMATCH;
    if (affine && (!pf || scratch_length<nx)) return TINY_MODEL_GRID_INVALID_STORAGE;
    const tinytype invmass=tinytype(1)/mass;
    for(size_t i=0;i<nk;++i)
        if (!grid_finite(g->B_fixed_rowmajor[i]) || !grid_finite(g->B_scale_rowmajor[i]) ||
            !grid_finite(g->B_fixed_rowmajor[i]+g->B_scale_rowmajor[i]*invmass)) return TINY_MODEL_GRID_NONFINITE;
    size_t anchor=size_t(std::floor((mass-g->mass_min)/g->mass_step+tinytype(.5)));
    if(anchor>=size_t(g->anchor_count)) anchor=size_t(g->anchor_count-1);
    const tinytype delta=mass-(g->mass_min+g->mass_step*tinytype(anchor));
    const tinytype *v=g->values+anchor*stride, *d=g->derivatives+anchor*stride;
    for(size_t i=0;i<stride;++i)
        if(!grid_finite(v[i]) || !grid_finite(d[i]) || !grid_finite(v[i]+delta*d[i])) return TINY_MODEL_GRID_NONFINITE;
    // Validation complete. Scalar assignments preserve allocated Eigen storage.
    for(int i=0;i<g->nx;++i) for(int j=0;j<g->nu;++j)
        w.Bdyn(i,j)=g->B_fixed_rowmajor[i*nu+j]+g->B_scale_rowmajor[i*nu+j]*invmass;
    for(int i=0;i<g->nu;++i) for(int j=0;j<g->nx;++j) {
        size_t k=i*nx+j;c.Kinf(i,j)=v[k]+delta*d[k];
    }
    for(int i=0;i<g->nx;++i) for(int j=0;j<g->nx;++j) {
        size_t k=nk+i*nx+j;c.Pinf(i,j)=v[k]+delta*d[k];
    }
    for(int i=0;i<g->nu;++i) for(int j=0;j<g->nu;++j) {
        size_t k=nk+np+i*nu+j;c.Quu_inv(i,j)=v[k]+delta*d[k];c.C1(i,j)=c.Quu_inv(i,j);
    }
    for(int i=0;i<g->nx;++i) for(int j=0;j<g->nx;++j) {
        tinytype value=w.Adyn(j,i);
        for(int k=0;k<g->nu;++k) value-=w.Bdyn(j,k)*c.Kinf(k,i);
        c.AmBKt(i,j)=value;c.C2(i,j)=value;
    }
    if(affine) {
        for(int i=0;i<g->nx;++i) {
            pf[i]=0;for(int j=0;j<g->nx;++j) pf[i]+=c.Pinf(i,j)*w.fdyn(j);
        }
        for(int i=0;i<g->nx;++i) {
            c.APf(i)=0;for(int j=0;j<g->nx;++j) c.APf(i)+=c.AmBKt(i,j)*pf[j];
        }
        for(int i=0;i<g->nu;++i) {
            c.BPf(i)=0;for(int j=0;j<g->nx;++j) c.BPf(i)+=w.Bdyn(j,i)*pf[j];
        }
    } else {
        for(int i=0;i<g->nx;++i)c.APf(i)=0;
        for(int i=0;i<g->nu;++i)c.BPf(i)=0;
    }
    return TINY_MODEL_GRID_OK;
}
