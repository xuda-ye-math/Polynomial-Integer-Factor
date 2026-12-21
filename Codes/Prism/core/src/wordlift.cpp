#include "common.hpp"
#include <flint/nmod.h>
#include <numeric>

namespace sp {
// Newton division over Z/(p^e), using only monic divisors. At precision t
// the current target is T=QG+R, p^t | R.  With VQ=1 mod (G,p^t), setting
// G' = G + (RV mod G) gives G' | T modulo p^(2t).  After the new division
// V(2-Q'V) is the required inverse modulo (G',p^(2t)).
// This path never uses a field inverse modulo a composite polynomial ring.
void word_lift(fmpz_poly_factor_t out,const Local& L,slong exponent,ulong P){
    ModPoly target(P),q(P),r(P),g(P),v(P),t(P),w(P),qp(L.p),vp(L.p);
    if(L.word_image){
        nmod_poly_fit_length(target,L.n()+1);
        for(slong i=0;i<=L.n();++i)
            target.a.coeffs[i]=nmod_set_ui(L.word_image->coeffs[i],target.a.mod);
        target.a.length=L.n()+1;
    }else fmpz_poly_get_nmod_poly(target,L.f);
    if(target.a.coeffs[L.n()]!=1)nmod_poly_make_monic(target,target);
    fmpz_poly_factor_fit_length(out,L.r());
    Ids order(L.r());std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](slong i,slong j){
        return L.mod->p[i].length<L.mod->p[j].length;
    });
    for(slong j=0;j<L.r()-1;++j){
        slong i=order[j];
        auto* leaf=L.mod->p+i;
        nmod_poly_set(g,leaf);
        nmod_poly_divrem(q,r,target,g);
        if(!nmod_poly_is_zero(r)){
            nmod_poly_fit_length(qp,q.a.length);
            for(slong k=0;k<q.a.length;++k)qp.a.coeffs[k]=nmod_set_ui(q.a.coeffs[k],qp.a.mod);
            qp.a.length=q.a.length; // Q is monic
            if(!nmod_poly_invmod(vp,qp,leaf))throw std::runtime_error("Hensel inverse");
            nmod_poly_set(v,vp);
            for(slong prec=1;prec<exponent;prec*=2){
                nmod_poly_mulmod(t,r,v,g);nmod_poly_add(g,g,t);
                nmod_poly_divrem(q,r,target,g);
                if(nmod_poly_is_zero(r)||2*prec>=exponent)break;
                nmod_poly_rem(w,q,g);
                nmod_poly_mulmod(t,v,w,g);
                nmod_poly_neg(t,t);nmod_poly_add_ui(t,t,2);
                nmod_poly_mulmod(w,v,t,g);nmod_poly_swap(v,w);
            }
        }
        if(!nmod_poly_is_zero(r))throw std::runtime_error("nonzero Hensel remainder");
        fmpz_poly_set_nmod_poly(out->p+i,g);out->exp[i]=1;
        nmod_poly_swap(target,q);
    }
    const slong i=order.back();
    fmpz_poly_set_nmod_poly(out->p+i,target);out->exp[i]=1;
    out->num=L.r();
}
}
