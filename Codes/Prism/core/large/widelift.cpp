#include "policy.hpp"
#include <flint/nmod.h>
#include <numeric>

namespace sp::large {
namespace {
using Double=__uint128_t;

// R = (T-GH)/Q mod Q with T_low=GH mod Q. Compute the carry of
// the product of low digits, then subtract it from the high digit of T.
void residual(ModPoly& r,const ModPoly& high,const ModPoly& g,const ModPoly& h){
    const ulong q=g.a.mod.n;
    const Double square=Double(q)*q;
    const slong m=g.a.length,n=h.a.length;
    const bool no_overflow=square<=~Double(0)/std::min(m,n);
    std::vector<Double> sums(m+n-1);
    for(slong i=0;i<m;++i){
        const Double x=g.a.coeffs[i];
        if(!x)continue;
        if(no_overflow){
            for(slong j=0;j<n;++j)sums[i+j]+=x*h.a.coeffs[j];
        }else{
            for(slong j=0;j<n;++j){
                Double z=sums[i+j]+x*h.a.coeffs[j];
                // Unsigned wraparound also yields the correct remainder
                // when the sum crosses 2^128. Each addend is below Q^2.
                if(z<sums[i+j]||z>=square)z-=square;
                sums[i+j]=z;
            }
        }
    }
    nmod_poly_fit_length(r,m+n-1);
    for(slong i=0;i<m+n-1;++i){
        const Double c=sums[i]>=square?sums[i]%square:sums[i];
        ulong carry=ulong(c/q);
        r.a.coeffs[i]=nmod_sub(nmod_poly_get_coeff_ui(high,i),carry,r.a.mod);
    }
    r.a.length=m+n-1;_nmod_poly_normalise(r);
}

void combine(fmpz_poly_struct* out,const ModPoly& low,const ModPoly& high,
             ulong q,ulong modulus){
    const Double P=Double(q)*modulus;
    fmpz_poly_fit_length(out,low.a.length);
    for(slong j=0;j<low.a.length;++j){
        ulong a=nmod_poly_get_coeff_ui(high,j);
        if(a>=modulus)a%=modulus;
        const Double z=Double(a)*q+low.a.coeffs[j];
        bool neg=z>P/2;
        Double rep=neg?P-z:z;
        fmpz_set_uiui(out->coeffs+j,ulong(rep>>64),ulong(rep));
        if(neg)fmpz_neg(out->coeffs+j,out->coeffs+j);
    }
    _fmpz_poly_set_length(out,low.a.length);
}
}

// Compute the first ceil(e/2) digits using the word kernel, then solve
// one correction equation modulo that same word-sized power Q. For odd e
// the high digit is reduced modulo Q/p when exporting the centered leaves.
bool two_word_lift(fmpz_poly_factor_t out,const Local& L,slong e){
    if(e<2||e>128||L.r()<2)return false;
    const slong half=(e+1)/2;
    ulong q=1;
    for(slong i=0;i<half;++i){
        if(q>std::numeric_limits<ulong>::max()/L.p)return false;
        q*=L.p;
    }
    const ulong high_mod=e%2?q/L.p:q;
    if(Double(q)*high_mod<=std::numeric_limits<ulong>::max())return false;
    Fac lower;
    word_lift(lower,L,half,q);
    Z big,inv,c,t;
    fmpz_set_ui(big,q);fmpz_mul_ui(big,big,q);
    if(!fmpz_invmod(inv,L.lc(),big))throw std::runtime_error("nonunit leading term");
    ModPoly low(q),high(q);
    nmod_poly_fit_length(low,L.n()+1);nmod_poly_fit_length(high,L.n()+1);
    for(slong i=0;i<=L.n();++i){
        fmpz_mul(c,inv,L.f->coeffs+i);fmpz_mod(c,c,big);
        low.a.coeffs[i]=fmpz_fdiv_ui(c,q);
        fmpz_fdiv_q_ui(t,c,q);high.a.coeffs[i]=fmpz_get_ui(t);
    }
    low.a.length=high.a.length=L.n()+1;_nmod_poly_normalise(high);
    if(low.a.coeffs[L.n()]!=1||high.a.length>L.n())throw std::runtime_error("normalization");
    Ids order(L.r());std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](slong i,slong j){
        return L.mod->p[i].length<L.mod->p[j].length;
    });
    fmpz_poly_factor_fit_length(out,L.r());
    ModPoly g(q),h(q),rem(q),v(q),r(q),a(q),b(q),u(q),w(q);
    ModPoly hp(L.p),vp(L.p);
    for(slong j=0;j<L.r()-1;++j){
        slong i=order[j];
        fmpz_poly_get_nmod_poly(g,lower.a.p+i);
        nmod_poly_divrem(h,rem,low,g);
        if(!nmod_poly_is_zero(rem))throw std::runtime_error("word trial quotient");
        residual(r,high,g,h);
        // Find v H = 1 mod (G,Q), using division over the field only
        // for the first digit. All subsequent operations are monic.
        nmod_poly_rem(rem,h,g);
        nmod_poly_fit_length(hp,rem.a.length);
        for(slong k=0;k<rem.a.length;++k)hp.a.coeffs[k]=nmod_set_ui(rem.a.coeffs[k],hp.a.mod);
        hp.a.length=rem.a.length;_nmod_poly_normalise(hp);
        if(!nmod_poly_invmod(vp,hp,L.mod->p+i))throw std::runtime_error("inverse for second word");
        nmod_poly_set(v,vp);
        for(slong prec=1;prec<half;prec*=2){
            nmod_poly_mulmod(a,rem,v,g);nmod_poly_neg(a,a);nmod_poly_add_ui(a,a,2);
            nmod_poly_mulmod(b,a,v,g);nmod_poly_swap(b,v);
        }
        nmod_poly_rem(a,r,g);nmod_poly_mulmod(u,a,v,g);
        nmod_poly_mul(a,u,h);nmod_poly_sub(a,r,a);nmod_poly_divrem(w,b,a,g);
        if(!nmod_poly_is_zero(b)||w.a.length>=h.a.length)
            throw std::runtime_error("correction equation");
        combine(out->p+i,g,u,q,high_mod);out->exp[i]=1;
        nmod_poly_swap(low,h);nmod_poly_swap(high,w);
    }
    slong i=order.back();combine(out->p+i,low,high,q,high_mod);out->exp[i]=1;
    out->num=L.r();
    return true;
}

void lift(fmpz_poly_factor_t out,const fmpz_poly_t f,const nmod_poly_factor_t local,slong e){
    if(active.wide && local->num>=2){
        Local L{f,local,local->p[0].mod.n,1};
        if(active.wide!=3 && two_word_lift(out,L,e)){++trace.wide;return;}
        if(active.wide>=2 && digit_lift(out,L,e)){++trace.digits;return;}
    }
    fmpz_poly_hensel_lift_once(out,f,local,e);
}
}
