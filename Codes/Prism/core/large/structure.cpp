#include "policy.hpp"

namespace sp::large {
namespace {
// The degree is 2^k. Use the first 2k moments only to propose a list
// of radicands. The certificate is the full conjugate polynomial and
// independence in Q^*/Q^{*2}, both tested by exact integer arithmetic.
std::vector<Z> propose(const fmpz_poly_t f,slong k){
    const slong n=f->length-1;
    Poly sums;
    fmpz_poly_power_sums(sums,f,2*k+1);
    std::vector<Z> moment(k+1),cumulant(k+1),sign(k+1),power(k+1),coeff(k+1);
    fmpz_one(coeff[0]);
    Z bin,tmp;
    for(slong j=1;j<=k;++j){
        fmpz_poly_get_coeff_fmpz(moment[j],sums,2*j);
        if(!fmpz_divisible_si(moment[j],n))return {};
        fmpz_divexact_ui(moment[j],moment[j],n);
        cumulant[j]=moment[j];
        fmpz_one(sign[j]);
        for(slong i=1;i<j;++i){
            fmpz_bin_uiui(bin,2*j-1,2*i-1);
            fmpz_mul(tmp,bin,cumulant[i]);
            fmpz_submul(cumulant[j],tmp,moment[j-i]);
            fmpz_submul(sign[j],bin,sign[i]);
        }
        if(!sign[j].bits()||!fmpz_divisible(cumulant[j],sign[j]))return {};
        fmpz_divexact(power[j],cumulant[j],sign[j]);
        for(slong i=1;i<=j;++i)fmpz_submul(coeff[j],coeff[j-i],power[i]);
        if(!fmpz_divisible_si(coeff[j],j))return {};
        fmpz_divexact_ui(coeff[j],coeff[j],j);
        if(coeff[j].bits()>1024)return {};
    }
    Poly guess;
    for(slong j=0;j<=k;++j)fmpz_poly_set_coeff_fmpz(guess,k-j,coeff[j]);
    Fac factors;
    // Only the auxiliary polynomial of logarithmic degree is factored.
    fmpz_poly_factor(factors,guess);
    if(factors.a.num!=k)return {};
    std::vector<Z> values(k);
    for(slong j=0;j<k;++j){
        auto g=factors.a.p+j;
        if(g->length!=2||!fmpz_is_one(g->coeffs+1)||factors.a.exp[j]!=1)return {};
        fmpz_neg(values[j],g->coeffs);
        if(!values[j].bits())return {};
    }
    return values;
}
bool independent(const std::vector<Z>& a){
    std::vector<Z> products(1UL<<a.size());
    fmpz_one(products[0]);
    for(ulong i=1;i<products.size();++i){
        fmpz_mul(products[i],products[i&(i-1)],a[std::countr_zero(i)]);
        if(fmpz_is_square(products[i]))return false;
    }
    return true;
}
// Norm of H(X+Y) for Y^2=a. Evaluating each polynomial by Horner's
// method uses only integer operations, including for negative a.
Poly conjugates(const std::vector<Z>& values){
    Poly h;
    fmpz_poly_set_coeff_ui(h,1,1);
    for(auto& a:values){
        Poly u,v,t;
        fmpz_poly_one(u);
        for(slong j=h.degree()-1;j>=0;--j){
            fmpz_poly_shift_left(t,u,1);
            fmpz_poly_scalar_addmul_fmpz(t,v,a);
            fmpz_poly_add_fmpz(t,t,h.c(j));
            fmpz_poly_shift_left(v,v,1);
            fmpz_poly_add(v,v,u);
            fmpz_poly_swap(t,u);
        }
        fmpz_poly_sqr(h,u);
        fmpz_poly_sqr(t,v);
        fmpz_poly_scalar_submul_fmpz(h,t,a);
    }
    return h;
}
}

bool sum_of_radicals(const fmpz_poly_t f,Run& run){
    const slong n=f->length-1;
    if(!(active.structure || (active.feature(16) && n>=256)) ||
            n<16||n>4096||!std::has_single_bit(ulong(n))||
            !fmpz_is_one(fmpz_poly_lead(f))||!fmpz_divisible_si(f->coeffs+n-1,n))return false;
    // The mean square of the centered roots is a sum of integers.
    // Since their mean is integral, n divides twice the next coefficient.
    if(active.feature(18) && !fmpz_divisible_si(f->coeffs+n-2,n/2))return false;
    Z shift;
    fmpz_divexact_ui(shift,f->coeffs+n-1,n);
    if(shift.bits()>run.H/n+16||run.expired())return false;
    fmpz_neg(shift,shift);
    Poly centered;
    fmpz_poly_taylor_shift(centered,f,shift);
    for(slong j=1;j<n;j+=2)if(!fmpz_is_zero(centered.c(j)))return false;
    auto a=propose(centered,std::countr_zero(ulong(n)));
    if(a.empty()||!independent(a)||run.expired())return false;
    auto candidate=conjugates(a);
    if(!fmpz_poly_equal(candidate,centered))return false;
    ++trace.radicals;
    return true;
}
} // namespace sp::large
