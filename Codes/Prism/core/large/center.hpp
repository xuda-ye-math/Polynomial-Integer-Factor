// Included inside namespace sp before quick(). The two filters are
// necessary conditions only. They never certify an integer factor.
namespace large {
static void positive_part(Poly& f){
    fmpz_poly_primitive_part(f,f);
    if(fmpz_sgn(f.c(f.degree()))<0)fmpz_poly_neg(f,f);
}
static void dilate(Poly& f,const Z& t,bool backwards){
    if(fmpz_is_one(t))return;
    Z power(1);
    for(slong i=1;i<=f.degree();++i){
        fmpz_mul(power,power,t);
        auto* a=f.c(backwards?f.degree()-i:i);
        if(!fmpz_is_zero(a))fmpz_mul(a,a,power);
    }
}
static void front_with_height(Fac& result,const Poly& f,Run& run){
    const auto old=run.H;
    run.H=height_bits(f);
    sp_front(result,f);
    run.H=old;
}
// For a degree n polynomial with leading coefficients a,b,c the
// centered coefficient of degree n-2 vanishes iff (n-1)b^2=2nac.
// This is necessary for a translate of g(X^m) with m>=3. Check it
// before the Taylor shift. It also works on the reciprocal polynomial.
static bool centered_power(fmpz_poly_factor_t out,const fmpz_poly_t input,Run& run){
    const auto n=input->length-1;
    if(n<128 || n>4096)return false;
    for(int rev=0;rev<=1;++rev){
        auto* a=input->coeffs+(rev?0:n);
        auto* b=input->coeffs+(rev?1:n-1);
        auto* c=input->coeffs+(rev?2:n-2);
        if(!*b || !*c || fmpz_sgn(a)!=fmpz_sgn(c))continue;
        const auto d=slong(2*fmpz_bits(b))-slong(fmpz_bits(a))-slong(fmpz_bits(c));
        if(d < -2 || d > 3)continue;
        constexpr ulong p=65521;
        const auto v=fmpz_fdiv_ui(b,p);
        if((n-1)*v*v%p!=2*n*fmpz_fdiv_ui(a,p)*fmpz_fdiv_ui(c,p)%p)continue;
        Z lhs,rhs,s,t,gcd;
        fmpz_mul(lhs,b,b);fmpz_mul_ui(lhs,lhs,n-1);
        fmpz_mul(rhs,a,c);fmpz_mul_ui(rhs,rhs,2*n);
        if(!fmpz_equal(lhs,rhs))continue;
        fmpz_mul_ui(t,a,n);fmpz_gcd(gcd,b,t);
        fmpz_divexact(s,b,gcd);fmpz_divexact(t,t,gcd);
        if(fmpz_sgn(t)<0){fmpz_neg(s,s);fmpz_neg(t,t);}
        if(t.bits()>16 || n*(t.bits()-1)>run.H+64 || s.bits()>2*run.H/n+16)continue;
        if(run.expired())return true;
        // Q is the input or its reciprocal. Form t^n Q((Y-s)/t).
        Poly f;
        if(rev)fmpz_poly_reverse(f,input,n+1);else fmpz_poly_set(f,input);
        dilate(f,t,true);
        fmpz_neg(s,s);fmpz_poly_taylor_shift(f,f,s);fmpz_neg(s,s);
        if(!*f.c(0) || fmpz_poly_deflation(f)<3)continue;
        positive_part(f);
        if(height_bits(f)>run.H+16)continue;
        ++trace.front;++trace.centers;
        Fac parts;
        front_with_height(parts,f,run);
        if(run.status!=Status::Ok || run.expired())return true;
        // Linear substitution over Q and reversal with nonzero constant
        // preserve irreducibility. The signed content is that of input.
        fmpz_poly_content(&out->c,input);
        if(fmpz_sgn(fmpz_poly_lead(input))<0)fmpz_neg(&out->c,&out->c);
        Poly h;
        if(parts.a.num==1 && parts.a.exp[0]==1){
            fmpz_poly_scalar_divexact_fmpz(h,input,&out->c);
            fmpz_poly_factor_insert(out,h,1);
        }else for(slong j=0;j<parts.a.num;++j){
            fmpz_poly_taylor_shift(h,parts.a.p+j,s);
            dilate(h,t,false);
            if(rev)fmpz_poly_reverse(h,h,h.degree()+1);
            positive_part(h);
            fmpz_poly_factor_insert(out,h,parts.a.exp[j]);
        }
        if(!reconstructs(out,input))throw std::logic_error("bad centered product");
        return true;
    }
    return false;
}
// In h(X) g(X^m), m>deg h and g(0)!=0, the first deg h+1
// coefficients recover h up to an integer scalar. A gap merely selects
// candidates. Verify the division, the substitution and coprimality.
static bool short_product(fmpz_poly_factor_t out,const fmpz_poly_t input,Run& run){
    const auto n=input->length-1;
    if(n<192 || n>4096)return false;
    auto* a=input->coeffs;
    for(slong k=1;k<=4;++k){
        if(!a[k] || !a[n-k] || a[k+1] || a[k+2] || a[n-k-1] || a[n-k-2])continue;
        Z x,y;
        fmpz_mul(x,a,a+n);fmpz_mul(y,a+k,a+n-k);
        if(!fmpz_equal(x,y))continue;
        Poly h,f,g;
        fmpz_poly_set_trunc(h,input,k+1);
        positive_part(h);
        if(!fmpz_poly_divides(f,input,h) || !*f.c(0) || fmpz_poly_deflation(f)<3)continue;
        fmpz_poly_gcd(g,h,f);
        if(g.degree()!=0)continue;
        if(run.expired())return true;
        ++trace.front;++trace.cofactors;
        Fac left,right;
        front_with_height(left,h,run);
        if(run.status!=Status::Ok || run.expired())return true;
        front_with_height(right,f,run);
        if(run.status!=Status::Ok || run.expired())return true;
        fmpz_mul(&out->c,&left.a.c,&right.a.c);
        for(const auto* v:{&left.a,&right.a})
            for(slong j=0;j<v->num;++j)fmpz_poly_factor_insert(out,v->p+j,v->exp[j]);
        if(!reconstructs(out,input))throw std::logic_error("bad cofactor product");
        return true;
    }
    return false;
}
} // namespace large
