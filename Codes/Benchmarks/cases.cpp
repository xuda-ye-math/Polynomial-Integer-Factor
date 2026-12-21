#include "cases.hpp"
#define make_case standard_case
#include "cases.inc"
#undef make_case

namespace sp {
Poly make_case(const std::string& family,slong d,slong b,uint64_t seed,uint64_t* origin){
    if(d<1||d>16384||b<0||b>1000000)throw std::invalid_argument("invalid generator parameters");
    Source src{mix(seed)};
    if(origin)*origin=seed;
    if(family=="few"||family=="fewpair"||family=="ternary"||family=="dilate"||
       family=="binary"||family=="twopowers"){
        if(d<6||b<1)throw std::invalid_argument("bad sparse dimensions");
        const bool pair=family=="fewpair";
        if(family=="dilate" && d%4)throw std::invalid_argument("not divisible by four");
        Poly f;fmpz_poly_one(f);Z a;
        for(int j=0;j<=int(pair);++j){
            const slong m=family=="dilate"?d/4:pair?(j?d-d/2:d/2):d;
            Poly g;
            if(family=="ternary"||family=="binary"){
                for(slong i=1;i<m;++i)
                    fmpz_poly_set_coeff_si(g,i,family=="binary"?slong(2*src.below(2))-1:slong(src.below(3))-1);
                fmpz_poly_set_coeff_si(g,0,src.below(2)?1:-1);
            }else{
                src.integer(a,b);if(!a.bits())fmpz_one(a);
                fmpz_poly_set_coeff_fmpz(g,0,a);
                if(family=="dilate")g=dense(src,m,b,false);
                else if(family!="twopowers"){
                    src.integer(a,b);if(!a.bits())fmpz_one(a);
                    fmpz_poly_set_coeff_fmpz(g,1+src.below(m-1),a);
                }
            }
            fmpz_poly_set_coeff_ui(g,m,1);fmpz_poly_mul(f,f,g);
        }
        if(family=="dilate")fmpz_poly_inflate(f,f,4);
        return f;
    }
    if(family=="rational"){
        // Primitive linear factors with rational roots and large denominators.
        if(b<4)throw std::invalid_argument("short rational");
        Poly f,g;fmpz_poly_one(f);Z a;
        for(slong i=0;i<d;++i){
            for(int j=0;j<2;++j){
                src.integer(a,b-1);fmpz_abs(a,a);fmpz_setbit(a,b-1);
                if(!j && src.below(2))fmpz_neg(a,a);
                fmpz_poly_set_coeff_fmpz(g,j,a);
            }
            fmpz_poly_primitive_part(g,g);fmpz_poly_mul(f,f,g);
        }
        return f;
    }
    if(family=="nonmonic8"||family=="nonmonic16"||family=="traceless"||
       family=="traceless16"||family=="traceless2"||family=="tinytrace"){
        const bool monic=!family.starts_with("nonmonic");
        const slong count=family=="traceless"?1:family=="traceless2"?2:
                         family=="nonmonic8"?8:16;
        if(d<3*count||b<2)throw std::invalid_argument("short product");
        Poly f;fmpz_poly_one(f);Z a;
        for(slong j=0;j<count;++j){
            const slong m=d*(j+1)/count-d*j/count;
            auto g=dense(src,m,b,false);
            if(monic)fmpz_poly_set_coeff_si(g,m-1,family=="tinytrace"?slong(src.below(7))-3:0);
            else{
                src.integer(a,b-1);fmpz_abs(a,a);fmpz_setbit(a,b-1);
                fmpz_poly_set_coeff_fmpz(g,m,a);
            }
            fmpz_poly_mul(f,f,g);
        }
        return f;
    }
    if(family=="shifted"||family=="shiftprod"||family=="shifteven"){
        auto g=make_case(family=="shifted"?"dense":family=="shiftprod"?"plain":"even",d,b,seed,origin);
        // Keep the random penultimate coefficient. Centering need
        // not recover the polynomial before translation.
        Source choice{mix(seed^0xe473d31d7c444e21ULL)};
        Z t;choice.integer(t,17);fmpz_abs(t,t);fmpz_setbit(t,17);
        if(choice.word()&1)fmpz_neg(t,t);
        fmpz_poly_taylor_shift(g,g,t);return g;
    }
    if(family=="recip"||family=="tworecip"){
        auto g=make_case(family=="recip"?"dense":"plain",d,b,seed,origin);
        if(fmpz_is_zero(g.c(0)))fmpz_one(g.c(0));
        Poly x;fmpz_poly_reverse(x,g,d+1);return x;
    }
    if(family=="quad"){
        if(d%2 || b<6)throw std::invalid_argument("even degree and b>=6 required");
        Poly f,g;Z t;
        fmpz_poly_one(f);
        for(slong j=0;j<d/2;++j){
            // Negative discriminant. The factors are irreducible over Q.
            src.integer(t,b/2-1);fmpz_poly_set_coeff_fmpz(g,1,t);
            src.integer(t,b-1);fmpz_abs(t,t);fmpz_setbit(t,b-1);
            fmpz_poly_set_coeff_fmpz(g,0,t);
            fmpz_poly_set_coeff_ui(g,2,1);fmpz_poly_mul(f,f,g);
        }
        return f;
    }
    if(family=="blocks"||family=="blocks8"||family=="blocks32"||family=="lead"||family=="twolead"||
       family=="plain"||family=="mixed"||family=="uneven"){
        if(b<2)throw std::invalid_argument("b>=2 required");
        slong count=family=="blocks"?16:family=="blocks8"?8:family=="blocks32"?32:family=="mixed"?4:
                    (family=="twolead"||family=="plain"||family=="uneven")?2:1;
        if(d<count)throw std::invalid_argument("degree too small");
        Poly f;fmpz_poly_one(f);Z a;
        for(slong j=0;j<count;++j){
            slong m=d*(j+1)/count-d*j/count;
            if(family=="uneven")m=j?d-d/8:d/8;
            auto g=dense(src,m,family=="uneven"&&!j?9:b,false);
            if(family=="lead"||family=="twolead"||family=="mixed"){
                src.integer(a,b-1);fmpz_abs(a,a);fmpz_setbit(a,b-1);
                fmpz_poly_set_coeff_fmpz(g,m,a);
            }
            fmpz_poly_mul(f,f,g);
        }
        return f;
    }
    if(family=="repeated"){
        if(d<12||d%6||b<2)throw std::invalid_argument("expected a multiple of six");
        auto g=dense(src,d/6,b,false),h=dense(src,d/6,b,false);
        fmpz_poly_pow(g,g,3);fmpz_poly_sqr(h,h);
        fmpz_poly_mul(g,g,h);fmpz_poly_shift_left(g,g,d/6);
        fmpz_poly_scalar_mul_si(g,g,-45);return g;
    }
    if(family=="mirror"||family=="even"){
        if(d%2||b<2)throw std::invalid_argument("even d and b>=2 required");
        auto g=dense(src,d/2,b,false);
        Poly f;
        if(family=="mirror"){
            Poly h=g;
            for(slong i=1;i<=h.degree();i+=2)fmpz_neg(h.c(i),h.c(i));
            fmpz_poly_mul(f,g,h);
        }else fmpz_poly_inflate(f,g,2);
        Z shift(1+src.below(64));fmpz_poly_taylor_shift(f,f,shift);return f;
    }
    return standard_case(family,d,b,seed,origin);
}
}
