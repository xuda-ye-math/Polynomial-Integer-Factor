#include "cases.hpp"
#include <numeric>

namespace sp {
namespace {
struct Source {
    uint64_t seed;
    uint64_t word(){return mix(seed++);}
    uint64_t below(uint64_t x){
        if(!x)throw std::invalid_argument("zero range");
        const auto cutoff=(-x)%x;
        uint64_t z;do{z=word();}while(z<cutoff);
        return z%x;
    }
    void integer(Z& out,slong bits){
        if(!bits){fmpz_zero(out);return;}
        const slong k=(bits+63)/64;
        std::vector<ulong> w(k);
        for(auto& x:w)x=word();
        if(bits%64)w.back()&=(1ULL<<(bits%64))-1;
        fmpz_set_ui_array(out,w.data(),k);
        if(word()&1)fmpz_neg(out,out);
    }
};

Poly dense(Source& src,slong n,slong b,bool eisenstein){
    if(eisenstein && b<2)throw std::invalid_argument("Eisenstein width < 2");
    Z a;
    Poly x;
    for(slong i=0;i<n;++i){
        src.integer(a,eisenstein?b-1:b);
        if(eisenstein){
            if(!i && fmpz_is_even(a))fmpz_add_ui(a,a,1);
            fmpz_mul_2exp(a,a,1);
        }
        fmpz_poly_set_coeff_fmpz(x,i,a);
    }
    fmpz_poly_set_coeff_ui(x,n,1);return x;
}

Poly sd(Source& src,slong n,slong b,uint64_t* origin){
    if(!std::has_single_bit((ulong)n) || n>1024)throw std::invalid_argument("SD degree");
    std::vector<ulong> primes;
    ulong p=1;
    for(int j=0;j<64;++j)primes.push_back(p=n_nextprime(p,0));
    Poly f;
    fmpz_poly_set_coeff_ui(f,1,1);
    for(slong step=0;f.degree()<n;++step){
        std::swap(primes[step],primes[step+src.below(primes.size()-step)]);
        p=primes[step];
        Poly a,c,t;
        for(slong j=f.degree();j>=0;--j){
            fmpz_poly_shift_left(t,a,1);
            fmpz_poly_scalar_addmul_ui(t,c,p);
            fmpz_poly_add_fmpz(t,t,f.c(j));
            fmpz_poly_shift_left(c,c,1);fmpz_poly_add(c,c,a);fmpz_poly_swap(t,a);
        }
        fmpz_poly_sqr(f,a);fmpz_poly_sqr(t,c);fmpz_poly_scalar_mul_ui(t,t,p);fmpz_poly_sub(f,f,t);
    }
    if(origin){
        uint64_t key=0;
        for(slong j=0;j<slong(std::bit_width(ulong(n)))-1;++j)key^=mix(primes[j]);
        *origin=key;
    }
    Z shift;
    if(b){src.integer(shift,b);fmpz_abs(shift,shift);fmpz_setbit(shift,b);}
    else fmpz_set_ui(shift,1+src.below(31));
    if(src.word()&1)fmpz_neg(shift,shift);
    fmpz_poly_taylor_shift(f,f,shift);
    return f;
}

// Force three split types without prescribing an answer to the algorithms.
// Eisenstein at 2. Small odd primes are skipped by FLINT's nonzero constant
// condition. Each of the next three images has n/2 different quadratics.
Poly controlled(Source& src,slong n,slong b,const std::string& family){
    const bool sloped=family=="slope";
    const bool neutral=family.starts_with("split");
    const bool pair=family=="splitpair"||family=="splitmix";
    if((n&1)||n>256||n<4||(pair&&(n%4||n<8)))
        throw std::invalid_argument("controlled degree must be even, or divisible by four for products");
    ulong p=3,skip=1;
    while(p<7||p*(p-1)<ulong(n+4)){skip*=p;p=n_nextprime(p,0);}
    std::vector<Z> residues(n);
    Z M(4);
    fmpz_set_ui(residues.front(),2);
    if(neutral){
        // The skipped primes really are bad: x^2 divides each image.
        // Do not impose an Eisenstein certificate. Other coefficients
        // receive independent residues; [x^2] is 1 mod these small primes.
        fmpz_set_ui(M,2*skip);
        for(slong j=0;j<n;++j){
            slong k=j%(pair?n/2:n);
            fmpz_set_ui(residues[j],k<2?0:k==2?1:src.below(2*skip));
        }
    }else if(skip!=1){
        fmpz_mul_ui(M,M,skip);
        fmpz_mul_ui(residues.front(),residues.front(),skip);
    }
    for(unsigned which=0;which<3;++which,p=n_nextprime(p,0)){
        ModPoly f(p),g(p),h(p);
        nmod_poly_one(f);nmod_poly_one(h);nmod_poly_set_coeff_ui(g,2,1);
        std::vector<ulong> choices;
        std::vector<bool> square(p,false);
        for(ulong x=0;x<p;++x)square[(x*x)%p]=true;
        for(ulong x=0;x<p;++x)for(ulong y=1;y<p;++y)
            if(!square[(x*x+4*(p-y))%p])choices.push_back(x*p+y);
        for(slong j=0;j<n/2;++j){
            std::swap(choices[j],choices[j+src.below(choices.size()-j)]);
            nmod_poly_set_coeff_ui(g,1,choices[j]/p);
            nmod_poly_set_coeff_ui(g,0,choices[j]%p);
            if(pair&&j>=n/4)nmod_poly_mul(h,h,g);
            else nmod_poly_mul(f,f,g);
        }
        for(slong i=0;i<n;++i){
            ulong z=(pair&&i>=n/2)?h.a.coeffs[i-n/2]:f.a.coeffs[i];
            fmpz_CRT_ui(residues[i],residues[i],M,z,p,0);
        }
        fmpz_mul_ui(M,M,p);
    }
    Poly f,h;Z a;
    for(slong j=0;j<n;++j){
        slong width=sloped?((n-j)*b+n-1)/n:b;
        if(family=="splitmix"&&j>=n/2)width=4;
        src.integer(a,width);
        fmpz_mul(a,a,M);fmpz_add(a,a,residues[j]);
        if(pair&&j>=n/2)fmpz_poly_set_coeff_fmpz(h,j-n/2,a);
        else fmpz_poly_set_coeff_fmpz(f,j,a);
    }
    fmpz_poly_set_coeff_ui(f,pair?n/2:n,1);
    if(pair){
        fmpz_poly_set_coeff_ui(h,n/2,1);
        fmpz_poly_mul(f,f,h);
    }
    return f;
}
}

Poly make_case(const std::string& family,slong d,slong b,uint64_t seed,uint64_t* origin){
    if(d<1||d>16384||b<0||b>1000000)throw std::invalid_argument("invalid generator parameters");
    Source src{mix(seed)};
    if(origin)*origin=seed;
    if(family=="dense")return dense(src,d,b,false);
    if(family=="eisen")return dense(src,d,b,true);
    if(family=="ctrl"||family=="slope"||family=="split"||family=="splitpair"||family=="splitmix")
        return controlled(src,d,b,family);
    if(family=="outlier"){
        if(b<2||d<4)throw std::invalid_argument("bad outlier parameters");
        // A product. One large root need not itself be rational.
        slong m=1+src.below(d-2);
        auto x=dense(src,m,5,true);
        Z a;src.integer(a,b);fmpz_setbit(a,b);
        fmpz_mul_2exp(a,a,2);if(m==1)fmpz_add_ui(a,a,2);
        fmpz_poly_set_coeff_fmpz(x,m-1,a);
        if(src.word()&1)fmpz_poly_set_coeff_ui(x,m,3);
        slong n=d-m;
        while(n){
            slong k=1+src.below(n);
            auto g=dense(src,k,5,true);
            if(src.word()&1)fmpz_poly_set_coeff_ui(g,k,5);
            fmpz_poly_mul(x,x,g);n-=k;
        }
        return x;
    }
    if(family=="sd")return sd(src,d,b,origin);
    if(family=="sdp"){
        if(d<2)throw std::invalid_argument("bad product degree");
        slong a=std::bit_floor((ulong)d-1);
        uint64_t first=0,second=0;
        auto x=sd(src,a,b,&first),y=sd(src,d-a,b,&second);
        if(origin)*origin=mix(std::min(first,second))^std::max(first,second);
        fmpz_poly_mul(x,x,y);return x;
    }
    if(family=="cyclo"){
        if(origin)*origin=0;
        Poly x;
        fmpz_poly_set_coeff_si(x,0,-1);
        fmpz_poly_set_coeff_ui(x,d,1);
        Z h(1+src.below(2000000));fmpz_poly_taylor_shift(x,x,h);
        return x;
    }
    if(family=="linear"){
        Poly x,g;fmpz_poly_one(x);
        fmpz_poly_set_coeff_ui(g,1,1);
        for(slong i=0;i<d;++i){
            fmpz_poly_set_coeff_ui(g,0,1+128*i+src.below(128));
            fmpz_poly_mul(x,x,g);
        }
        return x;
    }
    if(family=="two"||family=="four"||family=="many"){
        const slong count=family=="many"?8:family=="two"?2:4;
        if(d<count||b<2)throw std::invalid_argument("bad product");
        Poly x;fmpz_poly_one(x);
        for(slong i=0;i<count;++i){
            auto g=dense(src,(i+1)*d/count-i*d/count,b,true);
            fmpz_poly_mul(x,x,g);
        }
        return x;
    }
    if(family=="random"){
        Poly x;
        fmpz_poly_set_si(x,src.word()%2?-(1+slong(src.below(4096))):slong(1+src.below(4096)));
        const int count=1+src.below(4);
        for(int i=0;i<count;++i){
            Poly g;Z a;
            slong n=1+src.below(d);
            for(slong j=0;j<=n;++j){
                src.integer(a,1+src.below(std::max<slong>(1,b)));
                if(j==n && !a.bits())fmpz_one(a);
                fmpz_poly_set_coeff_fmpz(g,j,a);
            }
            fmpz_poly_pow(g,g,1+src.below(4));fmpz_poly_mul(x,x,g);
        }
        return x;
    }
    throw std::invalid_argument("unknown family "+family);
}
}
