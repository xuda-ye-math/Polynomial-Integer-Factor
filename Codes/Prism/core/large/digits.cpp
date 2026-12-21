#include "policy.hpp"
#include <flint/nmod.h>
#include <queue>
#if defined(__AVX512IFMA__) && !defined(SP_SCALAR_DIGITS)
#include <immintrin.h>
#define SP_RADIX_IFMA
#endif

namespace sp::large {
namespace {
using Double=__uint128_t;
using Words=std::vector<ulong>;

// Each polynomial is monic. The last seven words of each row are zeros,
// including after the leading coefficient in the lowest digit.
struct Digits {
    const int n,stride;
    Words data;
    int left=-1,right=-1;
    Digits(int degree,int count):n(degree),stride(n+8),data(stride*count){}
    ulong* operator[](int j){return data.data()+j*stride;}
    const ulong* operator[](int j)const{return data.data()+j*stride;}
};

// Nonnegative coefficients, all strictly below 2^52. Keep 52 low
// and 64 high bits per position. The radix selection bounds every
// complete sum, including the carry, by q*2^64. Seven spare positions
// in each input and output allow an unmasked final vector operation.
struct Sums {
    const int count;
#ifdef SP_RADIX_IFMA
    Words low,high;
    int additions=0;
    explicit Sums(int length):count(length+8),low(count),high(count){}
    void reset(){
        std::fill(low.begin(),low.end(),0);
        std::fill(high.begin(),high.end(),0);
        additions=0;
    }
    void reserve(int terms){
        if(additions+terms>4094){
            for(int i=0;i<count;++i){
                high[i]+=low[i]>>52;
                low[i]&=(1UL<<52)-1;
            }
            additions=1;
        }
        additions+=terms;
    }
    void add(int pos,ulong x,const ulong* y,int length){
        auto a=_mm512_set1_epi64(x);
        for(int j=0;j<length;j+=8){
            auto v=_mm512_loadu_si512(y+j);
            auto l=low.data()+pos+j,h=high.data()+pos+j;
            _mm512_storeu_si512(l,_mm512_madd52lo_epu64(_mm512_loadu_si512(l),a,v));
            _mm512_storeu_si512(h,_mm512_madd52hi_epu64(_mm512_loadu_si512(h),a,v));
        }
    }
    Double sum(int i)const{return (Double(high[i])<<52)+low[i];}
#else
    std::vector<Double> total;
    explicit Sums(int length):count(length+8),total(count){}
    void reset(){std::fill(total.begin(),total.end(),0);}
    void reserve(int){}
    void add(int pos,ulong x,const ulong* y,int length){
        for(int j=0;j<length;++j)total[pos+j]+=Double(x)*y[j];
    }
    Double sum(int i)const{return total[i];}
#endif
    void product(const Digits& a,int i,const Digits& b,int j){
        // Only digit zero contains a leading coefficient.
        const int m=a.n+(i==0),n=b.n+(j==0);
        reserve(m);
        for(int k=0;k<m;++k)add(k,a[i][k],b[j],n);
    }
};

static ulong reduce(Double z,nmod_t mod){
    ulong r;
    NMOD_RED2(r,ulong(z>>64),ulong(z),mod);
    return r;
}

// The columns of the inverse Sylvester matrix are the two components
// of x^i times (H^{-1} mod G, G^{-1} mod H). This map depends only on
// digit zero and is reused for every correction.
static Words solver(const Digits& g,const Digits& h,ulong p,int step,nmod_t ring){
    const int a=g.n,b=h.n,n=a+b;
    const ulong q=ring.n;
    ModPoly G(q),H(q),R(q),U(q),V(q),tmp(q),t(q),base(p),r(p),v(p);
    nmod_poly_fit_length(G,a+1);nmod_poly_fit_length(H,b+1);
    std::copy_n(g[0],a+1,G.a.coeffs);G.a.length=a+1;
    std::copy_n(h[0],b+1,H.a.coeffs);H.a.length=b+1;
    nmod_poly_rem(R,H,G);
    for(int i=0;i<=a;++i)nmod_poly_set_coeff_ui(base,i,g[0][i]%p);
    for(int i=0;i<R.a.length;++i)nmod_poly_set_coeff_ui(r,i,R.a.coeffs[i]%p);
    if(!nmod_poly_invmod(v,r,base))throw std::runtime_error("singular digit system");
    nmod_poly_set(U,v);
    for(int prec=1;prec<step;prec*=2){
        nmod_poly_mulmod(tmp,U,R,G);
        nmod_poly_neg(tmp,tmp);nmod_poly_add_ui(tmp,tmp,2);
        nmod_poly_mulmod(t,U,tmp,G);nmod_poly_swap(U,t);
    }
    nmod_poly_mul(tmp,U,H);nmod_poly_neg(tmp,tmp);nmod_poly_add_ui(tmp,tmp,1);
    nmod_poly_divrem(V,t,tmp,G);
    if(t.a.length||U.a.length>a||V.a.length>b)throw std::runtime_error("digit Bezout identity");
    const int stride=n+7;
    Words mat(n*stride);
    std::copy_n(U.a.coeffs,U.a.length,mat.data());
    std::copy_n(V.a.coeffs,V.a.length,mat.data()+a);
    auto next=[ring](ulong* out,const ulong* prev,const ulong* poly,int m){
        ulong c=prev[m-1];
        out[0]=nmod_neg(nmod_mul(c,poly[0],ring),ring);
        for(int j=1;j<m;++j)out[j]=nmod_sub(prev[j-1],nmod_mul(c,poly[j],ring),ring);
    };
    for(int i=1;i<n;++i){
        ulong* col=mat.data()+i*stride;
        next(col,col-stride,g[0],a);
        next(col+a,col+a-stride,h[0],b);
    }
    return mat;
}

// Solve G H = F one digit at a time. On entry digit zero is known.
// Given digits <j, all products in digit j are known except
// G_j H_0 + G_0 H_j. As the factors are monic, these unknown
// polynomials have degrees <deg G and <deg H, respectively.
static void split_digits(const Digits& f,Digits& g,Digits& h,
                         ulong p,int step,nmod_t ring,int count){
    const int n=f.n;
    const ulong q=ring.n;
    Words mat=solver(g,h,p,step,ring),carry(n);
    Sums product(n),answer(n);
    // For z divisible by q and z/q < 2^64, divide exactly using the
    // modular inverse of the odd part of q in the 64-bit word ring.
    const int shift=std::countr_zero(q);
    const ulong odd=q>>shift;
    ulong inv=1;
    for(int i=1;i<64;i*=2)inv*=2-odd*inv;
    for(int j=0;j<count;++j){
        product.reset();
        if(j){
            answer.reset();answer.reserve(n);
            for(int k=1;k<j;++k)product.product(g,k,h,j-k);
            for(int i=0;i<n;++i){
                ulong residual=nmod_sub(f[j][i],reduce(product.sum(i)+carry[i],ring),ring);
                answer.add(0,residual,mat.data()+i*(n+7),n);
            }
            for(int i=0;i<g.n;++i)g[j][i]=reduce(answer.sum(i),ring);
            for(int i=0;i<h.n;++i)h[j][i]=reduce(answer.sum(g.n+i),ring);
        }
        product.product(g,j,h,0);
        if(j)product.product(g,0,h,j);
        for(int i=0;i<n;++i){
            Double z=product.sum(i)+carry[i]-f[j][i];
            carry[i]=ulong(z>>shift)*inv;
            if(Double(carry[i])*q!=z)throw std::runtime_error("digit carry");
        }
    }
}

static void write_leaf(fmpz_poly_struct* out,const Digits& leaf,int count,ulong q,const Z& P){
    fmpz_poly_fit_length(out,leaf.n+1);
    for(int i=0;i<leaf.n;++i){
        fmpz* z=out->coeffs+i;
        fmpz_set_ui(z,leaf[count-1][i]);
        for(int j=count-2;j>=0;--j){
            fmpz_mul_ui(z,z,q);fmpz_add_ui(z,z,leaf[j][i]);
        }
        fmpz_smod(z,z,P);
    }
    fmpz_one(out->coeffs+leaf.n);
    _fmpz_poly_set_length(out,leaf.n+1);
}
} // namespace

bool digit_lift(fmpz_poly_factor_t out,const Local& L,slong e){
    if(L.r()<2||L.n()>2048||L.n()<2||e<2||e>8192||L.p>(1UL<<52))return false;
    const int n=L.n(),r=L.r();
    // A product digit includes at most (n/2+1)*count summands. Each
    // column in the correction map contributes at most n summands in
    // total. With A the larger bound, A*q < 2^64 also gives a carry
    // <= A*(q-1) and a sum with carry < q*2^64 by induction.
    int count=0,step=0;
    ulong q=1;
    for(ulong t=1,c=1;t<ulong(e)&&c<=(1UL<<52)/L.p;++t){
        c*=L.p;
        ulong m=(e+t-1)/t;
        if(m>192||m*ulong(n)>65536)continue;
        if(Double(std::max<ulong>(n,ulong(n/2+1)*m))*c>=(Double(1)<<64))continue;
        step=t;count=m;q=c;
    }
    if(!step)return false;
    nmod_t ring;nmod_init(&ring,q);
    Fac first;
    word_lift(first,L,step,q);
    std::vector<Digits> tree;tree.reserve(2*r-1);
    using Item=std::pair<int,int>;
    std::priority_queue<Item,std::vector<Item>,std::greater<Item>> queue;
    ModPoly a(q),b(q),ab(q);
    for(int i=0;i<r;++i){
        fmpz_poly_get_nmod_poly(a,first.a.p+i);
        int d=a.a.length-1;
        if(d!=L.mod->p[i].length-1||a.a.coeffs[d]!=1)throw std::runtime_error("digit leaf");
        tree.emplace_back(d,count);
        std::copy_n(a.a.coeffs,d+1,tree.back()[0]);
        queue.emplace(d,i);
    }
    auto load=[](ModPoly& v,const Digits& z){
        nmod_poly_fit_length(v,z.n+1);
        v.a.length=z.n+1;std::copy_n(z[0],v.a.length,v.a.coeffs);
    };
    while(queue.size()>1){
        auto [d,i]=queue.top();queue.pop();
        auto [u,j]=queue.top();queue.pop();
        load(a,tree[i]);load(b,tree[j]);
        nmod_poly_mul(ab,a,b);
        queue.emplace(d+u,int(tree.size()));
        tree.emplace_back(d+u,count);
        auto& node=tree.back();
        node.left=i;node.right=j;
        std::copy_n(ab.a.coeffs,d+u+1,node[0]);
    }
    auto& root=tree.back();
    if(root.n!=n)throw std::runtime_error("digit root");
    Z P,inv,v,x,base,rem;
    fmpz_set_ui(P,L.p);fmpz_pow_ui(P,P,e);
    fmpz_set_ui(base,q);
    if(!fmpz_invmod(inv,L.lc(),P))throw std::runtime_error("digit leading coefficient");
    for(int i=0;i<n;++i){
        fmpz_mul(v,inv,L.f->coeffs+i);fmpz_mod(v,v,P);
        // The top digit may have fewer than step p-adic digits. Extending
        // it by zeros amounts to choosing an arbitrary lift beyond e.
        for(int j=0;j<count;++j){
            fmpz_fdiv_qr(x,rem,v,base);
            if(j)root[j][i]=fmpz_get_ui(rem);
            else if(fmpz_get_ui(rem)!=root[0][i])throw std::runtime_error("digit image");
            fmpz_swap(v,x);
        }
    }
    for(int j=int(tree.size())-1;j>=r;--j){
        auto& target=tree[j];
        split_digits(target,tree[target.left],tree[target.right],L.p,step,ring,count);
    }
    fmpz_poly_factor_fit_length(out,r);
    for(int j=0;j<r;++j){
        write_leaf(out->p+j,tree[j],count,q,P);out->exp[j]=1;
    }
    out->num=r;
    return true;
}
} // namespace sp::large
