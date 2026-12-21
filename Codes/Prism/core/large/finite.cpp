#include "policy.hpp"
#include <cstring>
#include <numeric>

namespace sp::large {
namespace {
using Byte=unsigned char;
using Buffer=std::vector<Byte>;
#include "field.hpp"

// The modulus is at most 127, so adding two residues cannot wrap a byte.
// These loops do not require any particular SIMD instruction set.
inline Byte plus_mod(Byte a,Byte b,Byte p){
    Byte t=Byte(a+b);
    return t>=p?Byte(t-p):t;
}
inline void add_bytes(Byte* __restrict out,const Byte* __restrict in,slong n,Byte p){
    for(slong i=0;i<n;++i)out[i]=plus_mod(out[i],in[i],p);
}
inline void sum_bytes(Byte* __restrict out,const Byte* __restrict a,
                      const Byte* __restrict b,slong n,Byte p){
    for(slong i=0;i<n;++i)out[i]=plus_mod(a[i],b[i],p);
}

// A rectangular matrix with one more equation than unknowns. Kernel
// vectors stored below contain only the high coefficients (j>low).
struct Compressed {
    slong n,low,h,pitch;
    Byte p;
    Buffer data;
    explicit Compressed(const nmod_poly_struct* f):
        n(f->length-1),low((n-1)/f->mod.n),h(n-low),
        pitch(((h+63)/64+1)*64),p(f->mod.n),data(h*pitch){
        Ids row(n);
        slong rows=1;
        for(slong i=1;i<n;++i)row[i]=i%p?rows++:row[i/p];
        // Columns X^(pj) - X^j, 1<=j<=low, are independent. Quotient
        // by them by summing coordinates along each chain i,pi,p^2 i,...
        if(rows!=h)throw std::logic_error("wrong quotient dimension");
        Buffer reductions(n*p);
        for(slong c=1;c<p;++c)for(slong i=0;i<n;++i)
            reductions[c*n+i]=(p-c)*f->coeffs[i]%p;
        Buffer v(n),w(n),column(h);
        v[low*p]=1;
        for(slong j=low+1;j<n;++j){
            for(int k=0;k<p;++k){
                const Byte* a=reductions.data()+v[n-1]*n;
                w[0]=a[0];
                sum_bytes(w.data()+1,v.data(),a+1,n-1,p);
                v.swap(w);
            }
            std::fill(column.begin(),column.end(),0);
            for(slong i=0;i<n;++i)column[row[i]]=plus_mod(column[row[i]],v[i],p);
            column[row[j]]=plus_mod(column[row[j]],p-1,p);
            for(slong i=0;i<h;++i)data[i*pitch+j-low-1]=column[i];
        }
    }
    std::vector<Buffer> binary(){
        const slong words=(h-1+63)/64;
        std::vector<ulong> packed(h*words);
        for(slong i=0;i<h;++i)for(slong j=0;j<h-1;++j)
            packed[i*words+(j>>6)]|=ulong(data[i*pitch+j])<<(j&63);
        Ids pivot,free;
        for(slong j=0;j<h-1;++j){
            const slong rank=pivot.size(),a=j>>6;
            const ulong bit=1UL<<(j&63);
            slong i=rank;
            while(i<h&&!(packed[i*words+a]&bit))++i;
            if(i==h){free.push_back(j);continue;}
            pivot.push_back(j);
            if(i!=rank)for(slong k=a;k<words;++k)
                std::swap(packed[i*words+k],packed[rank*words+k]);
            for(slong l=i+1;l<h;++l)if(packed[l*words+a]&bit){
                for(slong k=a;k<words;++k)packed[l*words+k]^=packed[rank*words+k];
            }
        }
        std::vector<Buffer> result;
        for(auto id:free){
            std::vector<ulong> x(words);
            x[id>>6]|=1UL<<(id&63);
            for(slong i=slong(pivot.size())-1;i>=0;--i){
                ulong z=0;for(slong k=pivot[i]>>6;k<words;++k)z^=packed[i*words+k]&x[k];
                if(std::popcount(z)&1)x[pivot[i]>>6]|=1UL<<(pivot[i]&63);
            }
            auto& coeff=result.emplace_back(h-1);
            for(slong i=0;i<h-1;++i)coeff[i]=(x[i>>6]>>(i&63))&1;
        }
        return result;
    }
    std::vector<Buffer> general(){
        Ids pivot,free,inverse;
        Buffer table(p*pitch),multiples(p);
        for(slong j=0;j<h-1;++j){
            const slong rank=pivot.size();
            slong i=rank;
            while(i<h&&!data[i*pitch+j])++i;
            if(i==h){free.push_back(j);continue;}
            pivot.push_back(j);
            Byte* first=data.data()+rank*pitch;
            if(i!=rank)for(slong k=j;k<h-1;++k)std::swap(first[k],data[i*pitch+k]);
            slong inv=n_invmod(first[j],p);inverse.push_back(inv);
            const slong start=j&~63L;
            const slong len=((h-1-start+63)/64)*64;
            std::memcpy(table.data()+pitch,first+start,len);
            for(int k=2;k<p;++k)sum_bytes(table.data()+pitch*k,
                table.data()+pitch*(k-1),first+start,len,p);
            for(int k=1;k<p;++k)multiples[k]=((p-k)*inv)%p;
            for(slong l=i+1;l<h;++l){
                Byte* next=data.data()+l*pitch;
                if(next[j])add_bytes(next+start,table.data()+pitch*multiples[next[j]],len,p);
            }
        }
        std::vector<Buffer> result;
        for(auto id:free){
            auto& x=result.emplace_back(h-1);
            x[id]=1;
            for(slong i=slong(pivot.size())-1;i>=0;--i){
                ulong sum=0;
                for(slong j=pivot[i]+1;j<h-1;++j)sum+=data[i*pitch+j]*x[j];
                x[pivot[i]]=sum*(p-inverse[i])%p;
            }
        }
        return result;
    }
    void expand(ModPoly& u,const Buffer& coeff,const nmod_poly_struct* f)const{
        for(slong j=low+1;j<n;++j)if(coeff[j-low-1])
            nmod_poly_set_coeff_ui(u,j,coeff[j-low-1]);
        ModPoly v(p);
        if(active.finite>=5 && p==2)Binary::frobenius(v,u,f);
        else nmod_poly_powmod_ui_binexp(v,u,p,f);
        nmod_poly_sub(v,v,u);
        // Recover each omitted coefficient from the highest still
        // uncorrected row. Rows with no predecessor must now vanish.
        for(slong i=n-1;i>0;--i){
            ulong t=nmod_poly_get_coeff_ui(v,i);
            if(!t)continue;
            if(i%p)throw std::runtime_error("invalid Frobenius kernel vector");
            nmod_poly_set_coeff_ui(u,i/p,p-t);
            ulong a=nmod_poly_get_coeff_ui(v,i/p)+t;
            nmod_poly_set_coeff_ui(v,i/p,a>=p?a-p:a);
        }
        if(nmod_poly_get_coeff_ui(v,0))throw std::runtime_error("invalid constant");
    }
};
}

bool squarefree(const nmod_poly_struct* f){
    const ulong p=f->mod.n;
    if(active.finite<5||p>127||f->length<3||f->length>4097)
        return nmod_poly_is_squarefree(f);
    if(p==2)return Binary::squarefree(f);
    if(!simple_points(f))return false;
    if(active.finite<6)return nmod_poly_is_squarefree(f);
    ModPoly d(p);
    nmod_poly_derivative(d,f);
    Bytes a(f),b(&d.a);a.gcd(b);
    return a.degree==0;
}

// f has been tested squarefree. The kernel of Frobenius minus identity
// is the product of the prime subfields of the residue fields. Its basis
// separates every pair of distinct irreducible factors.
bool small_factor(ModFac& factors,const ModPoly& image){
    const auto p=image.a.mod.n;
    const slong n=image.a.length-1;
    if(!active.finite || n<8 || n>4096 || p>127 ||
       (active.finite==1&&p>7) || (active.finite==2&&p>31) ||
       (active.finite==4&&p>2) || ((active.finite==5||active.finite==6)&&p>31))return false;
    ModPoly f(p);nmod_poly_make_monic(f,image);
    Compressed reduced(f);
    auto basis=p==2?reduced.binary():reduced.general();
    ModFac cur;
    nmod_poly_factor_insert(cur,f,1);
    for(const auto& x:basis){
        ModPoly u(p);reduced.expand(u,x,f);
        ModFac next;
        for(slong i=0;i<cur.a.num;++i){
            auto z=cur.a.p+i;
            if(z->length<=2){nmod_poly_factor_insert(next,z,1);continue;}
            ModPoly rem(p),trial(p),g(p),q(p);
            if(active.finite>=5 && p==2){
                Binary divisor(z),a(&u.a);
                a.rem(divisor);
                auto h=Binary::gcd(divisor,a);
                if(h.degree>0 && h.degree<divisor.degree){
                    Binary other(divisor.degree-h.degree);
                    divisor.rem(h,&other);
                    if(divisor.degree>=0)throw std::runtime_error("binary split");
                    h.put(g);other.put(q);
                    nmod_poly_factor_insert(next,g,1);nmod_poly_factor_insert(next,q,1);
                }else nmod_poly_factor_insert(next,z,1);
                continue;
            }
            nmod_poly_rem(rem,u,z);
            for(ulong a=0;a<p-1&&rem.a.length>1;++a){
                nmod_poly_sub_ui(trial,rem,a);
                if(active.finite>=6){
                    Bytes left(z),right(&trial.a);left.gcd(right);left.put(g);
                }else nmod_poly_gcd(g,z,trial);
                if(g.a.length>1){
                    nmod_poly_factor_insert(next,g,1);
                    nmod_poly_div(q,z,g);nmod_poly_swap(q,z);
                    nmod_poly_rem(rem,rem,z);
                }
            }
            nmod_poly_factor_insert(next,z,1);
        }
        nmod_poly_factor_swap(cur,next);
        if(size_t(cur.a.num)==basis.size()+1)break;
    }
    if(size_t(cur.a.num)!=basis.size()+1)throw std::runtime_error("incomplete Frobenius splitting");
    nmod_poly_factor_swap(factors,cur);
    return true;
}
}
