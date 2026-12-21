#include "common.hpp"
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>
#include <memory>
#include <numeric>

// Independent paths corresponding to the Julia adaptive/full-precision
// prototype. They never supply results to a timed engineering branch.
namespace sp {
namespace {
struct Ring {
    fmpz_mod_ctx_struct a;
    explicit Ring(const Z& q){fmpz_mod_ctx_init(&a,q);}
    Ring(const Ring&)=delete;
    ~Ring(){fmpz_mod_ctx_clear(&a);}
    operator const fmpz_mod_ctx_struct*() const{return &a;}
};
struct Residue {
    const Ring& ctx;
    fmpz_mod_poly_struct a;
    explicit Residue(const Ring& m):ctx(m){fmpz_mod_poly_init(&a,m);}
    Residue(const Ring& m,const Poly& f):Residue(m){fmpz_mod_poly_set_fmpz_poly(&a,f,m);}
    Residue(const Residue&)=delete;
    ~Residue(){fmpz_mod_poly_clear(&a,ctx);}
    operator fmpz_mod_poly_struct*(){return &a;}
    void lift(Poly& out)const{fmpz_mod_poly_get_fmpz_poly(out,&a,ctx);}
};

struct Congruence {
    Poly residue;
    Z modulus;
};
Congruence crt(std::vector<Congruence>& v,size_t left,size_t right){
    if(left+1==right)return std::move(v[left]);
    size_t mid=(left+right)/2;
    auto a=crt(v,left,mid),b=crt(v,mid,right);
    Z inv;
    if(!fmpz_invmod(inv,a.modulus,b.modulus))throw std::runtime_error("CRT inverse");
    Poly d;
    fmpz_poly_sub(d,b.residue,a.residue);
    fmpz_poly_scalar_mul_fmpz(d,d,inv);fmpz_poly_scalar_mod_fmpz(d,d,b.modulus);
    fmpz_poly_scalar_addmul_fmpz(a.residue,d,a.modulus);
    fmpz_mul(a.modulus,a.modulus,b.modulus);
    return a;
}

// All leaf residues come from one product tree. Retain the images with
// minimum gcd degree, scaled by the leading coefficient of F0.
struct Remainders {
    slong d,t;
    std::vector<Z> moduli;
    std::vector<Congruence> keep;
    explicit Remainders(slong degree,slong k):d(degree),t(d),moduli(2*k){}
    void build(const std::vector<ulong>& primes,slong start,slong length,slong pos){
        if(length==1){fmpz_set_ui(moduli[pos],primes[start]);return;}
        const slong half=length/2;
        build(primes,start,half,pos+1);build(primes,start+half,length-half,pos+2*half);
        fmpz_mul(moduli[pos],moduli[pos+1],moduli[pos+2*half]);
    }
    void reduce(const Poly& F0,const Poly& derivative,slong length,slong pos){
        const Z& M=moduli[pos];
        if(length==1){
            ulong p=fmpz_get_ui(M);
            if(d%p==0)return;
            ModPoly a(p),b(p),g(p);
            fmpz_poly_get_nmod_poly(a,F0);
            if(a.a.length!=d+1)return;
            fmpz_poly_get_nmod_poly(b,derivative);
            nmod_poly_gcd(g,a,b);
            if(g.a.length-1<t){t=g.a.length-1;keep.clear();}
            if(g.a.length-1==t){
                nmod_poly_scalar_mul_nmod(g,g,a.a.coeffs[d]);
                auto& item=keep.emplace_back();
                fmpz_poly_set_nmod_poly_unsigned(item.residue,g);item.modulus=M;
            }
            return;
        }
        Poly f,g;
        fmpz_poly_scalar_mod_fmpz(f,F0,M);
        fmpz_poly_scalar_mod_fmpz(g,derivative,M);
        const slong half=length/2;
        reduce(f,g,half,pos+1);reduce(f,g,length-half,pos+2*half);
    }
};
bool divides_mod(Poly& out,const Poly& f,const Residue& divisor,const Z& Q,const Ring& ring){
    Residue F(ring,f),q(ring),r(ring);
    fmpz_mod_poly_divrem(q,r,F,&divisor.a,ring);
    if(r.a.length)return false;
    q.lift(out);fmpz_poly_scalar_smod_fmpz(out,out,Q);
    return true;
}
bool product_is(const Poly& a,const Poly& b,const Poly& target){
    Poly t;fmpz_poly_mul(t,a,b);return fmpz_poly_equal(t,target);
}
ulong sample(RNG& rng,ulong n){
    const ulong cutoff=(-n)%n;
    ulong x;do{x=n_randlimb(rng.state);}while(x<cutoff);
    return x%n;
}
ulong paper_squarefree(Poly& f,const Poly& F0,Run& run){
    const slong h=run.H+run.d;
    const __int128 need=(__int128)1024*run.d*h;
    if(need>run.conf.max_primes){run.status=Status::Limit;return 0;}
    const slong count=need,k=64*h;
    Poly D;fmpz_poly_derivative(D,F0);
    std::vector<ulong> table(count);
    n_primes_t primes;n_primes_init(primes);
    for(slong i=0;i<count;++i)table[i]=n_primes_next(primes);
    n_primes_clear(primes);
    Z limit;limit.pow2(4*h);
    while(!run.expired()){
        for(slong j=0;j<k;++j)std::swap(table[j],table[j+sample(run.rng,count-j)]);
        Remainders tree(run.d,k);tree.build(table,0,k,0);tree.reduce(F0,D,k,0);
        if(tree.keep.empty())continue;
        const ulong q=fmpz_get_ui(tree.keep[0].modulus);
        auto result=crt(tree.keep,0,tree.keep.size());
        if(result.modulus.bits()<=12*h)continue;
        Poly G,V;
        fmpz_poly_scalar_smod_fmpz(G,result.residue,result.modulus);
        fmpz_poly_primitive_part(G,G);
        if(G.degree()!=tree.t||!fmpz_fdiv_ui(G.c(tree.t),q))continue;
        Z Q;make_power(Q,q,12*h+(q==2));
        Ring ring(Q);Residue div(ring,G);
        if(!divides_mod(f,F0,div,Q,ring)||!divides_mod(V,D,div,Q,ring))continue;
        Z a;bool ok=true;
        for(Poly* part:{&G,&f,&V}){
            fmpz_poly_height(a,*part);
            if(fmpz_cmp(a,limit)>0){ok=false;break;}
        }
        if(ok && product_is(G,f,F0)&&product_is(G,V,D))return q;
    }
    return 0;
}

// Store each distinct-degree product with the common degree in the
// exponent field. For the adaptive path, use FLINT above degree 95
// after the first two Frobenius gcds, as in the Julia implementation.
bool degree_products(ModFac& groups,const Poly& f,ulong p,bool adaptive){
    ModPoly a(p),x(p),w(p),v(p),g(p);
    fmpz_poly_get_nmod_poly(a,f);
    if(a.a.length!=f.a.length||!nmod_poly_is_squarefree(a))return false;
    nmod_poly_make_monic(a,a);
    nmod_poly_set_coeff_ui(x,1,1);nmod_poly_set(w,x);
    for(slong j=1;a.a.length>2*j;++j){
        if(adaptive && j==3 && a.a.length>96){
            ModFac batched;
            Ids deg(a.a.length);auto* data=deg.data();
            nmod_poly_factor_distinct_deg(batched,a,&data);
            Ids order(batched.a.num);std::iota(order.begin(),order.end(),0);
            std::sort(order.begin(),order.end(),[&](slong l,slong r){return deg[l]<deg[r];});
            for(slong i:order)nmod_poly_factor_insert(groups,batched.a.p+i,deg[i]);
            return true;
        }
        nmod_poly_rem(v,w,a);nmod_poly_powmod_ui_binexp(w,v,p,a);
        nmod_poly_sub(v,w,x);nmod_poly_gcd(g,a,v);
        if(!nmod_poly_is_one(g)){
            nmod_poly_factor_insert(groups,g,j);
            nmod_poly_div(v,a,g);nmod_poly_swap(a,v);
        }
    }
    if(a.a.length>1)nmod_poly_factor_insert(groups,a,a.a.length-1);
    return true;
}
slong group_count(const ModFac& groups){
    slong r=0;
    for(slong i=0;i<groups.a.num;++i)r+=(groups.a.p[i].length-1)/groups.a.exp[i];
    return r;
}
void trace_split(ModFac& leaves,const ModFac& groups,Run& run){
    for(slong j=0;j<groups.a.num;++j){
        const auto* a=groups.a.p+j;
        const slong d=groups.a.exp[j],n=a->length-1;
        const ulong p=a->mod.n;
        ModFac pieces;nmod_poly_factor_insert(pieces,a,1);
        while(pieces.a.num<n/d){
            if(run.expired())return;
            ModPoly w(p),v(p),t(p),minus(p),plus(p),g(p);
            for(slong i=0;i<n;++i)nmod_poly_set_coeff_ui(w,i,sample(run.rng,p));
            nmod_poly_set(v,w);
            for(slong i=1;i<d;++i){
                nmod_poly_powmod_ui_binexp(t,w,p,a);nmod_poly_swap(w,t);
                nmod_poly_add(v,v,w);
            }
            if(p!=2){nmod_poly_powmod_ui_binexp(t,v,(p-1)/2,a);nmod_poly_swap(t,v);}
            nmod_poly_sub_ui(minus,v,1);nmod_poly_add_ui(plus,v,1);
            ModFac next;
            for(slong i=0;i<pieces.a.num;++i){
                for(auto* test:{&v.a,&minus.a,&plus.a}){
                    if(test==&plus.a && p==2)continue;
                    nmod_poly_gcd(g,pieces.a.p+i,test);
                    if(g.a.length>1)nmod_poly_factor_insert(next,g,1);
                }
            }
            nmod_poly_factor_swap(pieces,next);
        }
        if(pieces.a.num!=n/d)throw std::runtime_error("trace splitting failed");
        nmod_poly_factor_concat(leaves,pieces);
    }
}
}

void prototype(fmpz_poly_factor_t out,const fmpz_poly_t F,Run& run){
    fmpz_poly_content(&out->c,F);
    if(fmpz_sgn(fmpz_poly_lead(F))<0)fmpz_neg(&out->c,&out->c);
    if(F->length<=1)return;
    const bool full=run.conf.mode==Mode::Paper;
    Poly F0,f;
    fmpz_poly_scalar_divexact_fmpz(F0,F,&out->c);
    ulong p=run.conf.prime;
    if(p && !n_is_prime(p)){run.status=Status::BadPrime;return;}
    if(full){
        ulong obtained=paper_squarefree(f,F0,run);
        if(run.status!=Status::Ok)return;
        if(!p)p=obtained;
    }else fmpz_poly_squarefree_part(f,F0);
    ModFac best,leaves;
    if(p){
        if(!degree_products(best,f,p,!full)){run.status=Status::BadPrime;return;}
    }else{
        slong best_r=f.degree()+1;
        int count=0;
        for(ulong q=2;count<3;q=n_nextprime(q,0)){
            if(run.expired())return;
            ModFac groups;
            if(!degree_products(groups,f,q,true))continue;
            ++count;slong r=group_count(groups);
            if(r<best_r){
                p=q;best_r=r;nmod_poly_factor_swap(groups,best);
                if(r==1)break;
            }
        }
    }
    trace_split(leaves,best,run);
    if(run.status!=Status::Ok)return;
    if(!leaves.a.num||leaves.a.num!=group_count(best))throw std::runtime_error("local count");
    Ids mult(leaves.a.num,1);
    if(full||f.degree()!=F0.degree()){
        ModPoly rest(p);fmpz_poly_get_nmod_poly(rest,F0);
        for(slong i=0;i<leaves.a.num;++i){
            mult[i]=nmod_poly_remove(rest,leaves.a.p+i);
            if(mult[i]<=0)throw std::runtime_error("missing local factor");
        }
        if(rest.a.length!=1)throw std::runtime_error("local multiplicity error");
    }
    Local L{f,leaves,p,1,mult.data()};
    record_local(L,run);
    if(L.r()==1){fmpz_poly_factor_insert(out,f,mult[0]);return;}
    ++run.st.branches;
    uint64_t t=run.tick();project_factor(out,L,run);run.charge(run.st.core_ns,t);
}

namespace {
struct ProductNode {
    ModPoly product;
    std::unique_ptr<ProductNode> left,right;
    ProductNode(const Local& L,slong start,slong len):product(L.p){
        if(len==1)nmod_poly_set(product,L.mod->p+start);
        else{
            slong m=(len+1)/2;
            left=std::make_unique<ProductNode>(L,start,m);
            right=std::make_unique<ProductNode>(L,start+m,len-m);
            nmod_poly_mul(product,left->product,right->product);
        }
    }
};

void child_pair(Poly& a,Poly& b,const Poly& target,const ProductNode& node,const std::vector<Z>& steps){
    ulong p=node.product.a.mod.n;
    auto* left=&node.left->product.a;
    auto* right=&node.right->product.a;
    ModPoly D(p),V(p),W(p);
    nmod_poly_xgcd(D,W,V,left,right);
    if(!nmod_poly_is_one(D))throw std::runtime_error("noncoprime children");
    Poly v,w;
    fmpz_poly_set_nmod_poly_unsigned(a,left);fmpz_poly_set_nmod_poly_unsigned(b,right);
    fmpz_poly_set_nmod_poly_unsigned(v,V);fmpz_poly_set_nmod_poly_unsigned(w,W);
    for(size_t k=0;k<steps.size();++k){
        Ring M(steps[k]);
        Residue x(M,a),y(M,b),u(M,v),z(M,w),T(M,target),E(M),A(M),B(M),temp(M),two(M);
        fmpz_mod_poly_mul(temp,x,y,M);fmpz_mod_poly_sub(E,T,temp,M);
        fmpz_mod_poly_mul(temp,E,u,M);fmpz_mod_poly_rem(A,temp,x,M);fmpz_mod_poly_add(A,A,x,M);
        fmpz_mod_poly_mul(temp,E,z,M);fmpz_mod_poly_rem(B,temp,y,M);fmpz_mod_poly_add(B,B,y,M);
        A.lift(a);B.lift(b);
        if(k+1==steps.size())break;
        fmpz_mod_poly_set_coeff_ui(two,0,2,M);
        fmpz_mod_poly_mul(temp,B,u,M);fmpz_mod_poly_sub(E,two,temp,M);
        fmpz_mod_poly_mul(temp,E,u,M);fmpz_mod_poly_rem(T,temp,A,M);T.lift(v);
        fmpz_mod_poly_mul(temp,A,z,M);fmpz_mod_poly_sub(E,two,temp,M);
        fmpz_mod_poly_mul(temp,E,z,M);fmpz_mod_poly_rem(T,temp,B,M);T.lift(w);
    }
}
void descend(fmpz_poly_factor_t out,const ProductNode& node,const Poly& target,
             const Z& P,const std::vector<Z>& steps){
    if(!node.left){
        auto* leaf=out->p+out->num;
        fmpz_poly_scalar_smod_fmpz(leaf,target,P);
        out->exp[out->num++]=1;
        return;
    }
    Poly a,b;
    child_pair(a,b,target,node,steps);
    descend(out,*node.left,a,P,steps);descend(out,*node.right,b,P,steps);
}
}

void paper_lift(fmpz_poly_factor_t out,const Local& L,const Z& P){
    ProductNode root(L,0,L.r());
    Z q,inv;
    fmpz_set_ui(q,L.p);
    std::vector<Z> steps;
    while(fmpz_cmp(q,P)<0){
        fmpz_mul(q,q,q);
        if(fmpz_cmp(q,P)>0)q=P;
        steps.push_back(q);
    }
    if(!fmpz_invmod(inv,L.lc(),P))throw std::runtime_error("bad prime in lift");
    Poly target;
    fmpz_poly_scalar_mul_fmpz(target,L.f,inv);
    fmpz_poly_scalar_mod_fmpz(target,target,P);
    fmpz_poly_factor_fit_length(out,L.r());
    out->num=0;
    descend(out,root,target,P,steps);
}
}
