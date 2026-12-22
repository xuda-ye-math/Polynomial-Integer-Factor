#include "common.hpp"
#include <memory>
#include <numeric>

namespace sp {

void modular_product(Poly& out,const fmpz_poly_struct* lifted,const slong* ids,
                     slong len,const Z& P){
    if(len==1){fmpz_poly_set(out,lifted+ids[0]);return;}
    slong m=len/2;
    Poly a,b;
    modular_product(a,lifted,ids,m,P);
    modular_product(b,lifted,ids+m,len-m,P);
    fmpz_poly_mul(out,a,b);fmpz_poly_scalar_smod_fmpz(out,out,P);
}

namespace {
// The nodes below the root are sufficient. Work over Z with one reduction
// after each product. A middle product evaluates the transposed maps.
struct Tree {
    std::vector<Poly> inner;
    const fmpz_poly_struct* leaves;
    const Z& P;
    Tree(const fmpz_poly_factor_t l,const Z& p):inner(2*l->num),leaves(l->p),P(p){
        build(0,l->num,0);
    }
    const fmpz_poly_struct* get(slong i,slong len,slong node)const{
        return len==1 ? leaves+i : &inner[node].a;
    }
    void build(slong i,slong len,slong node){
        if(len==1)return;
        slong m=len/2;
        build(i,m,node+1); build(i+m,len-m,node+2*m);
        if(node){
            auto& w=inner[node];
            fmpz_poly_mul(w,get(i,m,node+1),get(i+m,len-m,node+2*m));
            fmpz_poly_scalar_smod_fmpz(w,w,P);
        }
    }
    void descend(std::vector<Z>& v,const Poly& weights,slong i,slong len,slong node)const{
        if(len==1){
            auto* g=leaves+i; Z t;
            slong size=std::min(weights.a.length,g->length-1);
            for(slong j=0;j<size;++j){
                fmpz_mul_ui(t,g->coeffs+j+1,j+1);fmpz_addmul(v[i],t,weights.c(j));
            }
            fmpz_mod(v[i],v[i],P);return;
        }
        slong m=len/2;
        auto* a=get(i,m,node+1);
        auto* b=get(i+m,len-m,node+2*m);
        auto child=[&](const fmpz_poly_struct* sib,slong first,slong size,slong index){
            Poly rev,w;
            fmpz_poly_reverse(rev,sib,sib->length);
            fmpz_poly_mulmid(w,weights,rev,sib->length-1,a->length+b->length-2);
            fmpz_poly_scalar_smod_fmpz(w,w,P);
            descend(v,w,first,size,index);
        };
        child(b,i,m,node+1);child(a,i+m,len-m,node+2*m);
    }
    void pair(std::vector<Z>& v,const Local& L,const Poly& u) const{
        Poly weights;
        fmpz_poly_scalar_mul_fmpz(weights,u,L.lc());
        fmpz_poly_scalar_smod_fmpz(weights,weights,P);
        descend(v,weights,0,L.r(),0);
    }
};

void round_column(std::vector<Z>& v,const Z& P,slong s){
    Z half;fmpz_fdiv_q_2exp(half,P,1);
    for(auto& x:v){
        fmpz_mul_2exp(x,x,s);fmpz_add(x,x,half);fmpz_fdiv_q(x,x,P);
        fmpz_fdiv_r_2exp(x,x,s);
    }
}

slong root_exponent(const Local& L){
    slong e=0,lb=fmpz_bits(L.lc());
    for(slong j=1;j<=L.n();++j){
        slong diff=slong(fmpz_bits(L.f->coeffs+L.n()-j))-lb+1;
        if(diff>0)e=std::max(e,(diff+j-1)/j);
    }
    return e+1;
}

slong weight_bound(const Local& L,const Z& A,int kind,Z& bound){
    fmpz_mul_ui(bound,A,L.n());fmpz_mul_ui(bound,bound,L.n());
    if(kind==1) fmpz_mul_ui(bound,bound,L.n());
    if(kind==3){
        // If |f[n-j]/lc(f)| <= 2^(ej), every root has modulus <= 2^(e+1).
        // For a true block the next-to-leading CLD coefficient is bounded
        // by n*(|f[n-1]|+lc(f)*2^(e+1)).
        Z t,a;fmpz_mul_2exp(t,L.lc(),root_exponent(L));
        fmpz_abs(a,L.f->coeffs+L.n()-1);fmpz_add(t,t,a);fmpz_mul_ui(t,t,L.n());
        if(fmpz_cmp(t,bound)<0)fmpz_swap(t,bound);
    }
    if(kind==5||kind==7){
        const slong J=(kind==7?2:1)*std::max<slong>(2,std::bit_width(ulong(L.n()-1)));
        fmpz_mul_2exp(bound,L.lc(),root_exponent(L));
        fmpz_pow_ui(bound,bound,J);fmpz_mul_ui(bound,bound,2*L.n());
        if(kind==7)fmpz_mul_ui(bound,bound,J*32768);
    }
    return bound.bits();
}

// One additive column from adjacent power sums of the scaled roots.
// Both parities matter on symmetric inputs. Newton's identities use
// no division and are valid for every prime power.
void moments(std::vector<Z>& v,const Local& L,const fmpz_poly_factor_t lifted,
             const Z& u,const Z& P,bool mix_orders=false){
    const slong J=(mix_orders?2:1)*std::max<slong>(2,std::bit_width(ulong(L.n()-1)));
    std::vector<Z> pow(J+1),coef(J+1),scale(J+1);
    fmpz_one(scale[0]);
    for(slong k=1;k<=J;++k){
        fmpz_mul(scale[k],scale[k-1],L.lc());fmpz_mod(scale[k],scale[k],P);
    }
    for(slong i=0;i<L.r();++i){
        auto* g=lifted->p+i;
        slong m=g->length-1;
        for(slong k=1;k<=J;++k){
            if(k<=m){
                fmpz_mul(coef[k],g->coeffs+m-k,scale[k]);fmpz_mod(coef[k],coef[k],P);
                fmpz_mul_si(pow[k],coef[k],-k);
            }else fmpz_zero(pow[k]);
            for(slong j=1;j<=std::min(k-1,m);++j)
                fmpz_submul(pow[k],coef[j],pow[k-j]);
            fmpz_mod(pow[k],pow[k],P);
        }
        // One combined column. Each multiplier is at most 2^16.
        if(mix_orders){
            for(slong j=1;j<=J;++j)fmpz_addmul_ui(v[i],pow[j],1+(mix(j)&65535));
        }else fmpz_add(v[i],pow[J-1],pow[J]);
        fmpz_mul(v[i],v[i],u);fmpz_mod(v[i],v[i],P);
    }
}

// On |z|=R=2^e the next-to-leading term strictly dominates if
// |lc| R + A/(R-1) < |f[n-1]|. Thus at most one irreducible
// factor has a root outside. For every other factor g the scaled
// trace lc * sum_{g(alpha)=0} alpha is integral and bounded by n lc R.
bool exceptional_bound(const Local& L,const Z& A,Z& bound){
    const slong b=fmpz_bits(L.f->coeffs+L.n()-1);
    const slong e=A.bits()-b+3;
    if(slong(fmpz_bits(L.lc()))+e>b-2)return false;
    fmpz_mul_2exp(bound,L.lc(),e);fmpz_mul_ui(bound,bound,L.n());
    return true;
}

// Sparse one-column variants. These are optional preliminary trials.
// A trial with one coordinate gives the same containment inequality but
// need not have useful separation probability. We always retain dense retries.
void sparse(std::vector<Z>& v,const Local& L,const fmpz_poly_factor_t lifted,
            const Z& u,const Z& P,int kind){
    if(kind==5||kind==7){moments(v,L,lifted,u,P,kind==7);return;}
    if(kind==3||kind==4){
        // [x^(n-2)] D_i = m_i f[n-1] - lc(f)*F_i[m_i-1].
        for(slong i=0;i<L.r();++i){
            auto* g=lifted->p+i;slong m=g->length-1;
            if(kind==3)fmpz_mul_ui(v[i],L.f->coeffs+L.n()-1,m);
            fmpz_submul(v[i],L.lc(),g->coeffs+m-1);
            fmpz_mul(v[i],v[i],u);fmpz_mod(v[i],v[i],P);
        }
    } else{
        // [x^0] D_i. Prefix and suffix products need no inverses.
        Z pref,suffix(1);fmpz_mul(pref,u,L.lc());
        for(slong i=0;i<L.r();++i){
            auto* g=lifted->p+i;
            fmpz_mul(v[i],pref,g->coeffs+1);fmpz_mod(v[i],v[i],P);
            fmpz_mul(pref,pref,g->coeffs);fmpz_mod(pref,pref,P);
        }
        for(slong i=L.r()-1;i>=0;--i){
            fmpz_mul(v[i],v[i],suffix);fmpz_mod(v[i],v[i],P);
            fmpz_mul(suffix,suffix,lifted->p[i].coeffs);fmpz_mod(suffix,suffix,P);
        }
    }
}

bool matches(const Poly& g,const Ids& ids,const Local& L,ModPoly& a,ModPoly& b){
    slong m=0;nmod_poly_one(a);
    for(slong i:ids){
        m+=L.mod->p[i].length-1;
        nmod_poly_mul(a,a,L.mod->p+i);
    }
    if(g.degree()!=m || !fmpz_divisible(L.lc(),g.c(m)))return false;
    fmpz_poly_get_nmod_poly(b,g);
    if(b.a.length!=m+1)return false;
    nmod_poly_make_monic(b,b);
    return nmod_poly_equal(a,b);
}

// Leave the exceptional factor until last. Even if the trace happens
// to be small modulo S, guessing the last factor is safe: we check the
// exact quotient, image and positive leading coefficient afterwards.
slong missing(const Groups& groups,const std::vector<Z>& col,slong s,ulong tol){
    Z S,t;S.pow2(s);
    slong chosen=-1;
    for(size_t j=0;j<groups.size();++j){
        fmpz_zero(t);
        for(slong i:groups[j])fmpz_add(t,t,col[i]);
        fmpz_smod(t,t,S);fmpz_abs(t,t);
        if(fmpz_cmp_ui(t,tol?tol:groups[j].size()/2)>0)return j;
        if(chosen<0||groups[j].size()>groups[chosen].size())chosen=j;
    }
    return chosen;
}

bool certify(fmpz_poly_factor_t out,const Local& L,const fmpz_poly_factor_t lifted,
             const Z& P,const Z& height,const Groups& groups,const Run& run,slong skip,
             bool aggregated=false){
    if(groups.empty())return false;
    const size_t count=groups.size();
    for(const auto& g:groups){
        if(g.empty())return false;
        if(L.mult)for(slong i:g)if(L.power(i)!=L.power(g.front()))return false;
    }
    const bool plain=run.conf.mode==Mode::Paper || run.conf.mode==Mode::Base || run.conf.mode==Mode::Direct;
    if(!plain && count==1){
        // Adding the all-ones row preserves column classes and spans any
        // one omitted block indicator. One class proves irreducibility.
        fmpz_poly_factor_insert(out,L.f,L.power(0));return true;
    }
    std::vector<Poly> result(count);
    ModPoly a(L.p),b(L.p);
    Z sum,temp;
    slong remaining=3*L.n()+height.bits()+std::bit_width(ulong(L.n()));
    Poly product,buf;
    const bool tree=!plain && count>=8 && L.n()>=256 && large::multi::enabled("PRISM_TREE",true);
    fmpz_poly_one(product);
    for(size_t step=0;step<count;++step){
        size_t j=step;
        if(skip>=0 && j>=size_t(skip))j=step+1==count?skip:j+1;
        const Ids& g=groups[j];
        Poly& x=result[j];
        if(slong(j)==skip){
            if(tree)large::multi::balanced_product(product,result,skip);
            if(!fmpz_poly_divides(x,L.f,product))return false;
        }else{
            if(aggregated)fmpz_poly_set(x,lifted->p+j);
            else modular_product(x,lifted->p,g.data(),g.size(),P);
            if(!fmpz_is_one(L.lc())){
                fmpz_poly_scalar_mul_fmpz(x,x,L.lc());fmpz_poly_scalar_smod_fmpz(x,x,P);
                fmpz_poly_primitive_part(x,x);
            }
        }
        if(x.degree()<1 || fmpz_sgn(x.c(x.degree()))<=0)return false;
        if(!matches(x,g,L,a,b))return false;
        fmpz_zero(sum);
        for(slong i=0;i<x.a.length;++i){
            fmpz_abs(temp,x.c(i));fmpz_add(sum,sum,temp);
        }
        remaining-=sum.bits();if(remaining<0)return false;
        if(sum.bits()>4*(run.d+run.H)){
            fmpz_poly_height(temp,x);
            Z bound;bound.pow2(4*(run.d+run.H));
            if(fmpz_cmp(temp,bound)>0)return false;
        }
        if(!tree || slong(j)==skip) {
            fmpz_poly_mul(buf,product,x);fmpz_poly_swap(buf,product);
        }
    }
    if(tree && skip<0)large::multi::balanced_product(product,result,skip);
    if(!fmpz_poly_equal(product,L.f))return false;
    for(size_t j=0;j<count;++j)
        fmpz_poly_factor_insert(out,result[j],L.power(groups[j].front()));
    return true;
}

// One short projection can identify the partition before any individual
// factor can be reconstructed. Lift just the proposed products and recover
// the largest one by division. Failed verification discards the trial.
bool recover_groups(fmpz_poly_factor_t out,const Local& L,const Z& height,slong oldbits,
                    const Groups& groups,Run& run){
    if(groups.size()<2||groups.size()>size_t(std::max<slong>(2,L.r()/2)))return false;
    Ids sizes(groups.size());
    slong largest=0;
    for(size_t j=0;j<groups.size();++j){
        for(auto i:groups[j])sizes[j]+=L.mod->p[i].length-1;
        if(sizes[j]>sizes[largest])largest=j;
    }
    sizes[largest]=0;
    slong m=*std::max_element(sizes.begin(),sizes.end());
    slong bits=std::min<slong>(recovery(L,height),2+fmpz_bits(L.lc())+m*(root_exponent(L)+1));
    if(bits<oldbits||bits>=run.conf.max_bits)return false;
    ModFac sets;ModPoly w(L.p);
    for(const auto& g:groups){
        nmod_poly_one(w);
        for(slong i:g)nmod_poly_mul(w,w,L.mod->p+i);
        nmod_poly_factor_insert(sets,w,1);
    }
    if(size_t(sets.a.num)!=groups.size())throw std::runtime_error("noncoprime groups");
    Z Q;slong e=make_power(Q,L.p,bits);
    if(Q.bits()>run.conf.max_bits)return false;
    Fac whole;
    fmpz_poly_hensel_lift_once(whole,L.f,sets,e);
    ++run.st.lifts;++run.st.grouped;run.st.bits=std::max(run.st.bits,Q.bits());
    return certify(out,L,whole,Q,height,groups,run,largest,true);
}
}

void direct_column(std::vector<Z>& v,const Local& L,const fmpz_poly_factor_t lifted,
                   const Poly& u,const Z& P){
    Tree tree(lifted,P);tree.pair(v,L,u);
}

static void project_component(fmpz_poly_factor_t out,const Local& L,Run& run,int column){
    const auto& cfg=run.conf;
    auto& stats=run.st;
    const auto mode=cfg.mode;
    const bool fixed=mode==Mode::Paper;
    const bool fast=!fixed && mode!=Mode::Base && mode!=Mode::Direct;
    const slong n=L.n(),r=L.r();
    Z height;fmpz_poly_height(height,L.f);
    const slong k0=recovery(L,height);
    const slong s0=std::max<slong>(32,r*slong(std::bit_width(ulong(r-1)))+(r*r+63)/64);
    const slong full_s=256*r*(r+1);
    const __int128 full_k=(__int128)4096*n*(run.d+r*r+run.H);
    // A fast preliminary pass can try a sparse column. Inconclusive
    // projections always give way to the ordinary dense adaptive loop.
    bool preliminary=fast,retry=false;
    slong step=1;
    for(;;){
        if(run.expired())return;
        bool binary=preliminary && r<=std::min(cfg.split_limit,42);
        int kind=preliminary?column:1;
        slong s=fixed?full_s:std::min(full_s,step*s0);
        if(preliminary && binary)s=std::clamp<slong>(r+18+cfg.s_offset,32,60);
        else if(preliminary)s=std::max<slong>(32,s+cfg.s_offset);
        if(!kind){
            Z tmp;slong tracebits=weight_bound(L,height,3,tmp);
            kind=(tracebits+32<height.bits())?3:2;
        }
        Z bound;
        if(kind==4&&!exceptional_bound(L,height,bound))kind=3;
        if(kind!=4)weight_bound(L,height,kind,bound);
        slong extra=preliminary?(cfg.spare>=0?cfg.spare:(binary?16:48)):(r<32?32:64);
        // Exact acceptance remains unconditional even if a preliminary
        // modulus only suffices for detecting irreducibility.
        slong target=std::max<slong>(preliminary&&cfg.short_lift?1:k0,s+bound.bits()+3+extra);
        const bool scaled=binary&&kind!=1&&cfg.guard>0;
        if(scaled){
            s=62;
            target=bound.bits()+r+std::max(cfg.guard,5)+(retry?24:0);
        }
        __int128 want=fixed?full_k:std::min(full_k,(__int128)step*target);
        if(want>=cfg.max_bits){run.status=Status::Limit;return;}
        slong k=(slong)want;
        uint64_t t=run.tick();
        const bool reuse=preliminary && !retry && L.previous && slong(fmpz_bits(L.modulus))>k;
        Z P,limit;slong e=0;
        if(reuse)fmpz_set(P,L.modulus);
        else e=make_power(P,L.p,k);
        if(P.bits()>cfg.max_bits){run.status=Status::Limit;return;}
        stats.bits=std::max(stats.bits,P.bits());stats.s=std::max(stats.s,s);
        ulong radius=0;
        if(scaled){
            // Use u=1. The exact bound is SB/P + |C|/2 before
            // integer rounding, so a 62-bit fixed point column suffices.
            Z z;fmpz_mul_2exp(z,bound,s);fmpz_cdiv_q(z,z,P);
            radius=fmpz_get_ui(z)+r/2;
        }else{
            fmpz_fdiv_q_2exp(limit,P,s+2);fmpz_fdiv_q(limit,limit,bound);
            if(fmpz_cmp_ui(limit,2)<0)throw std::runtime_error("insufficient random range");
        }
        // Capping the sampling interval preserves all block-sum bounds.
        if(preliminary && limit.bits()>63)limit.pow2(62);
        Fac storage;
        if(!reuse){
            if(fixed)paper_lift(storage,L,P);
            else if(cfg.word_lifting && P.bits()<=64)word_lift(storage,L,e,fmpz_get_ui(P));
            else fmpz_poly_hensel_lift_once(storage,L.f,L.mod,e);
            ++stats.lifts;
        }
        const auto* lifted=reuse?L.previous:&storage.a;
        if(lifted->num!=r)throw std::runtime_error("wrong number of Hensel leaves");
        std::unique_ptr<Tree> tree;
        if(kind==1)tree=std::make_unique<Tree>(lifted,P);
        run.charge(stats.lift_ns,t);
        for(unsigned attempt=0;;++attempt){
            if(run.expired())return;
            ++stats.trials;
            t=run.tick();
            std::vector<Z> v(r);
            Z draw;
            if(kind==1){
                ++stats.dense;
                Poly u;
                for(slong j=0;j<n;++j){
                    run.rng.draw(draw,limit);fmpz_poly_set_coeff_fmpz(u,j,draw);
                }
                tree->pair(v,L,u);
            }else{
                if(kind==5||kind==7)++stats.moment;
                else if(kind==4)++stats.exceptional;
                else if(kind==3)++stats.trace;else ++stats.trailing;
                if(scaled)fmpz_one(draw);
                else do run.rng.draw(draw,limit);while(fmpz_is_zero(draw));
                sparse(v,L,lifted,draw,P,kind);
            }
            round_column(v,P,s);
            run.charge(stats.project_ns,t);t=run.tick();
            Groups groups;
            if(binary)groups=binary_groups(v,s,kind==4,radius,cfg.balance);
            else { if(std::getenv("PRISM_TRACE_REDUCE"))fprintf(stderr,"projection seed=%lu degree=%ld leaves=%ld bits=%ld\n",(ulong)run.conf.seed,(slong)n,(slong)r,(slong)s); groups=gram_groups(v,s,run,fixed,kind==4); }
            if(binary)++stats.subset_filter;
            run.charge(stats.reduce_ns,t);t=run.tick();
            slong skip=kind==4&&groups.size()>1?missing(groups,v,s,radius):-1;
            if((kind==5||kind==7) && groups.size()>1){
                skip=0;
                for(size_t i=1;i<groups.size();++i)
                    if(groups[i].size()>groups[skip].size())skip=i;
            }
            bool ok=certify(out,L,lifted,P,height,groups,run,skip);
            if(!ok && preliminary && cfg.grouped_lift && kind!=4 && P.bits()<k0)
                ok=recover_groups(out,L,height,P.bits(),groups,run);
            run.charge(stats.check_ns,t);
            if(ok)return;
            if(preliminary || (attempt==1 && (k<full_k||s<full_s)))break;
        }
        if(scaled&&!retry&&kind==4){retry=true;continue;}
        if(preliminary)preliminary=false;
        else if(k<full_k||s<full_s)step*=2;
    }
}

void project_factor(fmpz_poly_factor_t out,const Local& L,Run& run){
    int c=run.conf.column;
    if(c==6){
        // Avoid linear traces when many local factors have low degree
        // and the next-to-leading coefficient is small.
        Z A,B;fmpz_poly_height(A,L.f);
        c=4;
        if(!exceptional_bound(L,A,B) && L.r()>=6 && L.n()<=2*L.r()
           && L.n()>L.r() && slong(fmpz_bits(L.f->coeffs+L.n()-1))<16+A.bits()/L.n())
            c=5;
    }
    if(c==5 && run.conf.center){
        Z a,b,C;fmpz_mul_ui(b,L.lc(),L.n());fmpz_neg(a,L.f->coeffs+L.n()-1);
        fmpz_ndiv_qr(C,a,a,b);
        if(C.bits()>=6 && (C.bits()-3)*L.n()<=run.H){
            Poly centered;fmpz_poly_taylor_shift(centered,L.f,C);
            if(height_bits(centered)+16<height_bits(L.f)){
                ModFac images;nmod_poly_factor_set(images,L.mod);
                const ulong shift=fmpz_fdiv_ui(C,L.p);
                for(slong i=0;i<images.a.num;++i){
                    auto* g=images.a.p+i;nmod_poly_taylor_shift(g,g,shift);
                }
                Local M{centered,images,L.p,L.exp,L.mult};Fac f;
                project_component(f,M,run,c);
                if(run.status!=Status::Ok)return;
                fmpz_neg(C,C);
                for(slong i=0;i<f.a.num;++i){
                    auto* g=f.a.p+i;fmpz_poly_taylor_shift(g,g,C);
                    fmpz_poly_factor_insert(out,g,f.a.exp[i]);
                }
                return;
            }
        }
    }
    project_component(out,L,run,c);
}
}
