#include "batch.hpp"
#include <optional>
#include <flint/nmod.h>
#include <flint/fmpq.h>
#include <flint/fmpq_vec.h>
namespace sp {
static Groups accelerated_rows(const std::vector<Z>& col,slong s,Run& run,bool fixed,bool asymmetric){
    if(large::active.proof && !fixed && (run.conf.mode==Mode::Eng||run.conf.mode==Mode::Eng3)){
        auto result=large::fast_rows({col},s,asymmetric,run);
        if(!result.empty() && result.size()<col.size())return result;
        ++large::trace.reverted;
    }
    return gram_groups(col,s,run,fixed,asymmetric);
}
}
// Reuse the frozen lifting, exact reconstruction and retry paths. The change
// of name affects only the function defined at the end of projection.cpp.
#define project_factor frozen_projection
#define fmpz_poly_hensel_lift_once sp::large::lift
#define gram_groups accelerated_rows
#include "../src/projection.cpp"
#undef gram_groups
#undef project_factor
#undef fmpz_poly_hensel_lift_once

namespace sp::large {

static void charge(slong& total,Run& run,uint64_t start){
    if(run.conf.detailed)total+=slong(now()-start);
}

// If the image splits completely, try to reconstruct the individual
// linear factors from their traces. The height estimate is speculative.
// Acceptance requires a full product of primitive linear polynomials.
static bool linear_factors(fmpz_poly_factor_t out,const Local& L,Run& run){
    const slong n=L.n();
    if(n<4 || L.r()!=n || fmpz_is_one(L.lc()))return false;
    const slong h=height_bits(L.f);
    const slong bits=2*((h+n-1)/n)+18;
    if(bits>run.conf.max_bits || bits>32768)return false;
    const auto start=run.tick();
    Z P,a;
    slong e=make_power(P,L.p,bits);
    if(P.bits()>run.conf.max_bits)return false;
    Fac lifted;
    if(P.bits()<=64)word_lift(lifted,L,e,fmpz_get_ui(P));
    else large::lift(lifted,L.f,L.mod,e);
    ++run.st.lifts;run.st.bits=std::max(run.st.bits,P.bits());
    run.charge(run.st.lift_ns,start);
    auto t=run.tick();
    struct Roots {
        slong count;
        fmpq* data;
        ~Roots(){_fmpq_vec_clear(data,count);}
    } roots{n,_fmpq_vec_init(n)};
    for(slong i=0;i<n;++i){
        fmpz_neg(a,lifted.a.p[i].coeffs);fmpz_mod(a,a,P);
        if(!fmpq_reconstruct_fmpz(roots.data+i,a,P) ||
           !fmpq_is_canonical(roots.data+i) || fmpz_sgn(fmpq_denref(roots.data+i))<=0){
            run.charge(run.st.project_ns,t);return false;
        }
    }
    run.charge(run.st.project_ns,t);
    t=run.tick();
    Poly product,g;
    fmpz_poly_product_roots_fmpq_vec(product,roots.data,n);
    bool ok=fmpz_poly_equal(product,L.f);
    if(ok){
        for(slong i=0;i<n;++i){
            fmpz_neg(a,fmpq_numref(roots.data+i));
            fmpz_poly_set_coeff_fmpz(g,0,a);
            fmpz_poly_set_coeff_fmpz(g,1,fmpq_denref(roots.data+i));
            fmpz_poly_factor_insert(out,g,L.exp);
        }
        trace.singles+=n;
    }
    run.charge(run.st.check_ns,t);
    return ok;
}

// Trial with one candidate for each leaf. A successful product also proves
// irreducibility of every factor by reduction at the same good prime.
static bool try_leaves(fmpz_poly_factor_t out,const Local& L,Run& run){
    if(L.r()!=L.n() && (active.units==1 || L.n()>3*L.r()))return false;
    Z height;fmpz_poly_height(height,L.f);
    if(slong(fmpz_bits(L.lc()))>58)return false;
    const auto t=run.tick();
    Z P;slong e=1;
    if(L.p>32768 && L.r()==L.n() && active.units<3)fmpz_set_ui(P,L.p);
    else{
        ulong power=L.p;
        while(power<=std::numeric_limits<ulong>::max()/L.p){power*=L.p;++e;}
        fmpz_set_ui(P,power);
    }
    if(P.bits()>run.conf.max_bits)return false;
    Fac lifted;
    if(e==1){
        fmpz_poly_factor_fit_length(lifted,L.r());
        for(slong i=0;i<L.r();++i){
            fmpz_poly_set_nmod_poly(lifted.a.p+i,L.mod->p+i);lifted.a.exp[i]=1;
        }
        lifted.a.num=L.r();
    }else word_lift(lifted,L,e,fmpz_get_ui(P));
    run.st.lifts+=e>1;run.st.bits=std::max(run.st.bits,P.bits());
    run.charge(run.st.lift_ns,t);
    Groups single;
    for(slong i=0;i<L.r();++i)single.push_back({i});
    const auto begin=run.tick();
    bool success=certify(out,L,lifted,P,height,single,run,-1);
    run.charge(run.st.check_ns,begin);
    if(success)trace.singles+=L.r();
    return success;
}

// A degree profile with all local factors of degree one or two cannot
// improve on r<=n/2. Recognize it without splitting the equal-degree part.
static bool short_orbits(const nmod_poly_t f,ulong p){
    if(p>1000000000UL)return false;
    ModPoly x(p),y(p);
    nmod_poly_set_coeff_ui(x,1,1);
    nmod_poly_powmod_ui_binexp(y,x,p*p,f);
    return nmod_poly_equal(x,y);
}

static bool equal_traces(const nmod_poly_factor_struct* mod){
    for(slong i=0;i<mod->num;++i)
        if(mod->p[i].length!=3||mod->p[i].coeffs[1]!=mod->p[0].coeffs[1])return false;
    return true;
}

static bool few_terms(const Local& L){
    if(L.n()<8)return false;
    int count=0;
    for(slong i=0;i<=L.n();++i)
        if(!fmpz_is_zero(L.f->coeffs+i) && ++count>6)return false;
    return true;
}

// A tie can be useful when every quadratic has the same trace and
// reflection fixes every leaf. Never transfer Hensel data between primes.
static ulong choose(ModFac& best,const Local& L,Run& run){
    ulong chosen=L.p;
    slong r=L.r();
    if(!active.probes || L.mult || L.previous)return chosen;
    // Large orbits do not rule out an expensive lattice. In this range
    // look at small primes first, even with an uneven degree profile.
    bool deep=active.feature(10) && r>=68 && L.n()>3*r;
    if(deep && active.feature(17) && r<144 && fmpz_is_one(L.lc())){
        // A mixture of many distinct degrees often admits a much
        // cheaper split by recovering small rational factors first.
        slong distinct[5],count=0;
        for(slong i=0;i<r && count<5;++i){
            const slong len=L.mod->p[i].length;
            if(std::find(distinct,distinct+count,len)==distinct+count)
                distinct[count++]=len;
        }
        if(count>=5)deep=false;
    }
    const bool sparse=active.adaptive>=8 && r>=14 && few_terms(L);
    if(r<active.threshold && !sparse)return chosen;
    const bool leading=sparse || (active.adaptive>=4 && L.n()<=512 &&
        slong(fmpz_bits(L.f->coeffs+L.n()-1))>std::max<slong>(48,run.H*3/5));
    if(!deep && !leading && active.adaptive && (L.n()>3*r || (r<L.n() && L.n()<2*r)))return chosen;
    if(!deep && !leading && active.adaptive>=2 && L.n()>2*r){
        for(slong i=1;i<r;++i)if(L.mod->p[i].length!=L.mod->p[0].length)return chosen;
    }
    bool flat=active.adaptive>=2 && equal_traces(L.mod);
    auto start=run.tick();
    const ulong span=sparse?23:std::max<ulong>(64,L.n());
    ulong p=deep?2:n_nextprime(span+mix(run.conf.seed)%span,1);
    for(int tried=0,accepted=0;tried<4*active.probes+(deep?16:3) && accepted<active.probes;
            ++tried,p=n_nextprime(p,1)){
        if(run.expired())break;
        if(p==L.p||!fmpz_fdiv_ui(L.f->coeffs,p)||!fmpz_fdiv_ui(L.lc(),p))continue;
        ModPoly f(p);
        fmpz_poly_get_nmod_poly(f,L.f);
        if(!squarefree(f))continue;
        ++accepted;++trace.probed;
        if(!flat && 2*r<=L.n() && 3*r>=L.n() && short_orbits(f,p)){
            ++trace.discarded;
            if(trace.discarded>=2)break;
            continue;
        }
        ModFac trial;
        if(sparse && !deep && small_factor(trial,f))++trace.packed;
        else nmod_poly_factor(trial,f);
        if(trial.a.num<r||(flat && trial.a.num==r && !equal_traces(trial))){
            chosen=p;r=trial.a.num;
            nmod_poly_factor_set(best,trial);
            if(r<(sparse?10:active.threshold)||r<=2||flat)break;
        }
    }
    charge(trace.prime_ns,run,start);
    if(chosen!=L.p)++trace.changed;
    return chosen;
}

static Groups classes(Mat& B,slong take,slong r){
    Groups result;
    for(slong j=0;j<r;++j){
        bool added=false;
        for(auto& g:result){
            bool eq=true;
            for(slong i=0;i<take;++i)if(!fmpz_equal(B.at(i,g.front()),B.at(i,j))){eq=false;break;}
            if(eq){g.push_back(j);added=true;break;}
        }
        if(!added)result.push_back({j});
    }
    return result;
}

// Projection of the retained rows into the original r coordinates. If
// dependent, HNF discards only zero rows, preserving the integer span.
static Basis next_basis(Mat& B,slong take,slong r,int w){
    if(!take||take>=r)return {};
    auto U=std::make_unique<Mat>(take,r);
    for(slong i=0;i<take;++i)for(slong j=0;j<r;++j)
        fmpz_tdiv_q_2exp(U->at(i,j),B.at(i,j),w);
    if(fmpz_mat_rank(*U)==take)return U;
    Mat H(take,r);
    fmpz_mat_hnf(H,*U);
    while(take && fmpz_mat_is_zero_row(H,take-1))--take;
    if(!take)return {};
    U=std::make_unique<Mat>(take,r);
    for(slong i=0;i<take;++i)for(slong j=0;j<r;++j)
        fmpz_set(U->at(i,j),H.at(i,j));
    return U;
}

static slong verify(Mat& B,const Columns& cols,slong s,slong w,const Z& bound,
                    Mat* prior,Mat* change,Mat* original){
    const slong r=cols.front().size(),k=cols.size(),m=B.a.r,h=m-k;
    Z z;
    if(prior){
        Mat check(m,r+k);
        fmpz_mat_mul(check,*change,*original);
        if(!fmpz_mat_equal(check,B))throw std::runtime_error("invalid change of basis");
    }else{
        for(slong i=0;i<m;++i){
            for(slong j=0;j<r;++j)if(w && (fmpz_get_ui(B.at(i,j))&((1UL<<w)-1)))
                throw std::runtime_error("nonintegral projection");
            for(slong a=0;a<k;++a){
                fmpz_neg(z,B.at(i,r+a));fmpz_mul_2exp(z,z,w);
                for(slong j=0;j<r;++j)fmpz_addmul(z,B.at(i,j),cols[a][j]);
                fmpz_fdiv_r_2exp(z,z,s+w);
                if(!fmpz_is_zero(z))throw std::runtime_error("column mismatch");
            }
        }
    }
    Mat G(m,m);
    fmpz_mat_gram(G,B);
    Z den,prev(1),square(1);
    if(prior){
        Mat gram(h,h);
        fmpz_mat_gram(gram,*prior);fmpz_mat_det(square,gram);
    }
    fmpz_mul_2exp(square,square,2*(k*s+h*w));
    Ids perm(m);
    std::iota(perm.begin(),perm.end(),0);
    if(fmpz_mat_fflu(G,den,perm.data(),G,1)!=m || !fmpz_equal(den,square) ||
            !std::is_sorted(perm.begin(),perm.end()))
        throw std::runtime_error("batch determinant mismatch");
    slong take=0;
    for(slong j=0;j<m;++j){
        fmpz_mul(z,prev,bound);
        if(fmpz_cmp(G.at(j,j),z)<=0)take=j+1;
        fmpz_set(prev,G.at(j,j));
    }
    return take;
}

// Start with U=I. At later stages the rows of U span every required
// indicator over Z. Each column is rounded independently modulo 2^s.
Groups lattice(const Columns& cols,slong s,bool exceptional,
                      Run& run,Basis& prior,bool retain){
    if(active.proof&&!prior&&!retain){
        auto g=fast_rows(cols,s,exceptional,run);
        if(!g.empty() && g.size()<cols.front().size())return g;
        ++trace.reverted;
    }
    const slong r=cols.front().size(),k=cols.size(),h=prior?prior->a.r:r,m=h+k;
    const int w=std::clamp(run.conf.weight,0,12);
    Mat B(m,r+k);
    for(slong i=0;i<h;++i){
        if(prior){
            for(slong j=0;j<r;++j)fmpz_mul_2exp(B.at(i,j),prior->at(i,j),w);
            for(slong a=0;a<k;++a){
                for(slong j=0;j<r;++j)fmpz_addmul(B.at(i,r+a),prior->at(i,j),cols[a][j]);
                fmpz_fdiv_r_2exp(B.at(i,r+a),B.at(i,r+a),s);
            }
        }else{
            fmpz_set_ui(B.at(i,i),1UL<<w);
            for(slong a=0;a<k;++a)fmpz_set(B.at(i,r+a),cols[a][i]);
        }
    }
    Z S;S.pow2(s);
    for(slong a=0;a<k;++a)fmpz_set(B.at(h+a,r+a),S);
    Basis change,original;
    if(prior){
        change=std::make_unique<Mat>(m,m);fmpz_mat_one(*change);
        original=std::make_unique<Mat>(m,r+k);fmpz_mat_set(*original,B);
    }
    const slong len=exceptional?r:r/2;
    Z bound(len/2);
    fmpz_mul(bound,bound,bound);fmpz_mul_ui(bound,bound,k);
    fmpz_add_ui(bound,bound,ulong(len)<<(2*w));
    auto t=run.tick();
    fmpz_lll_t ctx;
    fmpz_lll_context_init(ctx,run.conf.delta,0.51,Z_BASIS,APPROX);
    if(std::getenv("PRISM_TRACE_REDUCE"))fprintf(stderr,"LLL batch seed=%lu leaves=%ld bits=%ld\n",(ulong)run.conf.seed,(slong)r,(slong)s);
    ++run.st.lll;
    fmpz_mat_struct* trans=change?&change->a:nullptr;
    int res=run.conf.removal==2?fmpz_lll_d_with_removal_knapsack(B,trans,bound,ctx):
            run.conf.removal==1?fmpz_lll_d_with_removal(B,trans,bound,ctx):
            fmpz_lll_d(B,trans,ctx);
    charge(trace.lll_ns,run,t);
    if(res<0){prior.reset();return {};}
    t=run.tick();
    slong take=verify(B,cols,s,w,bound,prior.get(),change.get(),original.get());
    if(!trace.batches)trace.first_rank=take;
    ++trace.batches;trace.last_rank=take;
    auto groups=classes(B,take,r);
    if(retain)prior=next_basis(B,take,r,w);
    charge(trace.proof_ns,run,t);
    return groups;
}

// For the monic lifted polynomial G write t_j for the sum of the j-th
// powers of its roots. Newton's identities compute t_j over Z/PZ without
// division. At infinity f G'/G has coefficients sum f[n-j+a] t_a,
// with t_0=deg G. Alternatively, use lambda^j t_j for small roots.
Columns newton(const Local& L,const fmpz_poly_factor_t leaves,
                      const Z& P,slong order,bool cld){
    Columns raw(order,Column(L.r()));
    Column powers(order+1),scale(order+1);
    fmpz_one(scale[0]);
    for(slong j=1;j<=order;++j){
        fmpz_mul(scale[j],scale[j-1],L.lc());fmpz_mod(scale[j],scale[j],P);
    }
    for(slong i=0;i<L.r();++i){
        auto* g=leaves->p+i;
        const slong m=g->length-1;
        fmpz_set_ui(powers[0],m);
        for(slong j=1;j<=order;++j){
            if(j<=m)fmpz_mul_si(powers[j],g->coeffs+m-j,-j);
            else fmpz_zero(powers[j]);
            for(slong a=1;a<=std::min(j-1,m);++a)
                fmpz_submul(powers[j],powers[j-a],g->coeffs+m-a);
            fmpz_mod(powers[j],powers[j],P);
            Z& entry=raw[j-1][i];
            if(cld){
                for(slong a=0;a<=j;++a)
                    fmpz_addmul(entry,L.f->coeffs+L.n()-j+a,powers[a]);
            }else fmpz_mul(entry,scale[j],powers[j]);
            fmpz_mod(entry,entry,P);
        }
    }
    return raw;
}

static bool batches(fmpz_poly_factor_t out,const Local& L,Run& run){
    const slong n=L.n(),r=L.r(),k=std::min<slong>(n-1,active.columns);
    const slong stages=std::min<slong>(std::max(1,active.stages),(n-1)/k);
    const slong total=k*stages;
    const slong initial=std::max<slong>(32,r*slong(std::bit_width(ulong(r-1)))+slong((r*r+63)/64)+run.conf.s_offset);
    const slong s=std::max<slong>(14,(initial*active.scale+100*k-1)/(100*k)+4);
    if(s>480 || total>128 || run.expired())return false;
    Z height,bound,small;
    fmpz_poly_height(height,L.f);
    bool exceptional=exceptional_bound(L,height,small);
    const slong e=exceptional?height.bits()-slong(fmpz_bits(L.f->coeffs+n-1))+3:root_exponent(L);
    const slong J=std::bit_width(ulong(n-1));
    const bool high=(active.scheme==1 || (!active.scheme && !exceptional && n<=2*r && n>r));
    const slong order=high?std::max(total,J):total;
    const bool dense=(active.scheme==3);
    const bool cld=(active.scheme==2 || (!active.scheme && !exceptional &&
                     (e+slong(fmpz_bits(L.lc())))*order>height.bits()+32));
    if(dense||cld){
        exceptional=false;weight_bound(L,height,dense?1:2,bound);
    }else{
        if((__int128)(e+slong(fmpz_bits(L.lc())))*order>=run.conf.max_bits)return false;
        fmpz_mul_2exp(bound,L.lc(),e);
        fmpz_pow_ui(bound,bound,order);fmpz_mul_ui(bound,bound,n);
    }
    const slong target=bound.bits()+s+(dense?3:2);
    if(target>=run.conf.max_bits)return false;
    Z P;slong exponent=make_power(P,L.p,target);
    if(P.bits()>run.conf.max_bits)return false;
    auto& stats=run.st;
    const auto t0=run.tick();
    Fac storage;
    if(run.conf.word_lifting && P.bits()<=64)word_lift(storage,L,exponent,fmpz_get_ui(P));
    else large::lift(storage,L.f,L.mod,exponent);
    ++stats.lifts;stats.bits=std::max(stats.bits,P.bits());stats.s=std::max(stats.s,s);
    trace.width=std::max(trace.width,s);
    run.charge(stats.lift_ns,t0);
    auto t=run.tick();
    Columns raw;
    std::unique_ptr<Tree> tree;
    Z limit;
    if(dense){
        tree=std::make_unique<Tree>(storage,P);
        fmpz_fdiv_q_2exp(limit,P,s+2);fmpz_fdiv_q(limit,limit,bound);
        if(fmpz_cmp_ui(limit,2)<0)throw std::runtime_error("dense range");
    }else raw=newton(L,storage,P,order,cld);
    run.charge(stats.project_ns,t);
    Basis U;
    for(slong b=0;b<stages;++b){
        if(run.expired())return false;
        t=run.tick();
        ++stats.trials;
        Columns cols(k);
        for(slong a=0;a<k;++a){
            slong j=b*k+a;
            if(dense){
                ++stats.dense;
                Poly u;Z draw;
                for(slong i=0;i<n;++i){
                    run.rng.draw(draw,limit);fmpz_poly_set_coeff_fmpz(u,i,draw);
                }
                cols[a].resize(r);tree->pair(cols[a],L,u);
            }else{
                if(exceptional)++stats.exceptional;
                else if(cld)++stats.trace;
                else ++stats.moment;
                cols[a]=std::move(raw[high?order-1-j:j]);
            }
            round_column(cols[a],P,s);
        }
        run.charge(stats.project_ns,t);t=run.tick();
        auto groups=lattice(cols,s,exceptional,run,U,b+1<stages);
        run.charge(stats.reduce_ns,t);
        if(groups.empty())return false;
        t=run.tick();
        slong skip=-1;
        if(groups.size()>1){
            if(exceptional)skip=missing(groups,cols[0],s,0);
            else{
                skip=0;
                for(size_t j=1;j<groups.size();++j)
                    if(groups[j].size()>groups[skip].size())skip=j;
            }
        }
        bool ok=certify(out,L,storage,P,height,groups,run,skip);
        if(!ok && run.conf.grouped_lift && !exceptional && P.bits()<recovery(L,height)
           && (b+1==stages || groups.size()<=size_t(std::max<slong>(2,r/8))))
            ok=recover_groups(out,L,height,P.bits(),groups,run);
        run.charge(stats.check_ns,t);
        if(ok)return true;
        if(!U)return false;
    }
    return false;
}

#include "reflection.hpp"
#include "grid.hpp"
#include "peel.hpp"
#include "degree.hpp"

static void baseline(fmpz_poly_factor_t out,const Local& L,Run& run){
    // Bounded roots permit several power sums at little extra precision.
    // A trace alone often vanishes on a proper subproduct.
    if(active.feature(11) && run.conf.column==6 && L.n()>=128 &&
       L.n()>3*L.r() && L.r()>=8 && fmpz_is_one(L.lc()) &&
       slong(fmpz_bits(L.f->coeffs+L.n()-1))<=16 &&
       (root_exponent(L)+1)*slong(std::bit_width(ulong(L.n()-1)))<=run.H+64){
        const bool more=active.feature(14) && fmpz_poly_deflation(L.f)>1;
        project_component(out,L,run,more?7:5);return;
    }
    // A small trace does not by itself imply small high moments. Use
    // the first moment if powering would greatly enlarge the modulus.
    if(active.adaptive>=5 && run.conf.column==6 && L.r()>=6 && L.n()<=2*L.r()
           && L.n()>L.r() && run.H>=384 && !run.expired()){
        Z height,bound;fmpz_poly_height(height,L.f);
        if(slong(fmpz_bits(L.f->coeffs+L.n()-1))<16+height.bits()/L.n()
           && !exceptional_bound(L,height,bound)){
            const slong cost=weight_bound(L,height,3,bound);
            const slong degree=std::bit_width(ulong(L.n()-1));
            if((root_exponent(L)+slong(fmpz_bits(L.lc())))*degree>cost+256){
                project_component(out,L,run,3);return;
            }
        }
    }
    if(!run.expired())frozen_projection(out,L,run);
}

static void selected(fmpz_poly_factor_t out,const Local& L,Run& run){
    record(L);
    if(L.r()==1){fmpz_poly_factor_insert(out,L.f,L.exp);return;}
    // On sparse inputs many low moments can vanish simultaneously.
    // Try the full random projection immediately at low height.
    if(active.adaptive>=9 && run.H<=L.n()+64 && few_terms(L) &&
       fmpz_is_zero(L.f->coeffs+L.n()-1)){
        project_component(out,L,run,1);return;
    }
    if((active.product & 1) && reflection(out,L,run))return;
    const bool high=slong(fmpz_bits(L.f->coeffs+L.n()-1))>16+run.H/L.n();
    bool small=!active.adaptive || (L.r()>=20 && L.n()!=2*L.r());
    if(active.recovery>=4 && run.H>=256 && L.r()>=4 && fmpz_is_one(L.lc())){
        const bool low=4*root_exponent(L)<run.H;
        if(!low)small=false;
        if(low && (L.n()<=2*L.r() || L.r()>=12))small=true;
    }
    if(active.feature(11) && L.n()>=128 && L.n()>3*L.r() && L.r()<68 &&
       !high && fmpz_is_one(L.lc()) && (!active.feature(17) ||
       fmpz_is_zero(L.f->coeffs+L.n()-1) || run.H>=3*L.n()))small=false;
    const bool grid=(active.product & 2) && (!high||active.adaptive<2);
    const bool first=!small || active.recovery<4 || L.n()==2*L.r();
    if(grid && first && quadratic_partition(out,L,run))return;
    Local initial=L;
    std::optional<TrialLift> trial;
    if(active.recovery && small){
        auto& saved=trial.emplace();
        if(small_parts(out,L,run,saved))return;
        // The search uses read-only leaves. No candidate partition
        // survives its failure. Only the exact same f, p and indexed
        // factors may borrow this power for the next projection.
        if(active.recovery>=5 && run.conf.reuse && !L.previous &&
           saved.factors.a.num==L.r() && saved.power.bits()){
            initial.previous=&saved.factors.a;
            initial.modulus=saved.power;
        }
    }
    if(grid && !first && quadratic_partition(out,L,run))return;
    if(run.status!=Status::Ok)return;
    if(active.columns>0 && L.r()>=active.threshold){
        if(batches(out,L,run))return;
        ++trace.reverted;
    }
    // Many actual factors make a subset search enumerate all unions.
    // If the leading coefficient is large, a false split is expensive
    // because the next lift may require twice the original height.
    const slong r=L.r();
    const bool crowded=r>=16 && 2*slong(fmpz_bits(L.lc()))>=run.H && run.H>=128;
    if(active.adaptive>=7 && (crowded || (r>=68 && r<=160))){
        Config c=run.conf;
        if(crowded)c.split_limit=0;
        // Improve coverage on high-dimensional lattices before trying
        // the full-width fallback. These settings only affect proposals.
        if(r>=68 && r<97){c.weight=5;c.delta=.86;c.s_offset=105;}
        if(r>=97 && r<105){c.weight=6;c.delta=.90;c.s_offset=168;}
        if(r>=105 && r<115){c.weight=7;c.delta=.935;c.s_offset=300+8*(r-105);}
        if(r>=115 && r<=160){
            c.weight=7;c.delta=r<=128?.952:.96;
            c.s_offset=475+14*(r-115)+6*std::max<slong>(0,r-128);
        }
        Run tuned_run(c,run.st,run.d,run.H);
        tuned_run.deadline=run.deadline;
        baseline(out,initial,tuned_run);run.status=tuned_run.status;
        return;
    }
    baseline(out,initial,run);
}
static void solve(fmpz_poly_factor_t out,const Local& L,Run& run){
    bool trial=active.degree && (!active.adaptive ||
            (L.r()<=18 && slong(fmpz_bits(L.lc()))>=std::max<slong>(128,run.H/3)));
    if(active.degree && active.adaptive>=3 && L.r()<=32 && run.H>=768 && L.n()<=512){
        Z A,B;fmpz_poly_height(A,L.f);
        if(!exceptional_bound(L,A,B) && weight_bound(L,A,3,B)>512)trial=true;
    }
    if(trial && active.adaptive>=6){
        // Sieve only when the trace lift is expensive. A large leading
        // coefficient relative to the other coefficients makes an early
        // irreducibility test useful. Many tiny leaves also benefit from
        // combining degree classes before lifting.
        const slong lead=fmpz_bits(L.lc());
        trial=(run.H>=512 && lead+2>=run.H) || (L.r()>=18 && L.n()<=3*L.r());
    }
    if(L.r()>1 && trial){
        auto t=run.tick();
        ModFac reduced;
        bool done=degree_filter(L,run,reduced);
        charge(trace.prime_ns,run,t);
        if(run.status!=Status::Ok)return;
        if(done){record(L);fmpz_poly_factor_insert(out,L.f,L.exp);return;}
        if(reduced.a.num){
            Local M{L.f,reduced,reduced.a.p[0].mod.n,L.exp};
            selected(out,M,run);return;
        }
    }
    selected(out,L,run);
}

extern "C" void sp_front(fmpz_poly_factor_t,const fmpz_poly_t);

// If g is irreducible, any proper factorization of g(X^2) splits
// into two factors exchanged by reflection. A modular leaf fixed by
// reflection is incompatible with such a split at a good odd prime.
// We may already have that leaf after translation or a symmetry split.
static bool fixed_square(fmpz_poly_factor_t out,const Local& L,Run& run){
    if(!active.feature(19) || L.n()<128 || L.n()%2 || L.p==2 ||
       fmpz_poly_deflation(L.f)%2 || fmpz_is_zero(L.f->coeffs))return false;
    for(slong i=0;i<L.r();++i){
        auto t=L.mod->p+i;
        if(t->length%2==0)continue;
        bool fixed=true;
        for(slong j=1;j<t->length;j+=2)if(t->coeffs[j]){fixed=false;break;}
        if(!fixed)continue;
        Poly g;fmpz_poly_deflate(g,L.f,2);
        Fac parts;
        ++trace.front;
        const auto outer=run.st.core_ns;
        const slong first_p=run.st.p,first_r=run.st.r;
        sp_front(parts,g);
        // The caller times this whole operation. Retain its first
        // modular image, and do not charge the nested solve twice.
        run.st.core_ns=outer;
        run.st.p=first_p;run.st.r=first_r;
        if(run.status!=Status::Ok)return true;
        if(parts.a.num!=1 || parts.a.exp[0]!=1 ||
           !fmpz_is_one(&parts.a.c) || !fmpz_poly_equal(g,parts.a.p))return false;
        ++trace.fixed_orbits;
        fmpz_poly_factor_insert(out,L.f,L.exp);
        return true;
    }
    return false;
}

// Conjugate both the polynomial and the local factors by an integer
// translation. If the height does not drop, discard the candidate.
static bool translate(fmpz_poly_factor_t out,const Local& L,Run& run){
    const slong n=L.n();
    if(n<12||n>2048||run.H<n+16)return false;
    if(active.translation==1 && n<=3*L.r())return false;
    Z shift,den,a;
    fmpz_mul_ui(den,L.lc(),n);
    fmpz_neg(a,L.f->coeffs+n-1);
    fmpz_ndiv_qr(shift,a,a,den);
    if(!shift.bits()||shift.bits()>run.H/n+3)return false;
    if(active.translation==1 && a.bits() && shift.bits()<5)return false;
    Poly f;fmpz_poly_taylor_shift(f,L.f,shift);
    const slong low=height_bits(f);
    if(low+std::max<slong>(n/3,32)>=height_bits(L.f))return false;
    ModFac mod;nmod_poly_factor_set(mod,L.mod);
    const ulong c=fmpz_fdiv_ui(shift,L.p);
    if(c)for(slong i=0;i<L.r();++i)
        nmod_poly_taylor_shift(mod.a.p+i,mod.a.p+i,c);
    Local M{f,mod,L.p,L.exp};
    Fac parts;
    const auto old=run.H;
    run.H=low;
    if(!fixed_square(parts,M,run))solve(parts,M,run);
    run.H=old;
    if(run.status!=Status::Ok)return true;
    fmpz_neg(shift,shift);
    for(slong i=0;i<parts.a.num;++i){
        fmpz_poly_taylor_shift(f,parts.a.p+i,shift);
        fmpz_poly_factor_insert(out,f,parts.a.exp[i]);
    }
    ++trace.translated;
    return true;
}

// Reversal preserves primitive irreducibility when the constant and
// leading terms are nonzero. It can move a smaller end coefficient into
// the leading position, reducing the precision of the trace test.
static bool reciprocal(fmpz_poly_factor_t out,const Local& L,Run& run){
    const slong lead=fmpz_bits(L.lc()),c0=fmpz_bits(L.f->coeffs);
    if(!c0 || lead<c0+48 || !fmpz_fdiv_ui(L.f->coeffs,L.p))return false;
    Poly f;fmpz_poly_reverse(f,L.f,L.n()+1);
    if(fmpz_sgn(L.f->coeffs)<0)fmpz_poly_neg(f,f);
    ModFac reversed;
    ModPoly a(L.p);
    for(slong j=0;j<L.r();++j){
        auto* g=L.mod->p+j;
        nmod_poly_reverse(a,g,g->length);nmod_poly_make_monic(a,a);
        nmod_poly_factor_insert(reversed,a,1);
    }
    Local M{f,reversed,L.p,L.exp};
    Z height,bound;
    fmpz_poly_height(height,f);
    if(!exceptional_bound(M,height,bound) &&
        weight_bound(M,height,3,bound)+32>=lead)return false;
    Fac result;
    solve(result,M,run);
    if(run.status!=Status::Ok)return true;
    for(slong j=0;j<result.a.num;++j){
        auto* g=result.a.p+j;
        fmpz_poly_reverse(f,g,g->length);
        if(fmpz_sgn(f.c(f.degree()))<0)fmpz_poly_neg(f,f);
        fmpz_poly_factor_insert(out,f,result.a.exp[j]);
    }
    ++trace.reciprocal;return true;
}
// A nontrivial intersection with the reflected or reciprocal polynomial
// may reveal a complete subproduct. The modular intersection only gates
// the gcd. Use the integer gcd, exact quotient and the original coprime
// leaves to construct two strictly smaller subproblems.
static bool separate(fmpz_poly_factor_t out,const Local& L,Run& run){
    if(L.r()<64 || L.n()<192 || L.n()<=2*L.r() || !fmpz_sgn(L.f->coeffs))return false;
    ModPoly a(L.p),b(L.p),d(L.p);
    fmpz_poly_get_nmod_poly(a,L.f);
    for(int op=0;op<2;++op){
        if(!op){
            if(L.p==2)continue;
            nmod_poly_set(b,a);
            for(slong i=1;i<b.a.length;i+=2)
                if(b.a.coeffs[i])b.a.coeffs[i]=L.p-b.a.coeffs[i];
        }else nmod_poly_reverse(b,a,L.n()+1);
        nmod_poly_gcd(d,a,b);
        if(d.a.length<=L.n()/8 || d.a.length>L.n() || run.expired())continue;
        Poly t,g[2];
        if(!op){
            fmpz_poly_set(t,L.f);
            for(slong i=1;i<=L.n();i+=2)fmpz_neg(t.c(i),t.c(i));
        }else fmpz_poly_reverse(t,L.f,L.n()+1);
        fmpz_poly_gcd(g[0],t,L.f);
        if(g[0].degree()<1 || g[0].degree()>=L.n() ||
           !fmpz_poly_divides(g[1],L.f,g[0]))continue;
        fmpz_poly_get_nmod_poly(b,g[0]);
        Ids group[2];
        for(slong i=0;i<L.r();++i){
            nmod_poly_rem(d,b,L.mod->p+i);
            group[d.a.length!=0].push_back(i);
        }
        ModPoly u(L.p),v(L.p);
        if(!matches(g[0],group[0],L,u,v) || !matches(g[1],group[1],L,u,v))continue;
        ++trace.symmetries;
        for(int j=0;j<2;++j){
            ModFac mod;
            for(auto i:group[j])nmod_poly_factor_insert(mod,L.mod->p+i,1);
            const auto old=run.H;
            run.H=height_bits(g[j]);
            Local part{g[j],mod,L.p,L.exp};
            if(!fixed_square(out,part,run))project_factor(out,part,run);
            run.H=old;
            if(run.status!=Status::Ok)break;
        }
        return true;
    }
    return false;
}
// Let g be irreducible over Q with g(0) nonzero and q equal to 2 or 3.
// Over a good prime look at one Frobenius orbit of a root of g. A
// non-qth-power norm proves that this root is not a qth power in its
// residue field. X^q minus the root is then irreducible. Its q roots
// form a single orbit over that field, so no rational factor of g(X^q)
// can meet this fibre in a proper nonempty subset. Every rational factor
// meets every fibre in the same number of roots by transitivity, and
// the full-degree squarefree reduction preserves the fibre sizes.
static bool indivisible(const fmpz_poly_t g,slong q,Run& run){
    int good=0;
    for(ulong p=3;p<=127 && good<3;p=n_nextprime(p,1)){
        if(run.expired())return false;
        if((p-1)%q || !fmpz_fdiv_ui(g->coeffs,p) || !fmpz_fdiv_ui(fmpz_poly_lead(g),p))continue;
        ModPoly a(p);fmpz_poly_get_nmod_poly(a,g);
        if(!nmod_poly_is_squarefree(a))continue;
        ++good;
        ModFac fs;nmod_poly_factor(fs,a);
        for(slong j=0;j<fs.a.num;++j){
            auto* h=fs.a.p+j;
            if(h->coeffs[h->length-1]!=1 || !h->coeffs[0])continue;
            const ulong norm=(h->length&1)?h->coeffs[0]:p-h->coeffs[0];
            if(nmod_pow_ui(norm,(p-1)/q,h->mod)!=1)return true;
        }
    }
    return false;
}

extern "C" void sp_split(fmpz_poly_factor_t,slong,const fmpz_poly_t,slong,int);
// The only entry is the inverse substitution on a primitive irreducible
// factor. Each intermediate polynomial is squarefree in characteristic
// zero because the constant term does not vanish.
static void inflate_step(fmpz_poly_factor_t out,const fmpz_poly_t g,slong d,slong exp,Run& run){
    if(run.expired() || run.status!=Status::Ok)return;
    const slong q=d%2==0?2:3;
    Poly f;fmpz_poly_inflate(f,g,q);
    ++trace.inflations;
    Fac parts;
    if(indivisible(g,q,run)){
        ++trace.fibres;
        fmpz_poly_factor_insert(parts,f,1);
    }else if(run.status==Status::Ok){
        const auto old=run.H;
        run.H=height_bits(f);
        sp_split(parts,1,f,8,1);
        run.H=old;
    }
    if(run.status!=Status::Ok)return;
    // Write alpha for a root of g, beta^q = alpha. If g(X^q) is
    // irreducible then alpha is not a qth power in Q(alpha). The norm
    // of beta is alpha for q=3 and -alpha for q=2. In the latter case
    // require g even, so -alpha is conjugate to alpha. The norm thus
    // rules out beta being a qth power in Q(beta). Iterate as long as
    // the same q divides the remaining substitution exponent.
    if(active.feature(15) && d/q%q==0 && parts.a.num==1 && parts.a.exp[0]==1 &&
       (q==3 || fmpz_poly_deflation(g)%2==0)){
        slong e=q;
        while((d/e)%q==0)e*=q;
        fmpz_poly_inflate(f,g,e);
        if(e==d)fmpz_poly_factor_insert(out,f,exp);
        else inflate_step(out,f,d/e,exp,run);
        return;
    }
    for(slong i=0;i<parts.a.num;++i){
        if(parts.a.exp[i]!=1)throw std::runtime_error("inflated polynomial not squarefree");
        if(q==d)fmpz_poly_factor_insert(out,parts.a.p+i,exp);
        else inflate_step(out,parts.a.p+i,d/q,exp,run);
    }
}
bool compose(fmpz_poly_factor_t out,const fmpz_poly_t g,slong d,slong exp,Run& run){
    if(d<2 || (g->length-1)*d<128 || fmpz_is_zero(g->coeffs))return false;
    slong k=d;
    while(k%2==0)k/=2;
    while(k%3==0)k/=3;
    if(k!=1)return false;
    ++trace.front;
    inflate_step(out,g,d,exp,run);
    return true;
}
} // namespace sp::large

namespace sp {
void project_factor(fmpz_poly_factor_t out,const Local& L,Run& run){
    using namespace large;
    if(!(run.conf.mode==Mode::Eng || run.conf.mode==Mode::Eng3) ||
        !active.enabled() || L.mult || L.previous){
        record(L);
        frozen_projection(out,L,run);return;
    }
    if(active.units && active.adaptive>=8 && linear_factors(out,L,run)){record(L);return;}
    if(active.units && L.r()>=6 && try_leaves(out,L,run)){record(L);return;}
    if(active.feature(12) && separate(out,L,run))return;
    if(active.translation && translate(out,L,run))return;
    if(active.adaptive>=2 && reciprocal(out,L,run))return;
    ModFac best;
    ulong prime=choose(best,L,run);
    if(run.status!=Status::Ok)return;
    if(prime==L.p)solve(out,L,run);
    else{
        Local M{L.f,best,prime,L.exp};
        solve(out,M,run);
    }
}
}
