#include "policy.hpp"
#define SP_ALTERNATE_INFLATION 1
#include "common.hpp"
#include <flint/nmod.h>

extern "C" void sp_front(fmpz_poly_factor_t, const fmpz_poly_t);

namespace sp {
Mode parse_mode(const std::string& s) {
    for (const auto& [name,m]:std::initializer_list<std::pair<const char*,Mode>>{
        {"stock",Mode::Stock},{"flint",Mode::Flint},{"van",Mode::Van},
        {"zass",Mode::Classical},{"hybrid",Mode::Switch},{"sp",Mode::Single},
        {"base",Mode::Base},{"mixed",Mode::Mixed},{"paper",Mode::Paper},
        {"direct",Mode::Direct},{"eng",Mode::Eng},{"eng3",Mode::Eng3},
        {"oneflint",Mode::OneFlint}}) if (s==name) return m;
    throw std::invalid_argument("unknown mode "+s);
}
Config preset(Mode mode){
    Config c;c.mode=mode;
    if(mode==Mode::Eng||mode==Mode::Eng3||mode==Mode::Mixed||mode==Mode::Switch){
        c.short_lift=true;c.spare=0;c.column=6;c.split_limit=36;c.word_lifting=1;c.guard=14;
        c.removal=2;c.weight=3;c.s_offset=-40;
    }
    if(mode==Mode::Classical)c.word_lifting=1;
    if(mode==Mode::Eng)c.quick_front=true;
    if(mode==Mode::Eng||mode==Mode::OneFlint)c.primes=1;
    return c;
}
const char* status_name(Status s) {
    switch (s) {
    case Status::Ok:return "ok";
    case Status::Timeout:return "timeout";
    case Status::Limit:return "limit";
    case Status::BadPrime:return "badprime";
    case Status::Zero:return "zero";
    }
    return "error";
}
bool same(const fmpz_poly_factor_t a,const fmpz_poly_factor_t b){
    if(a->num!=b->num || !fmpz_equal(&a->c,&b->c))return false;
    for(slong i=0;i<a->num;++i){
        bool ok=false;
        for(slong j=0;j<b->num;++j)if(a->exp[i]==b->exp[j] &&
            fmpz_poly_equal(a->p+i,b->p+j)){ok=true;break;}
        if(!ok)return false;
    }
    return true;
}
bool reconstructs(const fmpz_poly_factor_t fac,const fmpz_poly_t f){
    Poly w,h; Z c;
    fmpz_poly_set_fmpz(w,&fac->c);
    for(slong i=0;i<fac->num;++i) {
        const auto* g=fac->p+i;
        if(fac->exp[i]<=0||g->length<2||fmpz_sgn(fmpz_poly_lead(g))<1)return false;
        fmpz_poly_content(c,g);if(!fmpz_is_one(c))return false;
        fmpz_poly_pow(h,g,fac->exp[i]); fmpz_poly_mul(w,w,h);
    }
    return fmpz_poly_equal(w,f);
}
static thread_local Run* current=nullptr;

extern "C" int sp_primes(){
    return current->conf.primes;
}

extern "C" int sp_compose(fmpz_poly_factor_t out,const fmpz_poly_t g,slong d,slong exp){
#ifdef SP_ALTERNATE_INFLATION
    if(current->conf.mode==Mode::Eng && large::active.feature(13))
        return large::compose(out,g,d,exp,*current);
#endif
    return 0;
}

void record_local(const Local& L,Run& run){
    auto& st=run.st;
    if(L.r()==1)large::record(L);
    if(run.conf.inspect)run.conf.inspect(L.mod,L.exp,L.p);
    ++st.components;
    if(L.r()>=st.r){st.r=L.r();st.p=L.p;}
    // A diagnostic fingerprint checks the prime, order, coefficients and
    // multiplicities on every replay. It never participates in acceptance.
    uint64_t sig=mix(L.p^mix(L.r())^mix(L.exp));
    for(slong i=0;i<L.r();++i){
        const auto* g=L.mod->p+i;
        sig=mix(sig^g->length^mix(L.power(i)));
        for(slong j=0;j<g->length;++j)sig=(sig^g->coeffs[j])*1099511628211ULL;
    }
    st.signature+=sig;
}

extern "C" int sp_hook(fmpz_poly_factor_t out,const nmod_poly_factor_t mod,
                         const fmpz_poly_t f,slong exp,ulong p,
                         const zassenhaus_prune_t prune){
    Run& run=*current;
    if(run.status!=Status::Ok||run.expired())return 1;
    const auto mode=run.conf.mode;
    const Local L{f,mod,p,exp};
    record_local(L,run);
    if(L.r()<2||mode==Mode::Flint||mode==Mode::OneFlint||
            (mode==Mode::Mixed && L.r()<=8))return 0;
    uint64_t t=run.tick();
    ++run.st.branches;
    if(mode==Mode::Van) fmpz_poly_factor_van_hoeij(out,mod,f,exp,p);
    else if(mode==Mode::Classical||mode==Mode::Switch)classical_factor(out,L,run,prune);
    else project_factor(out,L,run);
    run.charge(run.st.core_ns,t);
    return 1;
}

// A squarefree modular image of full degree already certifies squarefreeness
// over Q. Try this before computing an integer gcd. Preserve the one-prime
// front end's constant-term condition and exact order of candidate primes.
// No change to out or statistics if we fall back to the full front end.
#include "front.hpp"
#include "center.hpp"
static bool quick(fmpz_poly_factor_t out,const fmpz_poly_t input,Run& run){
    if(input->length<5||fmpz_is_zero(input->coeffs))return false;
    // Test the exact algebraic certificate before deflation. A failed
    // recognition attempt leaves both the input and output unchanged.
    if(large::active.feature(16) && input->length>=257 &&
       large::sum_of_radicals(input,run)){
        fmpz_one(&out->c);fmpz_poly_factor_insert(out,input,1);
        ++large::trace.front;return true;
    }
    if(large::active.feature(20) && large::centered_power(out,input,run))return true;
    if(large::active.feature(21) && large::short_product(out,input,run))return true;
    if(fmpz_poly_deflation(input)>1)return false;
    Z c;
    if(fmpz_is_pm1(fmpz_poly_lead(input)))fmpz_one(c);
    else fmpz_poly_content(c,input);
    if(fmpz_sgn(fmpz_poly_lead(input))<0)fmpz_neg(c,c);
    Poly buffer;
    const auto* f=input;
    if(!fmpz_is_one(c)){
        fmpz_poly_scalar_divexact_fmpz(buffer,input,c);f=&buffer.a;
    }
    if(large::active.front && large::early(out,f,c,run))return true;
    ulong p=2;
    constexpr ulong small_product=614889782588491410UL; // 2 through 47
    const bool cache=run.conf.cache_image && run.H>=512;
    const ulong a0=cache?fmpz_fdiv_ui(f->coeffs,small_product):0;
    const ulong a1=cache && large::active.front>=3 ?
        fmpz_fdiv_ui(f->coeffs+1,small_product) : 0;
    const ulong an=cache?fmpz_fdiv_ui(fmpz_poly_lead(f),small_product):0;
    for(int tries=0;tries<18;++tries,p=n_nextprime(p,0)){
        if(cache&&p<=47){
            if(!(an%p) || (!(a0%p) && !(a1%p)))continue;
        }else if(!fmpz_fdiv_ui(fmpz_poly_lead(f),p) ||
            (!fmpz_fdiv_ui(f->coeffs,p)&&(large::active.front<3||!fmpz_fdiv_ui(f->coeffs+1,p))))continue;
        ModPoly a(p);
        ulong Q=p;
        if(cache)while(Q<=std::numeric_limits<ulong>::max()/p)Q*=p;
        ModPoly wide(Q);
        if(cache){
            fmpz_poly_get_nmod_poly(wide,f);
            nmod_poly_fit_length(a,f->length);
            for(slong j=0;j<f->length;++j)a.a.coeffs[j]=nmod_set_ui(wide.a.coeffs[j],a.a.mod);
            a.a.length=f->length;
        }else fmpz_poly_get_nmod_poly(a,f);
        if(!large::squarefree(a))continue;
        if(!a.a.coeffs[0])++large::trace.front;
        ModFac local;
        if(large::small_factor(local,a)){++large::trace.packed;++large::trace.front;} else large::factor_image(local,a);
        Local L{f,local,p,1,nullptr,cache?&wide.a:nullptr};record_local(L,run);
        fmpz_set(&out->c,c);
        if(L.r()==1)fmpz_poly_factor_insert(out,f,1);
        else{
            ++run.st.branches;
            const uint64_t t=run.tick();
            project_factor(out,L,run);
            run.charge(run.st.core_ns,t);
        }
        return true;
    }
    return large::active.front && large::late(out,f,c,run);
}

Status factor(fmpz_poly_factor_t out,const fmpz_poly_t input,
              const Config& conf, Stats& stats){
    stats={};
    out->num=0;fmpz_one(&out->c);
    large::trace={};
    if(!input->length)return Status::Zero;
    if(conf.prime && conf.mode!=Mode::Paper && conf.mode!=Mode::Direct)
        throw std::invalid_argument("a prescribed prime requires direct or paper mode");
    if(conf.mode==Mode::Stock || (input->length<=4 && large::active.enabled() &&
        (conf.mode==Mode::Eng||conf.mode==Mode::Eng3))){fmpz_poly_factor(out,input);return Status::Ok;}
    Run run(conf,stats,input->length-1,height_bits(input));
    if(conf.mode==Mode::Direct || conf.mode==Mode::Paper)prototype(out,input,run);
    else{
        struct Guard {
            Run* saved=current;
            explicit Guard(Run* v){current=v;}
            ~Guard(){current=saved;}
        } guard(&run);
        if(!(conf.quick_front && conf.mode==Mode::Eng && conf.primes==1 && quick(out,input,run)))
            sp_front(out,input);
    }
    if(run.status==Status::Ok)run.expired();
    if(run.status!=Status::Ok){out->num=0;fmpz_zero(&out->c);}
    return run.status;
}
}

