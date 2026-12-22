// Included inside namespace sp, just before the original quick front end.
namespace large {
// Many small primes can be bad when there are many rational roots. Try
// primes much larger than n; a full-degree squarefree image is still needed.
static bool wide_prime(fmpz_poly_factor_t out,const fmpz_poly_t f,const Z& content,Run& run){
    const ulong n=f->length-1,interval=std::max<ulong>(65536,2*std::min<ulong>(n,32768)*std::min<ulong>(n,32768));
    if(n>=512 && n<=4096 && fmpz_is_one(fmpz_poly_lead(f))){
        multi::Bank bank;
        ModFac local;
        ulong p=0;
        if(bank.choose(local,p,f,run)){
            multi::Scope kept(bank);
            Local L{f,local,p,1};
            ++trace.front;record_local(L,run);fmpz_set(&out->c,content);
            if(L.r()==1){record(L);fmpz_poly_factor_insert(out,f,1);}
            else{
                ++run.st.branches;
                const uint64_t t=run.tick();
                project_factor(out,L,run);
                run.charge(run.st.core_ns,t);
            }
            return true;
        }
    }
    const int medium=active.front>=4 && n>=128 && run.H<slong(4*n)?
        (active.front>=7?4:2):0;
    for(int i=-medium;i<3;++i){
        ulong span=i>=0?interval:active.front==5?127:active.front==6?67:4*n+127;
        if(active.front>=7 && i<0){
            span=i==-4?211:i==-3?523:i==-2?n+511:4*n+127;
            if(active.front==8)span=2*n+127;
        }
        const ulong p=n_nextprime(span+mix(run.conf.seed+i)%span,1);
        if(!fmpz_fdiv_ui(f->coeffs,p)||!fmpz_fdiv_ui(fmpz_poly_lead(f),p))continue;
        ModPoly a(p);
        fmpz_poly_get_nmod_poly(a,f);
        if(!squarefree(a))continue;
        ModFac mod;
        if(small_factor(mod,a))++trace.packed;
        else factor_image(mod,a);
        Local L{f,mod,p,1};
        ++trace.front;record_local(L,run);fmpz_set(&out->c,content);
        if(L.r()==1){record(L);fmpz_poly_factor_insert(out,f,1);}
        else{
            ++run.st.branches;
            const uint64_t t=run.tick();
            project_factor(out,L,run);
            run.charge(run.st.core_ns,t);
        }
        return true;
    }
    return false;
}
static bool early(fmpz_poly_factor_t out,const fmpz_poly_t f,const Z& content,Run& run){
    if(active.structure && sum_of_radicals(f,run)){
        fmpz_set(&out->c,content);
        fmpz_poly_factor_insert(out,f,1);++trace.front;
        return true;
    }
    return active.front==2 && wide_prime(out,f,content,run);
}
static bool late(fmpz_poly_factor_t out,const fmpz_poly_t f,const Z& content,Run& run){
    return active.front!=2 && wide_prime(out,f,content,run);
}
}
