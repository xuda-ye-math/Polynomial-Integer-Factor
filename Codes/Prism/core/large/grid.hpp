// Repeated traces and discriminants can suggest proper divisors before
// the lattice step on inputs with many low-degree local factors. These are
// guesses only. Confirm the integer product, then solve each piece again.
static bool quadratic_partition(fmpz_poly_factor_t out,const Local& L,Run& run){
    if(L.p==2||L.n()>2*L.r()||L.r()<20||L.r()>2048)return false;
    for(slong i=0;i<L.r();++i)if(L.mod->p[i].length>3)return false;
    const auto start=run.tick();
    Z P;
    slong e=make_power(P,L.p,38);
    if(P.bits()>64 || P.bits()>run.conf.max_bits)return false;
    Fac small;
    const ulong p=fmpz_get_ui(P);
    word_lift(small,L,e,p);
    ++run.st.lifts;run.st.bits=std::max(P.bits(),run.st.bits);
    run.charge(run.st.lift_ns,start);
    const auto t=run.tick();
    nmod_t ring;nmod_init(&ring,p);
    Ids labels(L.r());
    std::vector<ulong> linear(L.r()),disc(L.r());
    for(slong i=0;i<L.r();++i){
        labels[i]=i;
        const auto* g=small.a.p+i;
        if(g->length==2)linear[i]=disc[i]=0;
        else{
            linear[i]=fmpz_fdiv_ui(g->coeffs+1,p);
            ulong constant=fmpz_fdiv_ui(g->coeffs,p);
            disc[i]=nmod_sub(nmod_mul(linear[i],linear[i],ring),nmod_mul(4,constant,ring),ring);
        }
    }
    auto root=[&](slong i){
        while(labels[i]!=i){labels[i]=labels[labels[i]];i=labels[i];}
        return i;
    };
    for(slong i=0;i<L.r();++i)for(slong j=0;j<i;++j){
        if(L.mod->p[i].length==L.mod->p[j].length &&
            (linear[i]==linear[j]||disc[i]==disc[j]))labels[root(i)]=root(j);
    }
    Groups groups;
    Ids index(L.r(),-1);
    for(slong i=0;i<L.r();++i){
        auto id=root(i);
        if(index[id]<0){index[id]=groups.size();groups.emplace_back();}
        groups[index[id]].push_back(i);
    }
    run.charge(run.st.project_ns,t);
    if(groups.size()<2 || groups.size()>size_t(std::min<slong>(8,L.r()/2)))return false;
    if(run.expired())return false;
    Fac parts;
    Z height;fmpz_poly_height(height,L.f);
    auto before=run.tick();
    bool ok=recover_groups(parts,L,height,P.bits(),groups,run);
    run.charge(run.st.check_ns,before);
    if(!ok||parts.a.num!=slong(groups.size()))return false;
    ModPoly a(L.p),b(L.p);
    Fac all;
    for(slong j=0;j<parts.a.num;++j){
        Poly f;fmpz_poly_set(f,parts.a.p+j);
        if(!matches(f,groups[j],L,a,b))return false;
        ModFac mod;
        for(auto i:groups[j])nmod_poly_factor_insert(mod,L.mod->p+i,1);
        Local M{f,mod,L.p,L.exp};
        if(M.r()==1 || (active.structure && sum_of_radicals(f,run)))
            fmpz_poly_factor_insert(all,f,L.exp);
        else if(!reflection(all,M,run))frozen_projection(all,M,run);
        if(run.status!=Status::Ok)return false;
    }
    fmpz_poly_factor_concat(out,all);
    ++trace.grids;
    return true;
}
