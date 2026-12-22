// Included in namespace sp::large::multi after bulk().
// Keep only degrees that have not yet been removed. The current power
// represents x^(p^k) modulo the current quotient, by reduction.
inline void progressive(ModFac& out,slong* degrees,const ModPoly& image,Stream* pipeline,ModFac* results) {
    auto push=[&](const nmod_poly_struct* g,slong degree){
        slong index=out.a.num;
        degrees[index]=degree;
        nmod_poly_factor_insert(out,g,1);
        if(pipeline)pipeline->submit(g,degree,results+index);
    };
    const ulong p=image.a.mod.n;
    const slong n=image.a.length-1;
    ModPoly f(p),x(p),power(p),next(p),delta(p),reverse(p),inv(p),g(p),q(p);
    nmod_poly_set(f,image);
    nmod_poly_set_coeff_ui(x,1,1);
    nmod_poly_set(power,x);
    bool update=true;
    for(slong k=1;2*k<=f.a.length-1;++k) {
        if((k==9 && 10*(f.a.length-1)>9*n) || k==81) {
            // Sparse degree spectrum. Finish the quotient using FLINT.
            ModFac other;
            std::vector<slong> suffix(f.a.length);
            slong* dest=suffix.data();
            nmod_poly_factor_distinct_deg(other,f,&dest);
            for(slong j=0;j<other.a.num;++j)push(other.a.p+j,suffix[j]);
            return;
        }
        if(update){
            nmod_poly_reverse(reverse,f,f.a.length);
            nmod_poly_inv_series(inv,reverse,f.a.length);
            update=false;
        }
        if(k==1)nmod_poly_powmod_x_ui_preinv(next,p,f,inv);
        else nmod_poly_powmod_ui_binexp_preinv(next,power,p,f,inv);
        nmod_poly_sub(delta,next,x);
        nmod_poly_gcd(g,delta,f);
        if(g.a.length<=1) {nmod_poly_swap(power,next);continue;}
        push(g,k);
        nmod_poly_divexact(q,f,g);
        nmod_poly_swap(q,f);
        if(f.a.length<=1)return;
        nmod_poly_rem(power,next,f);
        if(enabled("PRISM_INVERSE",true)){
            // rev(f_old) = rev(f_new) rev(g), so the shorter reciprocal
            // is obtained by multiplying the old one by rev(g).
            nmod_poly_reverse(reverse,g,g.a.length);
            nmod_poly_mullow(q,inv,reverse,f.a.length);
            nmod_poly_swap(inv,q);
        } else update=true;
    }
    if(f.a.length>1) {
        push(f,f.a.length-1);
    }
}

// First lift products of pairwise coprime leaves, then refine each
// independent product at the same p-adic precision. Keep the original
// indices for all downstream subset and coefficient checks.
inline void grouped_lift(fmpz_poly_factor_t out,const Local& L,slong e,ulong P) {
    if(L.r()<48 || L.n()<384 || L.mult || !fmpz_is_one(L.lc()) ||
       !enabled("PRISM_GROUP_LIFT",true)) {
        word_lift(out,L,e,P); return;
    }
    const int cap=std::clamp(flint_get_num_threads(),1,32);
    int m=std::min<int>(8,L.r()/12);
    if(const char* s=std::getenv("PRISM_GROUPS")) m=std::clamp(std::atoi(s),2,std::min<int>(32,L.r()/2));
    Ids order(L.r());std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](auto i,auto j) {
        return L.mod->p[i].length>L.mod->p[j].length;
    });
    Groups indices(m);
    std::vector<slong> size(m);
    for(slong i:order) {
        auto j=std::min_element(size.begin(),size.end())-size.begin();
        indices[j].push_back(i);size[j]+=L.mod->p[i].length-1;
    }
    auto local=std::make_unique<ModFac[]>(m);
    ModFac grouped;
    ModPoly product(L.p),tmp(L.p);
    for(int j=0;j<m;++j) {
        nmod_poly_one(product);
        for(slong i:indices[j]) {
            auto* t=L.mod->p+i;
            nmod_poly_factor_insert(local[j],t,1);
            nmod_poly_mul(tmp,product,t);nmod_poly_swap(tmp,product);
        }
        nmod_poly_factor_insert(grouped,product,1);
        if(size_t(local[j].a.num)!=indices[j].size())
            throw std::runtime_error("duplicate local leaf");
    }
    if(grouped.a.num!=m)throw std::runtime_error("duplicate group");
    Local top{L.f,grouped,L.p,1};
    Fac coarse;
    word_lift(coarse,top,e,P);
    auto pieces=std::make_unique<Fac[]>(m);
    bulk(std::min(cap,m),[&](int worker) {
        for(int j=worker;j<m;j+=std::min(cap,m)) {
            Local sub{coarse.a.p+j,local[j],L.p,1};
            word_lift(pieces[j],sub,e,P);
        }
    });
    fmpz_poly_factor_fit_length(out,L.r());
    for(int j=0;j<m;++j) {
        if(pieces[j].a.num!=local[j].a.num)throw std::runtime_error("lost local lift");
        for(slong k=0;k<pieces[j].a.num;++k) {
            auto i=indices[j][k];
            fmpz_poly_swap(out->p+i,pieces[j].a.p+k);out->exp[i]=1;
        }
    }
    out->num=L.r();
}

inline void balanced_product(Poly& out,const std::vector<Poly>& result,slong skip) {
    std::vector<Poly> level;
    level.reserve(result.size());
    for(size_t i=0;i<result.size();++i)
        if(slong(i)!=skip)level.emplace_back(result[i]);
    if(level.empty()) {fmpz_poly_one(out);return;}
    while(level.size()>1) {
        std::vector<Poly> next((level.size()+1)/2);
        for(size_t j=0;j<level.size()/2;++j)
            fmpz_poly_mul(next[j],level[2*j],level[2*j+1]);
        if(level.size()&1)fmpz_poly_swap(next.back(),level.back());
        level.swap(next);
    }
    fmpz_poly_swap(out,level.front());
}
