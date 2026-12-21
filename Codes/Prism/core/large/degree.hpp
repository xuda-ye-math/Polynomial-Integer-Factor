// A true integer divisor has the same degree in every full-degree image.
// The input here is primitive and squarefree. We store only d<=n/2;
// complements account for all larger proper divisors.
static void admit(std::vector<unsigned char>& subset,slong d){
    for(slong j=slong(subset.size())-1;j>=d;--j)subset[j]|=subset[j-d];
}

// For every omitted leaf i, masks[t] stores the union (not a particular
// witness) of the subsets of degree t avoiding i. Bit j therefore tells
// us whether some admissible subset separates j from i in this direction.
Groups forced(const Ids& lengths,const std::vector<unsigned char>& allowed){
    const slong r=lengths.size(),m=slong(allowed.size())-1;
    if(r<1||r>64)throw std::invalid_argument("bundle size");
    std::vector<uint64_t> masks(m+1),separates(r);
    for(slong i=0;i<r;++i){
        std::fill(masks.begin(),masks.end(),0);
        for(slong k=0;k<r;++k){
            const slong d=lengths[k];
            if(k==i||d>m)continue;
            uint64_t bit=1ULL<<k;
            for(slong j=m;j>d;--j){
                uint64_t x=masks[j-d];
                if(x)masks[j]|=x|bit;
            }
            masks[d]|=bit;
        }
        for(slong j=1;j<=m;++j)if(allowed[j])separates[i]|=masks[j];
    }
    Groups result;
    for(slong j=0;j<r;++j){
        auto mate=[&](const Ids& g){
            return !(separates[g.front()]&(1ULL<<j))&&!(separates[j]&(1ULL<<g.front()));
        };
        auto q=std::find_if(result.begin(),result.end(),mate);
        if(q==result.end())result.push_back({j});
        else q->push_back(j);
    }
    return result;
}

static Ids degrees_of(const nmod_poly_factor_struct* image){
    Ids lengths(image->num);
    for(slong i=0;i<image->num;++i)lengths[i]=image->p[i].length-1;
    return lengths;
}

static void join(ModFac& final,const nmod_poly_factor_struct* leaves,const Groups& groups){
    ModPoly g(leaves->p[0].mod.n);
    for(const auto& part:groups){
        nmod_poly_one(g);
        for(auto j:part)nmod_poly_mul(g,g,leaves->p+j);
        nmod_poly_factor_insert(final,g,1);
    }
    if(final.a.num!=slong(groups.size()))throw std::logic_error("lost degree class");
}

struct Profile {
    ModFac mod;
    Ids lengths;
    // When only the distinct degrees were requested, split the selected
    // image on demand. The list of lengths is in that order.
    Ids block_degrees;
    void build(const ModPoly& f,bool keep){
        if(small_factor(mod,f)){
            lengths=degrees_of(mod);return;
        }
        slong n=f.a.length-1;
        Ids d(n);slong* ptr=d.data();
        nmod_poly_factor_distinct_deg(mod,f,&ptr);
        for(slong i=0;i<mod.a.num;++i){
            if(d[i]<=0||(mod.a.p[i].length-1)%d[i])
                throw std::logic_error("invalid distinct degree");
            for(slong j=0;j<mod.a.p[i].length-1;j+=d[i])lengths.push_back(d[i]);
        }
        if(keep){d.resize(mod.a.num);block_degrees.swap(d);}
    }
    void expand(){
        if(block_degrees.empty())return;
        ModFac full;
        for(slong i=0;i<mod.a.num;++i){
            auto g=mod.a.p+i;
            if(g->length-1==block_degrees[i])nmod_poly_factor_insert(full,g,1);
            else nmod_poly_factor_equal_deg(full,g,block_degrees[i]);
        }
        if(degrees_of(full)!=lengths)throw std::logic_error("degree order mismatch");
        nmod_poly_factor_swap(full,mod);block_degrees.clear();
    }
};

// Return true only for a certificate of irreducibility. Otherwise, when
// possible, save a new, shorter list of coprime modular factors in reduced.
// Every rational block is a union of the chosen classes, so all subsequent
// additive tests and exact reconstruction work on these products directly.
static bool degree_filter(const Local& L,Run& run,ModFac& reduced){
    const slong n=L.n(),m=n/2;
    const int count=active.degree;
    if(!count||L.mult||n>4096)return false;
    std::vector<unsigned char> allowed(m+1),possible(m+1);
    auto first=degrees_of(L.mod);
    allowed[0]=1;
    for(auto d:first)admit(allowed,d);
    std::vector<std::unique_ptr<Profile>> candidates;
    ulong p=2;
    slong good=0;
    for(int t=0;t<3*count+6&&good<count;++t,p=n_nextprime(p,1)){
        if(run.expired())return false;
        if(p==L.p || fmpz_fdiv_ui(L.lc(),p)==0)continue;
        ModPoly f(p);
        fmpz_poly_get_nmod_poly(f,L.f);
        if(!squarefree(f))continue;
        ++good;++trace.degree_trials;
        nmod_poly_make_monic(f,f);
        std::fill(possible.begin(),possible.end(),0);
        possible[0]=1;
        auto profile=std::make_unique<Profile>();
        profile->build(f,active.bundle>=2);
        for(auto d:profile->lengths)admit(possible,d);
        slong left=0;
        for(slong j=1;j<=m;++j){allowed[j]&=possible[j];left+=allowed[j];}
        if(!left){++trace.degree_done;return true;}
        if(active.bundle>=2 && profile->lengths.size()<=64)candidates.emplace_back(std::move(profile));
        // Likely equal-size factors warrant an early attempt. This
        // condition only shortens the list of sieve primes.
        if(active.bundle>=3 && n%2==0 && allowed[m] && good>=3 && (left<=2||good>=5))break;
    }
    if(!active.bundle||first.size()>64)return false;
    Groups best=forced(first,allowed);
    Profile* choice=nullptr;
    for(auto& ptr:candidates){
        if(best.size()<=2)break;
        auto g=forced(ptr->lengths,allowed);
        if(g.size()<best.size()){best=std::move(g);choice=ptr.get();}
    }
    if(best.size()<=1){++trace.degree_done;return true;}
    if(best.size()>=size_t(L.r()))return false;
    if(choice)choice->expand();
    auto leaves=choice?&choice->mod.a:L.mod;
    join(reduced,leaves,best);
    trace.merged+=leaves->num-reduced.a.num;
    trace.raw_rank=std::max(trace.raw_rank,leaves->num);
    if(choice)++trace.changed;
    return false;
}
