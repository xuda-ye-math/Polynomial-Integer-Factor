// A bounded search for small factors. Failing to find a subset has no
// mathematical consequence. Each successful split is checked over Z, and
// every non-singleton is factored again using its own local factors.
struct SmallSearch {
    const Local& L;
    const fmpz_poly_factor_struct* lifted;
    const Z& modulus;
    std::vector<uint64_t> weights,second;
    unsigned long hits=0,passes=0;
    uint64_t tolerance=0;
    std::vector<unsigned char> used;
    Groups parts;
    Ids current;
    slong left;
    long budget;
    bool small_remainder=false;
    const int guard;
    static constexpr uint64_t mask=(1ULL<<62)-1;

    SmallSearch(const Local& loc,const fmpz_poly_factor_t leaves,const Z& P,int spare):
        L(loc),lifted(leaves),modulus(P),weights(L.r()),used(L.r()),left(L.r()),
        budget(360000+4096*L.r()),guard(spare){
        Column x(L.r());
        for(slong i=0;i<L.r();++i){
            auto g=lifted->p+i;
            fmpz_mod(x[i],g->coeffs+g->length-2,P);
        }
        // Extra low-precision additive constraint only. If a monic
        // factor begins with X^m + a X^(m-1) + b X^(m-2), its sum of
        // squared roots is a^2 - 2b. The cutoff is heuristic.
        if(multi::enabled("PRISM_SECOND")){
            Column y(L.r());second.resize(L.r());
            for(slong i=0;i<L.r();++i) {
                const auto* g=lifted->p+i;
                auto a=g->coeffs+g->length-2;
                fmpz_mul(y[i],a,a);
                if(g->length>=3)fmpz_submul_ui(y[i],a-1,2);
                fmpz_mod(y[i],y[i],P);
            }
            round_column(y,P,62);
            for(slong i=0;i<L.r();++i)second[i]=fmpz_get_ui(y[i]);
            auto extra=std::clamp<slong>(P.bits()-21,4,15);
            tolerance=(1ULL<<(62-extra))+L.r();
        }
        round_column(x,P,62);
        for(slong i=0;i<L.r();++i)weights[i]=fmpz_get_ui(x[i]);
    }
    bool found(uint64_t z){
        z&=mask;
        const uint64_t tol=(1ULL<<(62-guard))+L.r();
        if(z>tol && z<=mask-tol)return false;
        if(current.size()>=3){
            ++hits;
            if(!second.empty()){
                uint64_t u=0;
                for(auto i:current)u+=second[i];
                u&=mask;
                if(u>tolerance && u<=mask-tolerance)return false;
            }
            ++passes;
            Z c(1);
            for(auto j:current)fmpz_mul(c,c,lifted->p[j].coeffs);
            fmpz_smod(c,c,modulus);
            if(c.bits()>modulus.bits()-guard || !c.bits() || !fmpz_divisible(L.f->coeffs,c))
                return false;
        }
        auto* f=lifted->p+current[0];
        Poly product;
        if(current.size()>1){
            modular_product(product,lifted->p,current.data(),current.size(),modulus);
            f=&product.a;
        }
        Z h;fmpz_poly_height(h,f);
        if(h.bits()>modulus.bits()-guard || !fmpz_sgn(f->coeffs) ||
           !fmpz_divisible(L.f->coeffs,f->coeffs))return false;
        parts.push_back(current);
        for(auto j:current){used[j]=true;--left;}
        return true;
    }
    // Stop exploring a branch when a successful candidate consumes any
    // index in its prefix. The remaining branches use disjoint indices.
    bool scan(slong start,slong need,uint64_t z){
        if(!need){--budget;return found(z);}
        for(slong i=start;i<=L.r()-need;++i){
            if(budget<=0)return false;
            if(used[i])continue;
            current.push_back(i);
            bool hit=scan(i+1,need-1,z+weights[i]);
            current.pop_back();
            if(hit&&!current.empty())return true;
        }
        return false;
    }
    struct Slot {uint64_t value,ids;int next;};
    std::vector<Slot> entries;
    std::vector<int> heads;
    int shift=0;
    // Store all a-element suffixes by the high bits of their trace.
    // A packed index uses ten bits because r<=1024. The first index
    // of a suffix must be greater than every index in its prefix.
    bool build(slong start,int a,int pos,uint64_t z,uint64_t ids){
        if(!a){
            if(--budget<=0 || entries.size()>=200000)return false;
            int bucket=(z&mask)>>shift;
            entries.push_back({z&mask,ids,heads[bucket]});
            heads[bucket]=int(entries.size()-1);return true;
        }
        for(slong i=start;i<=L.r()-a;++i)if(!used[i] &&
            !build(i+1,a-1,pos+10,z+weights[i],ids|(uint64_t(i)<<pos)))return false;
        return true;
    }
    bool lookup(slong start,int b,int a,uint64_t z){
        if(!b){
            if(--budget<=0)return false;
            const uint64_t tol=(1ULL<<(62-guard))+L.r();
            int lo=((-z-tol)&mask)>>shift,hi=((-z+tol)&mask)>>shift;
            for(int v=lo;;v=hi){
                for(int j=heads[v];j!=-1;j=entries[j].next){
                    if(--budget<=0)return false;
                    uint64_t ids=entries[j].ids;
                    if(slong(ids&1023)<start)continue;
                    uint64_t x=(z+entries[j].value)&mask;
                    if(x>tol && x<=mask-tol)continue;
                    const size_t mark=current.size();
                    for(int q=0;q<a;++q,ids>>=10){
                        slong i=ids&1023;
                        if(used[i])break;
                        current.push_back(i);
                    }
                    bool hit=current.size()==mark+a && found(x);
                    current.resize(mark);
                    if(hit)return true;
                }
                if(v==hi)break;
            }
            return false;
        }
        for(slong i=start;i<=L.r()-a-b && budget>0;++i){
            if(used[i])continue;
            current.push_back(i);
            bool hit=lookup(i+1,b-1,a,z+weights[i]);
            current.pop_back();
            if(hit&&!current.empty())return true;
        }
        return false;
    }
    bool indexed(int k){
        const int a=k/2,b=k-a;
        slong estimate=1;
        for(int j=0;j<a;++j){
            estimate=estimate*(left-b-j)/(j+1);
            if(estimate>200000)return false;
        }
        int buckets=std::clamp(int(std::bit_width(ulong(estimate))),4,guard-2);
        shift=62-buckets;
        heads.assign(1U<<buckets,-1);
        entries.clear();entries.reserve(estimate);
        int skipped=0;slong i=0;
        while(skipped<b){if(!used[i])++skipped;++i;}
        if(!build(i,a,0,0,0))return false;
        lookup(0,b,a,0);
        return true;
    }
    slong propose(){
        for(slong k=1;k<=(active.recovery>=3?10:7) && left>=k && budget>0;++k){
            if(active.recovery>=3 && k>=3 && left>=16){
                if(!indexed(int(k)))break;
            }else scan(0,k,0);
            // After the cheap groups have been removed, a small cofactor
            // may have no group of size 1, 2 or 3. Allow sizes 4 through
            // 6 under the original search and table limits.
            if(k>=(small_remainder?6:3) && parts.empty())break;
            if(k>=4 && L.r()>=360 && multi::current && !multi::current->spare.empty() &&
               multi::enabled("PRISM_EARLY",true) && !parts.empty())break;
        }
        if(parts.empty())return -2;
        if(!left)return -1;
        parts.emplace_back();
        for(slong i=0;i<L.r();++i)if(!used[i])parts.back().push_back(i);
        return slong(parts.size())-1;
    }
};

// Keep the leaves alive in the caller even when no small divisor is
// accepted. They still form a complete lift of this same input component.
struct TrialLift { Fac factors; Z power; };

static bool small_parts(fmpz_poly_factor_t out,const Local& L,Run& run,TrialLift& saved, unsigned depth=0){
    const slong r=L.r(),n=L.n();
    if(!fmpz_is_one(L.lc())||r<(active.recovery>=4?4:14)||r>1024||run.expired())return false;
    Z height;fmpz_poly_height(height,L.f);
    slong biggest=0;
    for(slong i=0;i<r;++i)biggest=std::max(biggest,L.mod->p[i].length-1);
    const int guard=15;
    const slong factor=biggest<=2?2:n<=5*r?4:5;
    slong want=(factor*height.bits()+r-1)/r+guard+4;
    if(active.recovery>=4){
        // For a product with many similar factors the size of the
        // penultimate coefficients is often much smaller than H. Try
        // a short trace lift first. The estimate is only a heuristic.
        const slong root=root_exponent(L);
        slong peak=root;
        for(slong j=1;j<=std::min<slong>(8,n);++j){
            slong b=fmpz_bits(L.f->coeffs+n-j);
            if(b+2>=j*(root-2)){peak=std::max(peak,b);break;}
        }
        const slong floor=(2*height.bits()+n-1)/n;
        const slong goal=std::max(floor,peak+(peak+7)/8);
        want=std::min(want,goal+guard+6);
        if(want>2048 && (want>32768 || want*4>height.bits()))return false;
    }else if(want>2048)return false;
    const auto t=run.tick();
    Z& P=saved.power;
    ulong u=L.p;
    slong e=1;
    while(u<=std::numeric_limits<ulong>::max()/L.p){u*=L.p;++e;}
    fmpz_set_ui(P,u);
    if(want>P.bits()+2 || active.recovery>=2)e=make_power(P,L.p,want);
    if(P.bits()>run.conf.max_bits)return false;
    Fac& lifted=saved.factors;
    if(P.bits()<=64)multi::grouped_lift(lifted,L,e,fmpz_get_ui(P));
    else large::lift(lifted,L.f,L.mod,e);
    ++run.st.lifts;run.st.bits=std::max(run.st.bits,P.bits());
    run.charge(run.st.lift_ns,t);
    auto start=run.tick();
    SmallSearch search(L,lifted,P,guard);
    search.small_remainder=depth>0 && r>36 && r<=96;
    slong skip=search.propose();
    if(std::getenv("PRISM_TRACE_HINT"))
        fprintf(stderr,"hint seed=%lu depth=%u degree=%ld r=%ld first=%lu passed=%lu left=%ld groups=%zu\n",
            (ulong)run.conf.seed,depth,n,r,search.hits,search.passes,search.left,search.parts.size());
    trace.searched+=360000+4096*r-search.budget;
    run.charge(run.st.project_ns,start);
    if(skip==-2 || search.parts.size()<2)return false;
    start=run.tick();
    Fac pieces;
    bool ok=certify(pieces,L,lifted,P,height,search.parts,run,skip);
    run.charge(run.st.check_ns,start);
    if(!ok||pieces.a.num!=slong(search.parts.size()))return false;
    Fac answer;
    ModPoly a(L.p),b(L.p);
    for(slong j=0;j<pieces.a.num;++j){
        if(run.expired())return false;
        const auto& group=search.parts[j];
        Poly f;fmpz_poly_set(f,pieces.a.p+j);
        if(!matches(f,group,L,a,b))return false;
        if(group.size()==1){fmpz_poly_factor_insert(answer,f,L.exp);continue;}
        if(f.degree()<=3){
            Fac direct;
            fmpz_poly_factor(direct,f);
            if(!fmpz_is_one(&direct.a.c))return false;
            for(slong i=0;i<direct.a.num;++i)
                fmpz_poly_factor_insert(answer,direct.a.p+i,direct.a.exp[i]*L.exp);
            continue;
        }
        // The quotient has already passed exact division, product and
        // modular image checks. Rebuild its entire local data at a new
        // squarefree prime. Never transfer lifted leaves between primes.
        if(j==skip && group.size()>36 && depth<3 && f.degree()<n &&
           fmpz_is_one(f.c(f.degree())) && L.mult==nullptr){
            bool done=false;
            const ulong span=std::max<ulong>(1024,4*ulong(f.degree())+127);
            ulong p=n_nextprime(span+mix(run.conf.seed+L.p+depth)%span,1);
            int tried=0;
            ulong previous_prime=0;
            for(int step=0;step<32 && tried<2;++step,p=n_nextprime(p,1)){
                if(run.expired())return false;
                ModFac mod;
                ulong use=p;
                if(step!=0 || !multi::reuse(mod,use,f,L,group.size(),depth,run)){
                    if(p==L.p || p==previous_prime || !fmpz_fdiv_ui(f.c(0),p))continue;
                    ModPoly image(p);
                    fmpz_poly_get_nmod_poly(image,f);
                    if(image.a.length!=f.a.length || !squarefree(image))continue;
                    factor_image(mod,image);
                }
                previous_prime=use;
                ++tried;
                if(std::getenv("PRISM_TRACE_RETRY"))
                    fprintf(stderr,"seed=%lu depth=%u remaining_degree=%ld old_p=%lu old_r=%zu new_p=%lu new_r=%ld\n",
                        (ulong)run.conf.seed,depth,f.degree(),L.p,group.size(),use,mod.a.num);
                if(mod.a.num==1){
                    fmpz_poly_factor_insert(answer,f,L.exp);
                    done=true;
                    break;
                }
                if(mod.a.num<2 || size_t(mod.a.num)>=group.size())continue;
                Local fresh{f,mod,use,L.exp};
                TrialLift scratch;
                Fac pieces2;
                if(small_parts(pieces2,fresh,run,scratch,depth+1)){
                    fmpz_poly_factor_concat(answer,pieces2);
                    done=true;
                    break;
                }
                if(run.status!=Status::Ok)return false;
            }
            if(done)continue;
        }
        // Each exact monic divisor with these images has these same
        // Hensel leaves, by uniqueness of the lift at this prime.
        ModFac local;Fac previous;
        for(auto i:group){
            nmod_poly_factor_insert(local,L.mod->p+i,1);
            fmpz_poly_factor_insert(previous,lifted.a.p+i,1);
        }
        if(local.a.num!=slong(group.size()) || previous.a.num!=local.a.num)
            throw std::runtime_error("lost a coprime local factor");
        Local M{f,local,L.p,L.exp,nullptr,nullptr,previous,P};
        frozen_projection(answer,M,run);
        if(run.status!=Status::Ok)return false;
    }
    fmpz_poly_factor_concat(out,answer);
    trace.peeled+=pieces.a.num-(skip>=0);
    return true;
}
