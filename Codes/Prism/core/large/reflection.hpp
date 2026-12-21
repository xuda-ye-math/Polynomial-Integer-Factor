// Included in sp::large with the lifting and lattice routines in scope.
// Search the complete set of sign words up to simultaneous negation.
// true means that no signed sum lies in the permitted interval. A bucket
// overflow or a work cutoff is always inconclusive.
bool excludes_signs(const Column& values,ulong tol){
    const int n=int(values.size());
    if(n<1||n>38)return false;
    constexpr uint64_t mask=(1ULL<<62)-1;
    uint64_t target=0,a[38];
    for(int j=0;j<n;++j){
        uint64_t v=fmpz_get_ui(values[j]);
        target+=v;a[j]=(2*v)&mask;
    }
    target&=mask;
    int right=(n-1)/2,left=n-1-right;
    const unsigned nr=1U<<right,nl=1U<<left,shift=62-right-1;
    if(tol>=(1ULL<<(shift-1)))return false;
    std::vector<unsigned> head(2*nr,nr);
    std::vector<uint64_t> bucket(nr);
    const uint64_t tail=(1ULL<<shift)-1;
    uint64_t v=0,budget=16ULL*(nr+nl)+2048;
    for(unsigned i=0;i<nr;++i){
        if(i){
            unsigned j=std::countr_zero(i);
            uint64_t delta=a[left+j];
            v=(v+(((i^(i>>1))>>j)&1?delta:-delta))&mask;
        }
        unsigned b=v>>shift;
        bucket[i]=(v&tail)|(uint64_t(head[b])<<shift);head[b]=i;
    }
    v=target;
    for(unsigned i=0;i<nl;++i){
        if(i){
            unsigned j=std::countr_zero(i);
            v=(v-(((i^(i>>1))>>j)&1?a[j]:-a[j]))&mask;
        }
        unsigned b0=((v-tol)&mask)>>shift,b1=((v+tol)&mask)>>shift;
        for(unsigned b=b0;;b=b1){
            for(unsigned j=head[b];j!=nr;j=bucket[j]>>shift){
                if(!--budget)return false;
                uint64_t delta=(v-((uint64_t(b)<<shift)|(bucket[j]&tail)))&mask;
                if(delta<=tol || delta>mask-tol)return false;
            }
            if(b==b1)break;
        }
    }
    return true;
}

static Groups reflection_orbits(const Local& L){
    Ids used(L.r());
    Groups orbits;
    for(slong i=0;i<L.r();++i){
        if(used[i])continue;
        auto* g=L.mod->p+i;
        slong j=i;
        for(;j<L.r();++j){
            auto* u=L.mod->p+j;
            if(used[j]||g->length!=u->length)continue;
            bool same=true;
            for(slong a=0;a<g->length-1;++a){
                ulong c=g->coeffs[a];
                if(((g->length-1-a)&1)&&c)c=L.p-c;
                if(u->coeffs[a]!=c){same=false;break;}
            }
            if(same)break;
        }
        if(j==L.r())return {};
        used[i]=used[j]=1;
        orbits.push_back({i});
        if(j!=i)orbits.back().push_back(j);
    }
    return orbits;
}

// If f is even, reflection permutes the rational blocks. First separate
// their orbits by an even power sum. A genuine orbit is either one block
// or two reflected blocks. In the second case each local pair supplies
// exactly one leaf to either block; no fixed leaf can occur. An odd power
// sum therefore gives a signed subset test on half as many coordinates.
static bool centered_reflection(fmpz_poly_factor_t out,const Local& L,Run& run){
    auto orbits=reflection_orbits(L);
    const slong r=orbits.size(),n=L.n();
    if(r<2||r==L.r()||run.expired())return false;
    const slong J=std::max<slong>(2,std::bit_width(ulong(n-1)));
    const slong even=J-(J&1),odd=J-1+(J&1);
    const bool binary=r<=36;
    const slong s=binary?62:std::max<slong>(32,r*slong(std::bit_width(ulong(r-1)))+(r*r+63)/64-24+
                                         (active.proof?run.conf.s_offset+40:0));
    if(s>(active.proof?2048:480))return false;
    Z height,bound;
    fmpz_poly_height(height,L.f);
    slong e=root_exponent(L);
    if((__int128)(slong(fmpz_bits(L.lc()))+e)*J>run.conf.max_bits)return false;
    fmpz_mul_2exp(bound,L.lc(),e);fmpz_pow_ui(bound,bound,J);fmpz_mul_ui(bound,bound,n);
    slong target=bound.bits()+(binary?r+17:s+3);
    if(target>=run.conf.max_bits)return false;
    Z P;slong exp=make_power(P,L.p,target);
    if(P.bits()>run.conf.max_bits)return false;
    auto t=run.tick();
    Fac lifted;
    if(P.bits()<=64)word_lift(lifted,L,exp,fmpz_get_ui(P));
    else large::lift(lifted,L.f,L.mod,exp);
    auto& st=run.st;
    ++st.lifts;++st.moment;++st.trials;
    st.bits=std::max(st.bits,P.bits());st.s=std::max(st.s,s);
    run.charge(st.lift_ns,t);t=run.tick();
    auto raw=newton(L,lifted,P,J,false);
    Column together(r);
    for(slong j=0;j<r;++j){
        for(auto i:orbits[j])fmpz_add(together[j],together[j],raw[even-1][i]);
        fmpz_mod(together[j],together[j],P);
    }
    round_column(together,P,s);
    Z radius;
    fmpz_mul_2exp(radius,bound,62);fmpz_cdiv_q(radius,radius,P);
    run.charge(st.project_ns,t);t=run.tick();
    Groups proposed;
    if(binary){
        ++st.subset_filter;
        proposed=binary_groups(together,62,false,fmpz_get_ui(radius)+r/2);
    }else{
        Basis U;
        proposed=lattice({together},s,false,run,U,false);
    }
    if(proposed.empty() || proposed.size()>size_t(r/2)){
        run.charge(st.reduce_ns,t);return false;
    }
    Groups leaves;
    for(const auto& part:proposed){
        bool fixed=false;
        Column signs;
        leaves.emplace_back();
        for(auto j:part){
            if(orbits[j].size()==1)fixed=true;
            for(auto i:orbits[j])leaves.back().push_back(i);
            signs.push_back(raw[odd-1][orbits[j][0]]);
        }
        if(fixed)continue;
        bool excludes=false;
        if(signs.size()<=36){
            ++st.subset_filter;
            round_column(signs,P,62);
            excludes=excludes_signs(signs,fmpz_get_ui(radius)+signs.size()/2);
        }else{
            Basis U;
            round_column(signs,P,s);
            auto g=lattice({signs},s,true,run,U,false);
            excludes=!g.empty() && trace.last_rank==0;
        }
        if(!excludes){run.charge(st.reduce_ns,t);return false;}
    }
    run.charge(st.reduce_ns,t);t=run.tick();
    bool ok=certify(out,L,lifted,P,height,leaves,run,-1);
    if(!ok && P.bits()<recovery(L,height))ok=recover_groups(out,L,height,P.bits(),leaves,run);
    run.charge(st.check_ns,t);
    if(ok){++trace.reflections;trace.orbits=std::max(trace.orbits,r);}
    return ok;
}

static bool reflection(fmpz_poly_factor_t out,const Local& L,Run& run){
    if((L.n()&1)||L.p==2||L.r()<8)return false;
    Z c,den;
    fmpz_mul_ui(den,L.lc(),L.n());
    if(!fmpz_divisible(L.f->coeffs+L.n()-1,den))return false;
    fmpz_divexact(c,L.f->coeffs+L.n()-1,den);fmpz_neg(c,c);
    if(c.bits()>run.H/L.n()+slong(std::bit_width(ulong(L.n())))+8)return false;
    Poly f;fmpz_poly_taylor_shift(f,L.f,c);
    for(slong j=1;j<L.n();j+=2)if(!fmpz_is_zero(f.c(j)))return false;
    ModFac shifted;nmod_poly_factor_set(shifted,L.mod);
    const ulong t=fmpz_fdiv_ui(c,L.p);
    if(t)for(slong i=0;i<shifted.a.num;++i){
        auto* g=shifted.a.p+i;nmod_poly_taylor_shift(g,g,t);
    }
    Local M{f,shifted,L.p,L.exp};
    Fac answer;
    if(!centered_reflection(answer,M,run))return false;
    fmpz_neg(c,c);
    for(slong i=0;i<answer.a.num;++i){
        auto* g=answer.a.p+i;fmpz_poly_taylor_shift(g,g,c);
        fmpz_poly_factor_insert(out,g,answer.a.exp[i]);
    }
    return true;
}
