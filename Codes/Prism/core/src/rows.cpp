#include "common.hpp"
#include <numeric>

namespace sp {
namespace {
Groups units(slong r){
    Groups result;
    for(slong i=0;i<r;++i)result.push_back({i});
    return result;
}
}

// Exact short-row coverage as in EarlyRows. Reliability does not depend on
// the LLL floating-point decisions. If we have no useful rows, certification
// of the finest possible partition is always safe.
Groups gram_groups(const std::vector<Z>& col,slong s,Run& run,bool fixed,bool asymmetric){
    const slong r=col.size();
    Ids active;
    Groups groups;
    for(slong i=0;i<r;++i){
        if(!fixed && fmpz_is_zero(col[i]))groups.push_back({i});
        else active.push_back(i);
    }
    const slong h=active.size(),m=h+1;
    if(h<2)return units(r);
    Mat B(m,m),G(m,m);
    const slong w=fixed?0:std::clamp(run.conf.weight,0,12);
    Z S;S.pow2(s);
    auto reset=[&]{
        fmpz_mat_zero(B);
        for(slong i=0;i<h;++i){
            fmpz_set_ui(B.at(i,i),1UL<<w);
            fmpz_set(B.at(i,h),col[active[i]]);
        }
        fmpz_set(B.at(h,h),S);
    };
    reset();
    slong k=(fixed||asymmetric)?r:r/2;
    Z bound(k/2),prev(1);
    fmpz_mul(bound,bound,bound);fmpz_add_ui(bound,bound,k<<(2*w));
    fmpz_lll_t ctx;
    fmpz_lll_context_init(ctx,fixed?0.99:run.conf.delta,0.51,Z_BASIS,APPROX);
    if(std::getenv("PRISM_TRACE_REDUCE"))fprintf(stderr,"LLL matrix seed=%lu leaves=%ld active=%ld bits=%ld\n",(ulong)run.conf.seed,(slong)r,(slong)h,(slong)s);
    ++run.st.lll;
    if(!fixed && run.conf.mode!=Mode::Base && run.conf.mode!=Mode::Direct && s<500) {
        // The unchecked double kernel can fail. Rebuild from scratch for
        // FLINT's regular wrapper if that happens.
        int res=run.conf.removal==1?fmpz_lll_d_with_removal(B,nullptr,bound,ctx):
                run.conf.removal==2?fmpz_lll_d_with_removal_knapsack(B,nullptr,bound,ctx):
                fmpz_lll_d(B,nullptr,ctx);
        if(res==-1) {
            reset();fmpz_lll(B,nullptr,ctx);
        }
    } else fmpz_lll(B,nullptr,ctx);
    Z z;
    for(slong i=0;i<m;++i){
        fmpz_neg(z,B.at(i,h));
        if(w)fmpz_mul_2exp(z,z,w);
        for(slong j=0;j<h;++j){
            if(w && (fmpz_get_ui(B.at(i,j))&((1UL<<w)-1)))
                throw std::runtime_error("LLL scaled coordinate");
            fmpz_addmul(z,B.at(i,j),col[active[j]]);
        }
        fmpz_fdiv_r_2exp(z,z,s+w);
        if(!fmpz_is_zero(z))throw std::runtime_error("LLL lattice mismatch");
    }
    fmpz_mat_gram(G,B);
    Ids rows,perm(m);
    std::iota(perm.begin(),perm.end(),0);
    if(fixed){
        Z radius;radius.pow2(24*r);
        for(slong i=0;i<m;++i)
            if(fmpz_cmp(G.at(i,i),radius)<=0)rows.push_back(i);
    }
    Z den,square;square.pow2(2*(s+h*w));
    if(fmpz_mat_fflu(G,den,perm.data(),G,1)!=m || !fmpz_equal(den,square) ||
       !std::is_sorted(perm.begin(),perm.end()))
        throw std::runtime_error("LLL Gram determinant mismatch");
    slong take=0;
    for(slong j=0;j<m;++j){
        fmpz_mul(z,prev,bound);
        if(fmpz_cmp(G.at(j,j),z)<=0)take=j+1;
        fmpz_set(prev,G.at(j,j));
    }
    for(slong i=0;i<take;++i)rows.push_back(i);
    // The all-ones row never separates two active columns.
    slong first=groups.size();
    for(slong j=0;j<h;++j){
        slong pos=first;
        for(;pos<(slong)groups.size();++pos){
            slong i=groups[pos][0];
            bool eq=true;
            for(slong row:rows)if(!fmpz_equal(B.at(row,i),B.at(row,j))){eq=false;break;}
            if(eq)break;
        }
        if(pos==(slong)groups.size())groups.emplace_back();
        groups[pos].push_back(j);
    }
    for(slong pos=first;pos<(slong)groups.size();++pos)
        for(slong& j:groups[pos])j=active[j];
    return groups;
}

// The symmetric search uses floor(r/2) unless given an explicit radius.
// Omit one active index when all true blocks meet the distance test.
// The asymmetric search keeps the index to allow one exceptional block.
// Separation suffices. Extra splits must pass the exact checks.
Groups binary_groups(const std::vector<Z>& col,slong s,bool asymmetric,uint64_t radius,int balance){
    const unsigned r=col.size();
    if(r>42||s<24||s>63)throw std::invalid_argument("unsupported subset dimensions");
    const uint64_t mask=(1ULL<<s)-1,tol=radius?radius:r/2;
    uint64_t a[42]={};
    unsigned coords[42],h=0;
    Groups answer;
    for(unsigned i=0;i<r;++i){
        uint64_t v=fmpz_get_ui(col[i]);
        if(!v)answer.push_back({(slong)i});
        else{a[h]=v;coords[h++]=i;}
    }
    if(h<2)return units(r);
    // With at most one exceptional true block all small blocks must be
    // covered, including the one at the anchor. Do not take complements.
    const unsigned len=h-(asymmetric?0:1);
    const unsigned right=std::clamp(int(h/2)+std::clamp(balance,-2,2),1,std::min(22,int(len)));
    const unsigned left=len-right;
    const unsigned nr=1u<<right, nl=1u<<left;
    const unsigned shift=s-right-1;
    if(tol>=(1ULL<<(shift-1)))return units(r);
    // The bucket determines the high bits. Reuse them for the link,
    // and use the Gray-code rank as an implicit subset mask.
    const uint64_t tail=(1ULL<<shift)-1;
    std::vector<unsigned> head(2*nr,nr);
    std::vector<uint64_t> table(nr);
    uint64_t v=0;
    for(unsigned i=0;i<nr;++i){
        if(i){
            unsigned j=std::countr_zero(i);
            uint64_t delta=a[left+j];
            v=(v+(((i^(i>>1))>>j)&1?delta:-delta))&mask;
        }
        unsigned j=v>>shift;
        table[i]=(v&tail)|(uint64_t(head[j])<<shift);head[j]=i;
    }
    uint64_t parts[42]={(1ULL<<h)-1};
    unsigned npart=1,hits=0;
    uint64_t budget=16ULL*(nr+nl)+2048;
    v=0;
    for(unsigned i=0;i<nl;++i){
        unsigned lo=i^(i>>1);
        if(i){
            unsigned j=std::countr_zero(i);
            v=(v+((lo>>j)&1?a[j]:-a[j]))&mask;
        }
        unsigned b0=((-v-tol)&mask)>>shift, b1=((-v+tol)&mask)>>shift;
        for(unsigned b=b0;;b=b1){
            for(unsigned j=head[b];j!=nr;j=table[j]>>shift){
                if(!--budget)return units(r);
                uint64_t residue=(v+(uint64_t(b)<<shift)+(table[j]&tail))&mask;
                if(residue>tol && residue<=mask-tol)continue;
                // Degenerate columns can give many collisions. Singleton
                // refinement is safe, and an inconclusive trial is retried.
                if(++hits>1024)return units(r);
                uint64_t take=lo|(uint64_t(j^(j>>1))<<left);
                unsigned count=npart;
                for(unsigned k=0;k<count;++k){
                    uint64_t split=parts[k]&take;
                    if(split && split!=parts[k]){
                        parts[k]^=split;parts[npart++]=split;
                    }
                }
                if(npart==h)return units(r);
            }
            if(b==b1)break;
        }
    }
    for(unsigned i=0;i<npart;++i){
        auto& group=answer.emplace_back();
        for(uint64_t bits=parts[i];bits;bits&=bits-1)
            group.push_back(coords[std::countr_zero(bits)]);
    }
    return answer;
}
}
