#include "common.hpp"
#include <numeric>

namespace sp {
namespace {
struct Search {
    const Local& L;
    const fmpz_poly_struct* leaves;
    Run& run;
    const zassenhaus_prune_struct* prune;
    Z P, numerator;
    Poly g, a, b, temp;
    Ids ids, chosen;
    std::vector<Z> constants;
    std::vector<unsigned char> possible;
    slong width=0;
    uint64_t count=0;
    bool switch_now=false;
    Search(const Local& l,Run& r,const zassenhaus_prune_struct* z)
        :L(l),run(r),prune(z),ids(l.r()),constants(l.r()+1){
        std::iota(ids.begin(),ids.end(),0);
        fmpz_poly_set(g,L.f);chosen.reserve(l.r());
    }
    // Reachable suffix degrees and a complementary-pair symmetry break.
    void prepare(){
        width=g.degree()/2+1;
        possible.assign((ids.size()+1)*width,0);
        possible[ids.size()*width]=1;
        for(slong j=(slong)ids.size()-1;j>=0;--j){
            slong m=leaves[ids[j]].length-1;
            auto* row=possible.data()+j*width;
            std::copy_n(row+width,width,row);
            for(slong t=m;t<width;++t)row[t]|=row[width+t-m];
        }
        fmpz_set(constants[0],g.c(g.degree()));
        fmpz_mul(numerator,constants[0],g.c(0));
    }
    bool test(){
        auto& v=constants[chosen.size()];
        ++count;++run.st.candidates;
        if((count&511)==0 && run.expired())return false;
        if(!fmpz_is_zero(numerator)&&(fmpz_is_zero(v)||!fmpz_divisible(numerator,v)))return false;
        modular_product(temp,leaves,chosen.data(),chosen.size(),P);
        fmpz_poly_scalar_mul_fmpz(a,temp,constants[0]);
        fmpz_poly_scalar_smod_fmpz(a,a,P);fmpz_poly_primitive_part(a,a);
        ++run.st.divisions;
        return a.degree()>0 && a.degree()<g.degree() && fmpz_poly_divides(b,g,a);
    }
    bool visit(slong pos,slong target,bool first_only){
        slong end=first_only?pos+1:(slong)ids.size();
        for(slong j=pos;j<end;++j){
            slong i=ids[j],left=target-(leaves[i].length-1);
            if(left<0||!possible[(j+1)*width+left])continue;
            if(!chosen.empty() && L.power(i)!=L.power(chosen[0]))continue;
            slong k=chosen.size();
            fmpz_mul(constants[k+1],constants[k],leaves[i].coeffs);
            fmpz_smod(constants[k+1],constants[k+1],P);
            chosen.push_back(i);
            if(left ? visit(j+1,left,false) : test())return true;
            chosen.pop_back();
            if(run.status!=Status::Ok)return false;
            if(run.conf.mode==Mode::Switch && count>=run.conf.switch_after){
                switch_now=true;return false;
            }
        }
        return false;
    }
    void search(fmpz_poly_factor_t out){
        while(ids.size()>1){
            if(run.conf.mode==Mode::Switch && count>=run.conf.switch_after){
                switch_now=true;return;
            }
            prepare();chosen.clear();
            bool split=false;
            for(slong t=1;t<width;++t){
                if(!possible[t]||!zassenhaus_prune_degree_is_possible(prune,t))continue;
                if(visit(0,t,t*2==g.degree())){split=true;break;}
                if(switch_now||run.status!=Status::Ok)return;
            }
            if(!split)break;
            fmpz_poly_factor_insert(out,a,L.power(chosen[0]));
            fmpz_poly_swap(g,b);
            Ids rest;
            std::set_difference(ids.begin(),ids.end(),chosen.begin(),chosen.end(),std::back_inserter(rest));
            ids.swap(rest);
        }
        fmpz_poly_factor_insert(out,g,L.power(ids[0]));
    }
};
}

void classical_factor(fmpz_poly_factor_t out,const Local& L,Run& run,
                      const zassenhaus_prune_struct* prune){
    uint64_t t=run.tick();
    Search search(L,run,prune);
    Z A; fmpz_poly_height(A,L.f);
    slong k=recovery(L,A);
    if(k>=run.conf.max_bits){run.status=Status::Limit;return;}
    slong e=make_power(search.P,L.p,k);
    if(search.P.bits()>run.conf.max_bits){run.status=Status::Limit;return;}
    run.st.bits=std::max(run.st.bits,search.P.bits());++run.st.lifts;
    Fac lifted,partial;
    if(run.conf.word_lifting && search.P.bits()<=64)
        word_lift(lifted,L,e,fmpz_get_ui(search.P));
    else fmpz_poly_hensel_lift_once(lifted,L.f,L.mod,e);
    search.leaves=lifted.a.p;
    run.charge(run.st.lift_ns,t);
    search.search(partial);
    if(run.status!=Status::Ok)return;
    if(search.switch_now){
        // Restart from the original component. Within this call we can
        // reuse the unmodified full lift when it has sufficient precision.
        ++run.st.switched;
        Local resumed=L;
        if(run.conf.reuse){resumed.previous=&lifted.a;resumed.modulus=search.P;}
        project_factor(out,resumed,run);
    } else fmpz_poly_factor_concat(out,partial);
}
}
