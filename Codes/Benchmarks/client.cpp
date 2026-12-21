// One independent call per public API. No reference factorization, no
// prescreening and no input-dependent choice of the call order.
#include <prism.hpp>
#include "cases.hpp"
#include <algorithm>
#include <array>
#include <cinttypes>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <optional>
#include <random>
#include <sched.h>

namespace {
using Order=std::array<int,3>;
constexpr const char* methods[]={"stock","large","large3"};

uint64_t thread_ns(){
    timespec t;
    if(clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t))throw std::runtime_error("CPU clock");
    return uint64_t(t.tv_sec)*1000000000+t.tv_nsec;
}

uint64_t fingerprint(const sp::Poly& f){
    uint64_t h=sp::mix(f.a.length);
    for(slong j=0;j<f.a.length;++j)
        h=sp::mix(h^fmpz_fdiv_ui(f.c(j),18446744073709551557UL));
    return h;
}

void trial(const std::string& family,slong d,slong b,uint64_t seed,const Order& order,FILE* log){
    uint64_t origin;
    auto f=sp::make_case(family,d,b,seed,&origin);
    if(d!=f.degree())throw std::logic_error("degree mismatch");
    std::array<std::optional<prism::Factors>,3> store;
    std::array<uint64_t,3> wall{},cpu{};
    std::array<prism::Statistics,3> stats{};
    const int core=sched_getcpu();
    if(core<0)throw std::runtime_error("no CPU");
    // The first formal seed of the nine-call protocol. This key is not
    // used to select the input family or to shuffle the three methods.
    const uint64_t key=sp::mix(sp::mix(seed^0x369dea0f31a53f85ULL)+1);
    for(int k:order){
        prism::Options options;
        options.seed=key;
        options.same_front=(k==2);
        prism::Status status=prism::Status::Ok;
        uint64_t u=thread_ns(),t=sp::now();
        auto& out=store[k].emplace();
        if(k==0)fmpz_poly_factor(out.get(),f);
        else status=prism::factor(out,f,options,&stats[k]);
        wall[k]=sp::now()-t;
        cpu[k]=thread_ns()-u;
        if(status!=prism::Status::Ok || !wall[k] || sched_getcpu()!=core)
            throw std::runtime_error("failed call or CPU migration");
    }
    for(int k:order){
        if(!sp::same(store[0]->get(),store[k]->get()) || !prism::reconstructs(store[k]->get(),f))
            throw std::logic_error("inconsistent factors or product");
    }
    if(!log)return;
    std::fprintf(log,"%" PRIu64 ",%016" PRIx64 ",%d,%ld,%ld,%ld,%016" PRIx64 ",%" PRIu64 "\n",
                 seed,origin,core,d,sp::height_bits(f),store[0]->size(),fingerprint(f),key);
    for(int i=0;i<3;++i){
        int k=order[i];
        const auto& a=stats[k];
        std::printf("%" PRIu64 ",%d,%d,%s,%" PRIu64 ",%" PRIu64 ",%ld,%ld,%ld,%ld,%ld,%ld\n",
                    seed,core,i,methods[k],wall[k],cpu[k],a.p,a.r,a.lifts,a.trials,a.lll,a.bits);
    }
}

void run(int argc,char** argv,uint64_t& seed){
    if(argc==6 && std::string(argv[1])=="--input"){
        auto f=sp::make_case(argv[2],std::stol(argv[3]),std::stol(argv[4]),std::stoull(argv[5]));
        for(slong i=0;i<f.a.length;++i){
            if(i)std::putchar(' ');
            fmpz_print(f.c(i));
        }
        std::putchar('\n');return;
    }
    if(argc!=15 || std::string(argv[6])!="1" || std::string(argv[7])!="stock,large,large3" ||
       std::string(argv[8])!="0" || std::string(argv[9])!="-" || std::string(argv[10])!="0")
        throw std::invalid_argument("unsupported one-call protocol");
    const std::string family=argv[1];
    const slong d=std::stol(argv[2]),b=std::stol(argv[3]);
    const uint64_t start=std::stoull(argv[4]);
    const int n=std::stoi(argv[5]),index=std::stoi(argv[11]),stride=std::stoi(argv[12]),warmups=std::stoi(argv[13]);
    if(stride<=0 || index<0 || index>=stride || n<=0 || n%(stride*6) || warmups<0)
        throw std::invalid_argument("incomplete six-order block");
    FILE* log=std::fopen(argv[14],"w");
    if(!log)throw std::runtime_error("input log");
    std::fputs("seed,origin,core,d,H,parts,poly_tag,key\n",log);
    std::puts("seed,core,pos,method,wall_ns,cpu_ns,p,r,lifts,trials,lll,bits");
    for(int j=0;j<warmups;++j){
        seed=sp::mix(start+index+uint64_t(j)*stride+0x8549d32fbc917f26ULL);
        trial(family,d,b,seed,{0,1,2},nullptr);
    }
    Order permutation={0,1,2};
    std::array<Order,6> orders;
    for(auto& v:orders){
        v=permutation;
        std::next_permutation(permutation.begin(),permutation.end());
    }
    std::mt19937_64 rng(sp::mix(start+index+0x91fbf517a9b13e37ULL));
    for(int j=0;j<n/stride;++j){
        if(j%6==0)std::shuffle(orders.begin(),orders.end(),rng);
        seed=start+index+uint64_t(j)*stride;
        trial(family,d,b,seed,orders[j%6],log);
    }
    if(std::fflush(stdout)||std::ferror(log)||std::fclose(log))throw std::runtime_error("write error");
}
}
int main(int argc,char** argv){
    flint_set_num_threads(1);
    uint64_t seed=0;
    try{run(argc,argv,seed);}
    catch(const std::exception& ex){
        std::cerr<<"FAIL seed="<<seed<<" "<<ex.what()<<"\n";return 1;
    }
    flint_cleanup_master();
}
