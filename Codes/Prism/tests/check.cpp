#include <prism.hpp>
#include <algorithm>
#include <cstdio>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <thread>

namespace {
void require(bool ok,const std::source_location& where=std::source_location::current()){
    if(!ok)throw std::runtime_error("Prism verification failed at line "+std::to_string(where.line()));
}
struct Polynomial {
    fmpz_poly_t p;
    Polynomial(){fmpz_poly_init(p);}
    ~Polynomial(){fmpz_poly_clear(p);}
    Polynomial(const Polynomial&)=delete;
    Polynomial& operator=(const Polynomial&)=delete;
};
void check(const fmpz_poly_t f,slong expected,bool matched=false){
    Polynomial original;
    fmpz_poly_set(original.p,f);
    prism::Factors answer,reference;
    prism::Options options;
    options.same_front=matched;options.seed=370008026;
    prism::Statistics stats;
    require(prism::factor(answer,f,options,&stats)==prism::Status::Ok);
    require(fmpz_poly_equal(f,original.p));
    require(answer.size()==expected && prism::reconstructs(answer.get(),f));
    fmpz_poly_factor(reference.get(),f);
    require(sp::same(reference.get(),answer.get()));
    prism::Factors moved(std::move(answer));
    answer=std::move(moved);
    require(sp::same(reference.get(),answer.get()));
    bool threw=false;
    try{(void)answer[expected];}catch(const std::out_of_range&){threw=true;}
    require(threw);
    require(prism::factor(answer.get(),f)==prism::Status::Ok && sp::same(reference.get(),answer.get()));
}
void small(){
    Polynomial f;
    fmpz_poly_set_si(f.p,-24);
    check(f.p,0);
    fmpz_poly_set_coeff_si(f.p,4,12);
    fmpz_poly_pow(f.p,f.p,3);
    fmpz_poly_shift_left(f.p,f.p,7);
    check(f.p,2);
    check(f.p,2,true);
    prism::Factors answer;
    require(prism::factor(answer,f.p)==prism::Status::Ok);
    fmpz_poly_zero(f.p);
    require(prism::factor(answer,f.p)==prism::Status::Zero);
    require(answer.size()==0 && fmpz_is_zero(answer.content()));
    fmpz_poly_set_coeff_si(f.p,128,1);
    fmpz_poly_set_coeff_si(f.p,0,4);
    check(f.p,2);
    fmpz_poly_zero(f.p);
    fmpz_poly_set_coeff_si(f.p,243,3);
    fmpz_poly_set_coeff_si(f.p,0,2);
    check(f.p,1);
    fmpz_poly_zero(f.p);
    fmpz_poly_set_coeff_si(f.p,9,1);
    fmpz_poly_set_coeff_si(f.p,1,2);
    fmpz_poly_set_coeff_si(f.p,0,2);
    fmpz_poly_inflate(f.p,f.p,32);
    check(f.p,1);
    fmpz_poly_zero(f.p);
    fmpz_poly_set_coeff_si(f.p,4,1);
    fmpz_poly_set_coeff_si(f.p,2,3);
    fmpz_poly_set_coeff_si(f.p,0,2);
    // An even quartic may deflate to quadratics without lifting. Force
    // the nondeflated product (X^2+1)(X^2+X+2) to test the bit limit.
    fmpz_poly_set_coeff_si(f.p,1,1);
    fmpz_poly_set_coeff_si(f.p,3,1);
    prism::Options opt;
    opt.max_bits=1;
    require(prism::factor(answer,f.p,opt)==prism::Status::Limit);
    require(answer.size()==0 && fmpz_is_zero(answer.content()));
    check(f.p,2);
}
// Sixty-four distinct monic Eisenstein factors give a known factorization
// at degree 512 and exercise the large-input paths without a timed workload.
void grouped(int threads=1){
    Polynomial f,g;
    fmpz_poly_one(f.p);
    prism::Factors expected;
    fmpz_one(&expected.get()->c);
    for(slong j=1;j<=64;++j){
        fmpz_poly_set_coeff_si(g.p,8,1);
        fmpz_poly_set_coeff_si(g.p,1,2*j);
        fmpz_poly_set_coeff_si(g.p,0,2);
        fmpz_poly_mul(f.p,f.p,g.p);
        fmpz_poly_factor_insert(expected.get(),g.p,1);
    }
    for(bool matched:{false,true}){
        prism::Factors result;
        prism::Options options;
        options.same_front=matched;
        options.threads=threads;
        prism::Statistics stats;
        const int host=flint_get_num_threads();
        require(prism::factor(result,f.p,options,&stats)==prism::Status::Ok);
        require(stats.threads==(threads==prism::auto_threads ? prism::default_threads() : threads));
        require(flint_get_num_threads()==host);
        require(prism::reconstructs(result.get(),f.p) && sp::same(result.get(),expected.get()));
    }
}
void limits(){
    require(prism::Options{}.threads==1);
    require(prism::default_threads()>=1 && prism::default_threads()<=8);
    Polynomial f;
    prism::Factors result;
    prism::Options opt;
    prism::Statistics stats;
    for(int n:{-1,prism::max_threads+1}){
        bool threw=false;
        opt.threads=n;
        try{(void)prism::factor(result,f.p,opt);}
        catch(const std::invalid_argument&){threw=true;}
        require(threw);
    }
#if FLINT_USES_TLS && FLINT_USES_PTHREAD
    flint_set_num_threads(3);
    require(prism::factor(result,f.p,{},&stats)==prism::Status::Zero);
    require(stats.threads==1 && flint_get_num_threads()==3);
    grouped();
    grouped(prism::auto_threads);
    grouped(3);
    flint_set_num_threads(1);
#endif
}
void concurrent(){
    bool ok[3]={};
    std::thread workers[3];
    for(int i=0;i<3;++i)workers[i]=std::thread([&,i](){
        try{small();grouped(i+1);ok[i]=true;}catch(...){}
        flint_cleanup();
    });
    for(auto& t:workers)t.join();
    for(bool passed:ok)require(passed);
}
void extra(const char* path,int count){
    Polynomial f;
    auto stream=std::fopen(path,"rb");
    require(stream);
    int read=fmpz_poly_fread(stream,f.p);
    std::fclose(stream);
    require(read==1);
    prism::Factors result;
    require(prism::factor(result,f.p)==prism::Status::Ok);
    require(prism::reconstructs(result.get(),f.p) && result.size()==count);
}
}
int main(int argc,char** argv){
    flint_set_num_threads(1);
    try{
        small();grouped();limits();
#if FLINT_USES_TLS
        concurrent();
#endif
        for(int j=1;j<argc;j+=2){
            require(j+1<argc);
            extra(argv[j],std::stoi(argv[j+1]));
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
    flint_cleanup_master();
    std::cout<<"Exact products, reference factors, repeated calls, multiple threads and "
             <<(argc-1)/2<<" supplied cases passed\n";
}
