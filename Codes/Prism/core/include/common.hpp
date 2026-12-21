#pragma once
#include "sp.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <chrono>
#include <stdexcept>
#include <limits>
#include <utility>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>
#include <flint/ulong_extras.h>

namespace sp {
struct Z {
    fmpz v=0;
    Z() = default;
    explicit Z(slong x) { fmpz_set_si(&v,x); }
    Z(const Z& a) { fmpz_set(&v,&a.v); }
    Z(Z&& a) noexcept :v(std::exchange(a.v,0)){}
    Z& operator=(Z a) noexcept {fmpz_swap(&v,&a.v);return *this;}
    ~Z(){fmpz_clear(&v);}
    operator fmpz*(){return &v;}
    operator const fmpz*()const{return &v;}
    slong bits() const {return fmpz_bits(&v);}
    void pow2(slong b) { fmpz_one(&v); fmpz_mul_2exp(&v,&v,b); }
};
struct Poly {
    fmpz_poly_struct a{};
    Poly(){fmpz_poly_init(&a);}
    Poly(const Poly& x):Poly(){fmpz_poly_set(&a,&x.a);}
    Poly(Poly&& x) noexcept :Poly(){fmpz_poly_swap(&a,&x.a);}
    ~Poly(){fmpz_poly_clear(&a);}
    Poly& operator=(Poly x)noexcept{fmpz_poly_swap(&a,&x.a);return *this;}
    operator fmpz_poly_struct*(){return &a;}
    operator const fmpz_poly_struct*()const{return &a;}
    slong degree() const{return a.length-1;}
    const fmpz* c(slong j) const {return a.coeffs+j;}
    fmpz* c(slong j) {return a.coeffs+j;}
};
struct Fac {
    fmpz_poly_factor_struct a;
    Fac(){fmpz_poly_factor_init(&a);}
    ~Fac(){fmpz_poly_factor_clear(&a);}
    Fac(const Fac&)=delete;
    Fac& operator=(const Fac&)=delete;
    operator fmpz_poly_factor_struct*(){return &a;}
    operator const fmpz_poly_factor_struct*()const{return &a;}
};
struct ModPoly {
    nmod_poly_struct a;
    explicit ModPoly(ulong p){nmod_poly_init(&a,p);}
    ~ModPoly(){nmod_poly_clear(&a);}
    ModPoly(const ModPoly&)=delete;
    ModPoly& operator=(const ModPoly&)=delete;
    operator nmod_poly_struct*(){return &a;}
    operator const nmod_poly_struct*()const{return &a;}
};
struct ModFac {
    nmod_poly_factor_struct a;
    ModFac(){nmod_poly_factor_init(&a);}
    ~ModFac(){nmod_poly_factor_clear(&a);}
    ModFac(const ModFac&)=delete;
    operator nmod_poly_factor_struct*(){return &a;}
    operator const nmod_poly_factor_struct*()const{return &a;}
};
struct Mat {
    fmpz_mat_struct a;
    Mat(slong m,slong n){fmpz_mat_init(&a,m,n);}
    ~Mat(){fmpz_mat_clear(&a);}
    Mat(const Mat&)=delete;
    operator fmpz_mat_struct*(){return &a;}
    fmpz* at(slong i,slong j){return fmpz_mat_entry(&a,i,j);}
};
inline uint64_t mix(uint64_t v){
    v+=0x9e3779b97f4a7c15ULL;
    v=(v^(v>>30))*0xbf58476d1ce4e5b9ULL;
    v=(v^(v>>27))*0x94d049bb133111ebULL;
    return v^(v>>31);
}
struct RNG {
    flint_rand_t state;
    explicit RNG(uint64_t seed){
        flint_rand_init(state);flint_rand_set_seed(state,mix(seed),mix(seed+1));
    }
    ~RNG(){flint_rand_clear(state);}
    RNG(const RNG&)=delete;
    void draw(Z& out,const Z& limit){fmpz_randm(out,state,limit);}
};
inline uint64_t now(){return std::chrono::duration_cast<std::chrono::nanoseconds>(
    std::chrono::steady_clock::now().time_since_epoch()).count();}
struct Run {
    const Config& conf;
    Stats& st;
    RNG rng;
    uint64_t deadline;
    slong d, H;
    Status status=Status::Ok;
    Run(const Config& c,Stats& s,slong degree,slong height):
      conf(c),st(s),rng(c.seed),deadline(c.timeout_ms?now()+1000000ULL*c.timeout_ms:0),d(degree),H(height){}
    bool expired(){if(deadline && now()>=deadline){status=Status::Timeout;return true;}return false;}
    uint64_t tick()const {return conf.detailed?now():0;}
    void charge(uint64_t& total,uint64_t start)const {if(conf.detailed) total+=now()-start;}
};
struct Local {
    const fmpz_poly_struct* f;
    const nmod_poly_factor_struct* mod;
    ulong p;
    slong exp;
    const slong* mult=nullptr;
    const nmod_poly_struct* word_image=nullptr;
    const fmpz_poly_factor_struct* previous=nullptr;
    const fmpz* modulus=nullptr;
    slong n()const{return f->length-1;}
    slong r()const{return mod->num;}
    const fmpz* lc()const{return f->coeffs+n();}
    slong power(slong i)const{return mult?mult[i]:exp;}
};
inline slong height_bits(const fmpz_poly_t f){
    Z a; fmpz_poly_height(a,f); if(!a.bits())return 0;
    fmpz_sub_ui(a,a,1);return 1+a.bits();
}
inline slong recovery(const Local& L,const Z& A){
    return L.n()+A.bits()+fmpz_bits(L.lc())+(std::bit_width((ulong)L.n()+1)+1)/2+1;
}
inline slong make_power(Z& P,ulong p,slong k){
    if(p==2){P.pow2(k);return k;}
    slong e=std::max<slong>(1,std::ceil(k/std::log2((double)p)));
    fmpz_set_ui(P,p);fmpz_pow_ui(P,P,e);
    while(P.bits()<=k){fmpz_mul_ui(P,P,p);++e;}
    Z q;fmpz_fdiv_q_ui(q,P,p);
    while(q.bits()>k){fmpz_set(P,q);--e;fmpz_fdiv_q_ui(q,P,p);}
    return e;
}
using Ids=std::vector<slong>;
using Groups=std::vector<Ids>;
void modular_product(Poly& out,const fmpz_poly_struct* lifted,const slong* ids,slong len,const Z& P);
void record_local(const Local& L,Run& run);
void prototype(fmpz_poly_factor_t out,const fmpz_poly_t F,Run& run);
void paper_lift(fmpz_poly_factor_t out,const Local& L,const Z& P);
void project_factor(fmpz_poly_factor_t out,const Local& L,Run& run);
void word_lift(fmpz_poly_factor_t out,const Local& L,slong exponent,ulong P);
void classical_factor(fmpz_poly_factor_t out,const Local& L,Run& run,const zassenhaus_prune_struct* prune);
void direct_column(std::vector<Z>& v,const Local& L,const fmpz_poly_factor_t lifted,
                   const Poly& u,const Z& P);
Groups gram_groups(const std::vector<Z>& col,slong s,Run& run,bool fixed,bool asymmetric=false);
Groups binary_groups(const std::vector<Z>& col,slong s,bool asymmetric=false,
                     uint64_t radius=0,int balance=0);
}
