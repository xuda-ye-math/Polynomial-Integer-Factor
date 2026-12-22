#pragma once
#include "common.hpp"
#include "edf.hpp"
#include "multi.hpp"

// Optional large-input strategies. The original benchmark uses none of these
// controls. Counters are per-thread and reset on entry to a new factorization.
namespace sp::large {
struct Policy {
    int threshold=28;  // local factor count that enables a new trial
    int probes=0;      // number of usable extra primes
    int columns=0;     // columns in the first lattice batch
    int scale=100;     // projection bit budget in percent
    int stages=1;      // maximum number of batches on one lift
    int scheme=0;      // choice of additive coordinates
    int units=0;       // direct trial for many small rational factors
    int front=0;       // optional alternate modular front end
    int proof=0;       // coverage certificate implementation
    int product=0;
    int recovery=0;
    int finite=0;
    int degree=0;
    int wide=0;
    int bundle=0;
    int adaptive=0;
    // A benchmark may disable one of the later decisions, keeping the
    // remaining settings fixed. Zero uses every enabled decision.
    int omit=0;
    bool feature(int n) const {return adaptive>=n && omit!=n;}
    int structure=0;   // separate algebraic recognition benchmark
    int translation=0;
    int schedule=0;    // update future projections lazily in candidate LLL
    bool enabled() const {return probes||columns||units||front||product||recovery||finite||degree||wide||proof||translation||structure;}
};
struct Trace {
    slong actual_p=0,actual_r=0,probed=0,changed=0,first_rank=0,last_rank=0;
    slong batches=0,width=0,reverted=0,singles=0,front=0,discarded=0;
    slong reflections=0,orbits=0,grids=0,peeled=0,searched=0,packed=0,degree_trials=0,degree_done=0,wide=0,merged=0,raw_rank=0;
    slong prime_ns=0,lll_ns=0,proof_ns=0;
    slong fast=0,swaps=0,failed=0,fault=0,reciprocal=0,digits=0;
    slong radicals=0,translated=0;
    slong symmetries=0,inflations=0,fibres=0,fixed_orbits=0,centers=0,cofactors=0;
};
bool sum_of_radicals(const fmpz_poly_t f,Run& run);
bool compose(fmpz_poly_factor_t out,const fmpz_poly_t g,slong d,slong exp,Run& run);
bool two_word_lift(fmpz_poly_factor_t out,const Local& L,slong e);
bool digit_lift(fmpz_poly_factor_t out,const Local& L,slong e);
void lift(fmpz_poly_factor_t out,const fmpz_poly_t f,const nmod_poly_factor_t local,slong e);
bool small_factor(ModFac& factors,const ModPoly& image);
bool squarefree(const nmod_poly_struct* f);
inline thread_local Policy active;
inline thread_local Trace trace;
inline Policy defaults(bool same_front=false){
    Policy p;
    p.probes=2;p.units=1;p.product=3;p.recovery=5;
    p.finite=7;p.front=7;p.degree=12;p.wide=2;p.adaptive=same_front?9:21;
    p.bundle=3;p.translation=1;p.proof=7;p.schedule=1;
    if(same_front){p.probes=0;p.degree=0;p.front=0;p.finite=0;}
    return p;
}
inline Config tuned(bool same_front=false){
    Config c=preset(same_front?Mode::Eng3:Mode::Eng);
    c.weight=4;c.delta=0.82;c.s_offset=48;
    return c;
}
inline void record(const Local& L){
    if(L.r()>=trace.actual_r){trace.actual_r=L.r();trace.actual_p=L.p;}
}
}
