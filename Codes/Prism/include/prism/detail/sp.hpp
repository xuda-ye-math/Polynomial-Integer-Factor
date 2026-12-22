#pragma once
#include <cstdint>
#include <string>
#include <vector>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>

namespace sp {
enum class Mode { Stock, Flint, Van, Classical, Switch, Single, Base, Mixed, Paper, Direct,
                  Eng, Eng3, OneFlint };
// Stock uses the linked library. Flint uses the same upstream front end
// as every paired variant. Direct uses one squarefree part as in Algorithm 1.
struct Config {
    Mode mode = Mode::Single;
    uint64_t seed = 1;
    ulong prime = 0;                // Direct and Paper only
    slong max_bits = 4000000;       // safety limit on one lift
    slong max_primes = 33554432;    // paper mode sieve safety limit
    uint64_t switch_after = 128;    // count candidates, not a time estimate
    int split_limit = 24;           // exact subset filter on small columns
    int column = 0;                 // 0 auto, 1 dense, 2 trailing, 3 trace, 4 one outlier, 5 moments, 6 engineering
    int s_offset = 0;
    bool short_lift = false;
    int spare = -1;
    int primes = 3;
    int word_lifting = 0;
    int guard = 0;                // extra bits beyond r for sparse subset filter
    bool center = true;
    bool grouped_lift = true;
    bool reuse = true;
    bool quick_front = false;
    bool cache_image = true;
    int balance = 0;
    int removal = 0;
    int weight = 0;
    double delta = 0.75;
    bool detailed = false;
    unsigned timeout_ms = 0;
    void (*inspect)(const nmod_poly_factor_struct*,slong,ulong) = nullptr;
};
struct Stats {
    slong p=0, r=0, components=0, branches=0, lifts=0, trials=0, bits=0, s=0;
    slong lll=0, subset_filter=0, trace=0, trailing=0, dense=0, switched=0;
    slong exceptional=0, moment=0, grouped=0;
    uint64_t candidates=0, divisions=0, signature=0;
    uint64_t lift_ns=0, project_ns=0, reduce_ns=0, check_ns=0, core_ns=0;
    int threads=1; // resolved limit, including the caller
};
enum class Status { Ok, Timeout, Limit, BadPrime, Zero };
Mode parse_mode(const std::string& name);
Config preset(Mode mode);
const char* status_name(Status status);
// Caller initializes result. Only Status::Ok supplies a factorization.
// Inputs use ascending coefficients. Content is one signed integer.
Status factor(fmpz_poly_factor_t result, const fmpz_poly_t input,
              const Config& options, Stats& stats);
bool same(const fmpz_poly_factor_t a, const fmpz_poly_factor_t b);
bool reconstructs(const fmpz_poly_factor_t factors, const fmpz_poly_t input);
}
