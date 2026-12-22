#pragma once
#include "sp.hpp"

namespace sp {
// A budget includes the calling thread. Zero explicitly opts into automatic
// sizing. The default stays serial, including in a multithreaded FLINT host.
inline constexpr int auto_threads=0;
inline constexpr int max_threads=32;
int default_threads() noexcept;

// C++ interface to the engineering variant. A zero time budget disables
// time checks. The time budget is cooperative, not a hard process limit.
struct LargeOptions {
    uint64_t seed=1;
    slong max_bits=4000000;
    unsigned timeout_ms=0;
    bool same_front=false;
    bool detailed=false;
    int threads=1;
};

// Initialize out with fmpz_poly_factor_init before calling. Only Ok
// returns a factorization. Stats.p and r concern the initial front end.
Status factor_large(fmpz_poly_factor_t out, const fmpz_poly_t f,
                    const LargeOptions& options, Stats& stats);
}
