#include "api.hpp"
#include "policy.hpp"

namespace sp {
Status factor_large(fmpz_poly_factor_t out, const fmpz_poly_t f,
                    const LargeOptions& options, Stats& stats){
    struct Guard {
        large::Policy policy=large::active;
        large::Trace trace=large::trace;
        ~Guard(){large::active=policy;large::trace=trace;}
    } guard;
    large::active=large::defaults(options.same_front);
    auto c=large::tuned(options.same_front);
    c.seed=options.seed;c.max_bits=options.max_bits;
    c.timeout_ms=options.timeout_ms;c.detailed=options.detailed;
    return factor(out,f,c,stats);
}
}
