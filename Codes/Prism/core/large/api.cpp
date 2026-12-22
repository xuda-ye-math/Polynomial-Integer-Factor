#include "api.hpp"
#include "policy.hpp"
#include <cstdio>
#include <stdexcept>
#if defined(__linux__) && !defined(__EMSCRIPTEN__)
#include <sched.h>
#endif

namespace sp {
int default_threads() noexcept {
#if !FLINT_USES_TLS || (defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__))
    return 1;
#else
    constexpr int ceiling=8;
#if defined(__linux__) && !defined(__EMSCRIPTEN__)
    // Respect affinity (including containers) and count SMT siblings once.
    // Cache only for the current calling thread and its current CPU mask.
    cpu_set_t allowed{};
    if(sched_getaffinity(0,sizeof allowed,&allowed)==0){
        static thread_local cpu_set_t previous{};
        static thread_local int cached=0;
        if(cached && CPU_EQUAL(&allowed,&previous))return cached;
        int cores[ceiling],n=0;
        for(int i=0;i<CPU_SETSIZE && n<ceiling;++i){
            if(!CPU_ISSET(i,&allowed))continue;
            char path[128];
            std::snprintf(path,sizeof path,
                "/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list",i);
            auto* file=std::fopen(path,"r");
            int first;
            bool known=file && std::fscanf(file,"%d",&first)==1;
            if(file)std::fclose(file);
            if(!known){n=std::min(ceiling,CPU_COUNT(&allowed));break;}
            if(std::find(cores,cores+n,first)==cores+n)cores[n++]=first;
        }
        previous=allowed;
        return cached=std::max(1,n);
    }
#endif
    return std::clamp(std::thread::hardware_concurrency(),1u,unsigned(ceiling));
#endif
}

Status factor_large(fmpz_poly_factor_t out, const fmpz_poly_t f,
                    const LargeOptions& options, Stats& stats){
    const int limit=options.threads==auto_threads ? default_threads() : options.threads;
    if(limit<1 || limit>max_threads)
        throw std::invalid_argument("threads must be prism::auto_threads or 1 through 32");
#if !FLINT_USES_TLS || (defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__))
    if(limit!=1)throw std::invalid_argument("this build only supports one thread");
#endif
    struct Guard {
        large::Policy policy=large::active;
        large::Trace trace=large::trace;
        int previous=large::thread_limit;
        // Only borrow the calling thread's FLINT worker allowance. Resizing
        // its global thread pool here would race with independent callers.
        int workers=flint_get_num_threads()>1 ? flint_set_num_workers(0) : 0;
        ~Guard(){
            if(workers)flint_reset_num_workers(workers);
            large::thread_limit=previous;
            large::active=policy;large::trace=trace;
        }
    } guard;
    large::thread_limit=limit;
    large::active=large::defaults(options.same_front);
    auto c=large::tuned(options.same_front);
    c.seed=options.seed;c.max_bits=options.max_bits;
    c.timeout_ms=options.timeout_ms;c.detailed=options.detailed;
    auto status=factor(out,f,c,stats);
    stats.threads=limit;
    return status;
}
}
