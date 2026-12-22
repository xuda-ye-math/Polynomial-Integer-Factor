#pragma once
#include "common.hpp"
#include <atomic>
#include <cstdlib>
#include <memory>
#include <numeric>
#include <thread>
#include <vector>

namespace sp::large {
// Workers start with a budget of one, so nested work cannot create a
// second team. factor_large scopes this limit to the current call.
inline thread_local int thread_limit=1;

// Every caller passes a squarefree, full-degree image. FLINT's equal-degree
// decomposition is independent for different distinct-degree blocks.
inline void factor_image(ModFac& factors, const ModPoly& image) {
    const slong n = image.a.length - 1;
    if (n < 512 || nmod_poly_deflation(image) > 1) {
        nmod_poly_factor(factors, image);
        return;
    }
    const int cap = thread_limit;
    using Clock = std::chrono::steady_clock;
    auto start = Clock::now();
    ModPoly monic(image.a.mod.n);
    nmod_poly_make_monic(monic, image);
    ModFac blocks;
    std::vector<slong> degrees(n + 1);
    slong* d = degrees.data();
    nmod_poly_factor_distinct_deg(blocks, monic, &d);
    auto split = Clock::now();
    const slong count = blocks.a.num;
    if (count < 1 || count > n) throw std::runtime_error("invalid block count");
    auto parts = std::make_unique<ModFac[]>(count);
    std::vector<slong> order(count);
    std::iota(order.begin(), order.end(), 0);
    // Start the largest blocks first. Reassemble in the original order.
    std::stable_sort(order.begin(), order.end(), [&](slong i, slong j) {
        return blocks.a.p[i].length > blocks.a.p[j].length;
    });
    std::atomic<slong> cursor{0};
    auto run = [&] {
        for (;;) {
            slong t = cursor.fetch_add(1, std::memory_order_relaxed);
            if (t >= count) break;
            const auto j = order[t];
            nmod_poly_factor_equal_deg(parts[j], blocks.a.p + j, degrees[j]);
        }
    };
    {
        std::vector<std::jthread> pool;
        for (slong i=1; i<std::min<slong>(cap, count); ++i)
            pool.emplace_back([&] { run(); flint_cleanup(); });
        run();
    }
    auto end = Clock::now();
    slong sum = 0;
    for (slong j=0; j<count; ++j) {
        auto& result = parts[j].a;
        if (result.num * degrees[j] != blocks.a.p[j].length - 1)
            throw std::runtime_error("missing equal-degree factor");
        for (slong k=0; k<result.num; ++k) {
            if (result.p[k].length != degrees[j] + 1 || result.exp[k] != 1)
                throw std::runtime_error("bad squarefree block");
            sum += degrees[j];
        }
        nmod_poly_factor_concat(factors, parts[j]);
    }
    if (sum != n) throw std::runtime_error("missing modular factors");
    if (std::getenv("PRISM_TRACE_EDF"))
        std::fprintf(stderr,"degree=%ld prime=%lu limit=%d blocks=%ld leaves=%ld ddf=%.7f edf=%.7f\n",
                     n,image.a.mod.n,cap,count,factors.a.num,
                     std::chrono::duration<double>(split-start).count(),
                     std::chrono::duration<double>(end-split).count());
}
}
