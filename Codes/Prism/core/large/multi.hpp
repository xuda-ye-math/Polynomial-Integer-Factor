#pragma once
#include "edf.hpp"
#include <cstdio>
#include <deque>
#include <mutex>
#include <condition_variable>
#include <exception>
#include <string_view>

namespace sp::large::multi {
using Clock = std::chrono::steady_clock;
inline double since(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now()-t).count();
}
inline bool logging() { return std::getenv("PRISM_TRACE_PRIMES") != nullptr; }
inline bool enabled(const char* key, bool fallback=false) {
    const char* s=std::getenv(key);
    return s ? std::string_view(s)!="0" : fallback;
}

// The caller is one of the workers. Each additional FLINT user cleans
// up its thread-local temporary storage before the timing interval ends.
template<class F> void bulk(int count, F fn) {
    if(count==1) { fn(0); return; }
    std::vector<std::exception_ptr> errors(count);
    {
        std::vector<std::jthread> pool;
        for(int i=1;i<count;++i) pool.emplace_back([&,i] {
            try { fn(i); } catch(...) { errors[i]=std::current_exception(); }
            flint_cleanup();
        });
        fn(0);
    }
    for(auto& ex:errors) if(ex) std::rethrow_exception(ex);
}

#include "stream.hpp"
#include "shrink.hpp"

// Store the product of the local factors of each degree. No lifted
// coefficients or projections are ever shared between two primes.
struct Image {
    ulong p = 0;
    slong rank = 0;
    ModFac blocks;
    std::vector<slong> degrees, order;
    std::unique_ptr<ModFac[]> pieces;
    std::atomic<slong> cursor{0};
    double cost = 0;
    void prepare(slong n) {
        auto m=blocks.a.num;
        if(m<1 || m>n) throw std::runtime_error("missing degree blocks");
        slong total=0;
        order.resize(m);
        for(slong i=0;i<m;++i) {
            slong size=blocks.a.p[i].length-1;
            if(degrees[i]<1 || size<1 || size%degrees[i])
                throw std::runtime_error("inconsistent degree block");
            total+=size;
            rank+=size/degrees[i];
            order[i]=i;
        }
        if(total!=n) throw std::runtime_error("incomplete image");
        std::stable_sort(order.begin(),order.end(),[&](auto i,auto j) {
            return blocks.a.p[i].length > blocks.a.p[j].length;
        });
        if(!pieces)pieces=std::make_unique<ModFac[]>(m);
    }
    void compute(const fmpz_poly_t f, ulong prime, Stream* pipeline) {
        auto start=Clock::now();
        p=prime;
        ModPoly a(p);
        fmpz_poly_get_nmod_poly(a,f);
        // All candidates passed degree preservation, monicity and
        // squarefreeness tests at this exact prime.
        degrees.resize(f->length);
        slong* d=degrees.data();
        if(pipeline) pieces=std::make_unique<ModFac[]>(f->length);
        if(enabled("PRISM_SHRINK",true)) progressive(blocks,d,a,pipeline,pieces.get());
        else nmod_poly_factor_distinct_deg(blocks,a,&d);
        prepare(f->length-1);
        cost=since(start);
    }
    bool restrict_to(const Image& parent,const Poly& f) {
        p=parent.p;
        ModPoly a(p),g(p);
        fmpz_poly_get_nmod_poly(a,f);
        if(a.a.length!=f.a.length || !nmod_poly_is_squarefree(a)) return false;
        slong total=0;
        pieces=std::make_unique<ModFac[]>(parent.blocks.a.num);
        ModPoly rem(p);
        for(slong j=0;j<parent.blocks.a.num;++j) {
            nmod_poly_gcd(g,a,parent.blocks.a.p+j);
            if(g.a.length<2)continue;
            if((g.a.length-1)%parent.degrees[j])return false;
            auto& leaves=parent.pieces[j].a;
            if(leaves.num && enabled("PRISM_REUSE_LEAVES",true)){
                auto& bucket=pieces[blocks.a.num];
                for(slong k=0;k<leaves.num;++k){
                    nmod_poly_rem(rem,g,leaves.p+k);
                    if(nmod_poly_is_zero(rem))nmod_poly_factor_insert(bucket,leaves.p+k,1);
                }
                if(bucket.a.num*parent.degrees[j]!=g.a.length-1)return false;
            }
            nmod_poly_factor_insert(blocks,g,1);
            degrees.push_back(parent.degrees[j]);
            total+=g.a.length-1;
        }
        if(total!=f.degree() || slong(degrees.size())!=blocks.a.num)return false;
        prepare(f.degree());
        return true;
    }
    void split() {
        for(;;) {
            slong pos=cursor.fetch_add(1,std::memory_order_relaxed);
            if(pos>=blocks.a.num)break;
            slong j=order[pos];
            if(!pieces[j].a.num)nmod_poly_factor_equal_deg(pieces[j],blocks.a.p+j,degrees[j]);
        }
    }
    void collect(ModFac& out) {
        for(slong j=0;j<blocks.a.num;++j) {
            auto& part=pieces[j].a;
            if(part.num*degrees[j]!=blocks.a.p[j].length-1)
                throw std::runtime_error("incomplete equal-degree split");
            for(slong k=0;k<part.num;++k)
                if(part.p[k].length!=degrees[j]+1 || part.exp[k]!=1)
                    throw std::runtime_error("bad local factor");
            nmod_poly_factor_concat(out,pieces[j]);
        }
        if(out.a.num!=rank)throw std::runtime_error("lost local factor");
    }
};

inline std::vector<ulong> screen(const fmpz_poly_t f,int cap,int width) {
    // Trial cost is estimated by the binary exponentiation chain for x^p.
    // This ordering is a heuristic. The factorizer never assumes a good p.
    const ulong n=f->length-1;
    const ulong start=std::max<ulong>(1024,n/2);
    std::vector<ulong> primes;
    for(ulong p=n_nextprime(start,1);p<start*8;p=n_nextprime(p,1))primes.push_back(p);
    if(!enabled("PRISM_ASCENDING"))
        std::stable_sort(primes.begin(),primes.end(),[](ulong p,ulong q) {
            return std::bit_width(p)+std::popcount(p) < std::bit_width(q)+std::popcount(q);
        });
    std::vector<ulong> good;
    auto limit=std::min<int>(128,primes.size());
    for(int i=0;i<limit && int(good.size())<width;i+=cap) {
        int size=std::min(cap,limit-i);
        std::vector<int> ok(size);
        bulk(size,[&](int j) {
            ulong p=primes[i+j];
            if(!fmpz_fdiv_ui(f->coeffs,p))return;
            ModPoly a(p);
            fmpz_poly_get_nmod_poly(a,f);
            ok[j]=a.a.length==f->length && nmod_poly_is_squarefree(a);
        });
        for(int j=0;j<size && int(good.size())<width;++j)
            if(ok[j])good.push_back(primes[i+j]);
    }
    return good;
}

struct Bank {
    std::unique_ptr<Image[]> images;
    std::vector<int> spare;
    bool choose(ModFac& local,ulong& p,const fmpz_poly_t f,Run& run) {
        const int cap=std::clamp(flint_get_num_threads(),1,32);
        const char* env=std::getenv("PRISM_WIDTH");
        int width=std::clamp(env?std::atoi(env):2,1,enabled("PRISM_SERIAL_PAIR") ? std::max(2,cap) : cap);
        const bool first=enabled("PRISM_FIRST");
        auto start=Clock::now();
        auto good=screen(f,cap,width);
        if(good.empty() || run.expired())return false;
        auto screened=Clock::now();
        width=good.size();
        images=std::make_unique<Image[]>(width);
        std::atomic<int> winner{-1};
        Stream jobs;
        bool stream=!first && cap>width && enabled("PRISM_STREAM",true);
        if(stream)jobs.start(cap-width);
        if(width>cap && !first) {
            for(int i=0;i<width;++i)images[i].compute(f,good[i],nullptr);
        } else if(width>cap)throw std::runtime_error("not enough workers for this race");
        else bulk(width,[&](int i) {
            images[i].compute(f,good[i],stream ? &jobs : nullptr);
            if(first) {
                int j=-1;
                if(winner.compare_exchange_strong(j,i)) {
                    // Each computing thread joins this queue once its own
                    // DDF returns. All workers are joined before returning.
                    bulk(cap-width+1,[&](int){images[i].split();});
                } else images[j].split();
            }
        });
        jobs.finish();
        int pick=winner.load();
        if(!first) {
            pick=0;
            for(int j=1;j<width;++j)if(images[j].rank<images[pick].rank)pick=j;
            if(stream)images[pick].split();
            else bulk(cap,[&](int){images[pick].split();});
        }
        images[pick].collect(local);
        p=images[pick].p;
        if(enabled("PRISM_REUSE",true)) {
            for(int j=0;j<width;++j)if(j!=pick)spare.push_back(j);
            std::stable_sort(spare.begin(),spare.end(),[&](int i,int j){
                return images[i].rank<images[j].rank;
            });
        }
        if(logging()) {
            std::fprintf(stderr,"seed=%lu cap=%d width=%d first=%d prime=%lu r=%ld screen=%.7f front=%.7f candidates=",
                         (ulong)run.conf.seed,cap,width,int(first),p,local.a.num,
                         std::chrono::duration<double>(screened-start).count(),since(start));
            for(int j=0;j<width;++j)std::fprintf(stderr,"%lu:%ld:%.7f,",images[j].p,images[j].rank,images[j].cost);
            std::fprintf(stderr,"\n");
        }
        return true;
    }
};
inline thread_local Bank* current=nullptr;
struct Scope {
    Bank* old;
    explicit Scope(Bank& b):old(current){current=&b;}
    ~Scope(){current=old;}
};
inline bool reuse(ModFac& mod,ulong& p,const Poly& f,const Local& previous,
                  size_t old_count,unsigned depth,Run& run) {
    auto start=Clock::now();
    if(!current || depth>=current->spare.size())return false;
    const Image& parent=current->images[current->spare[depth]];
    if(parent.p==previous.p)return false;
    Image remaining;
    if(!remaining.restrict_to(parent,f) || size_t(remaining.rank)>=old_count)return false;
    int cap=std::min<int>(flint_get_num_threads(),remaining.blocks.a.num);
    bool complete=true;
    for(slong j=0;j<remaining.blocks.a.num;++j)if(!remaining.pieces[j].a.num)complete=false;
    if(complete)remaining.split();
    else bulk(cap,[&](int){remaining.split();});
    remaining.collect(mod);
    p=parent.p;
    if(logging()) std::fprintf(stderr,"reuse=%lu seed=%lu depth=%u degree=%ld old=%zu new=%ld time=%.7f\n",
                   p,(ulong)run.conf.seed,depth,f.degree(),old_count,mod.a.num,since(start));
    return true;
}
} // namespace sp::large::multi
