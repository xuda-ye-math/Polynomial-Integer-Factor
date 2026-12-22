// Included inside sp::large::multi. The input to each equal-degree
// job is copied before the producer can change or release it.
struct Stream {
    struct Job {
        ModPoly poly;
        slong degree;
        ModFac* dest;
        Job(const nmod_poly_struct* g, slong d, ModFac* out)
            :poly(g->mod.n),degree(d),dest(out) { nmod_poly_set(poly,g); }
    };
    std::mutex lock;
    std::condition_variable ready;
    std::deque<std::unique_ptr<Job>> queue;
    bool closed=false;
    std::vector<std::jthread> team;
    void consume() {
        for(;;) {
            std::unique_ptr<Job> item;
            {
                std::unique_lock guard(lock);
                ready.wait(guard,[&]{return closed || !queue.empty();});
                if(queue.empty())return;
                item=std::move(queue.front());queue.pop_front();
            }
            nmod_poly_factor_equal_deg(*item->dest,item->poly,item->degree);
        }
    }
    void start(int jobs) {
        for(int i=0;i<jobs;++i)team.emplace_back([&]{consume();flint_cleanup();});
    }
    void submit(const nmod_poly_struct* g,slong d,ModFac* dest) {
        auto item=std::make_unique<Job>(g,d,dest);
        {std::lock_guard guard(lock);queue.push_back(std::move(item));}
        ready.notify_one();
    }
    void finish() {
        if(team.empty())return;
        {std::lock_guard guard(lock);closed=true;}
        ready.notify_all();
        consume();
        team.clear();
    }
    ~Stream(){finish();}
};
