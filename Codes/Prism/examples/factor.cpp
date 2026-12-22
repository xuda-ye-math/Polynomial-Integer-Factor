#include <prism.hpp>
#include <charconv>
#include <cstdio>
#include <string_view>

int main(int argc,char** argv){
    prism::Options options;
    if(argc!=1){
        auto usage=[]{
            std::fprintf(stderr,"Usage: prism-example [--threads auto|1..%d]\n",prism::max_threads);
            return 2;
        };
        if(argc!=3 || std::string_view(argv[1])!="--threads")return usage();
        std::string_view arg=argv[2];
        if(arg=="auto")options.threads=prism::auto_threads;
        else{
            const auto end=arg.data()+arg.size();
            auto [ptr,ec]=std::from_chars(arg.data(),end,options.threads);
            if(ec!=std::errc{} || ptr!=end || options.threads<1 ||
               options.threads>prism::max_threads)return usage();
        }
    }
    fmpz_poly_t f;
    fmpz_poly_init(f);
    // 6 (x^2 + 1) (x^2 - 2)
    fmpz_poly_set_coeff_si(f,0,-12);
    fmpz_poly_set_coeff_si(f,2,-6);
    fmpz_poly_set_coeff_si(f,4,6);
    bool ok;
    {
        prism::Factors factors;
        prism::Statistics stats;
        const auto status=prism::factor(factors,f,options,&stats);
        if(argc!=1)std::fprintf(stderr,"Prism thread limit: %d\n",stats.threads);
        ok=status==prism::Status::Ok && prism::reconstructs(factors.get(),f);
        if(ok){
            fmpz_print(factors.content());
            for(slong i=0;i<factors.size();++i){
                std::printf(" (");
                fmpz_poly_print_pretty(factors[i],"x");
                std::printf(")^%ld",factors.exponent(i));
            }
            std::putchar('\n');
        }else std::fprintf(stderr,"factorization failed (%s)\n",prism::status_name(status));
    }
    fmpz_poly_clear(f);
    flint_cleanup_master();
    return ok?0:1;
}
