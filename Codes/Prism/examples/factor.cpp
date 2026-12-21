#include <prism.hpp>
#include <cstdio>

int main(){
    flint_set_num_threads(1);
    fmpz_poly_t f;
    fmpz_poly_init(f);
    // 6 (x^2 + 1) (x^2 - 2)
    fmpz_poly_set_coeff_si(f,0,-12);
    fmpz_poly_set_coeff_si(f,2,-6);
    fmpz_poly_set_coeff_si(f,4,6);
    bool ok;
    {
        prism::Factors factors;
        const auto status=prism::factor(factors,f);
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
