#pragma once
#include "prism/detail/api.hpp"
#include <stdexcept>
#include <utility>

#if __FLINT_RELEASE != 30600
#error "Build Prism with FLINT 3.6.0"
#endif
static_assert(FLINT_BITS==64 && sizeof(long)==8, "Prism needs 64-bit FLINT limbs and long");

namespace prism {
using Options=sp::LargeOptions;
using Statistics=sp::Stats;
using Status=sp::Status;
using sp::status_name;
using sp::reconstructs;
using sp::auto_threads;
using sp::max_threads;
using sp::default_threads;

// out is initialized by the caller. f must not alias out or its factors.
// Only Status::Ok produces a factorization. The input is read-only.
[[nodiscard]] inline Status factor(fmpz_poly_factor_t out,const fmpz_poly_t f,
                                   const Options& options={},Statistics* stats=nullptr){
    if(options.max_bits<1)throw std::invalid_argument("max_bits must be positive");
    Statistics local{};
    const auto result=sp::factor_large(out,f,options,stats?*stats:local);
    if(result!=Status::Ok){
        out->num=0;fmpz_zero(&out->c);
    }
    return result;
}

// Optional owner of an ordinary FLINT factorization. The raw pointer is
// borrowed and is invalidated by destruction or another factorization.
class Factors {
    fmpz_poly_factor_t data_;
public:
    Factors(){fmpz_poly_factor_init(data_);}
    ~Factors(){fmpz_poly_factor_clear(data_);}
    Factors(const Factors&)=delete;
    Factors& operator=(const Factors&)=delete;
    Factors(Factors&& other) noexcept:Factors(){std::swap(*data_,*other.data_);}
    Factors& operator=(Factors&& other) noexcept{
        if(this!=&other)std::swap(*data_,*other.data_);
        return *this;
    }
    fmpz_poly_factor_struct* get() noexcept {return data_;}
    const fmpz_poly_factor_struct* get() const noexcept {return data_;}
    slong size() const noexcept {return data_->num;}
    const fmpz* content() const noexcept {return &data_->c;}
    const fmpz_poly_struct* operator[](slong j) const {
        if(j<0 || j>=size())throw std::out_of_range("factor index");
        return data_->p+j;
    }
    slong exponent(slong j) const {
        if(j<0 || j>=size())throw std::out_of_range("factor index");
        return data_->exp[j];
    }
};

[[nodiscard]] inline Status factor(Factors& out,const fmpz_poly_t f,
                                   const Options& options={},Statistics* stats=nullptr){
    return factor(out.get(),f,options,stats);
}
}
