#pragma once
#include "policy.hpp"
#include <memory>
namespace sp::large {
using Column=std::vector<Z>;
using Columns=std::vector<Column>;
using Basis=std::unique_ptr<Mat>;
Columns newton(const Local& L,const fmpz_poly_factor_t leaves,const Z& P,
               slong order,bool cld);
bool excludes_signs(const Column& values,ulong tol);
Groups forced(const Ids& lengths,const std::vector<unsigned char>& allowed);
Groups fast_rows(const Columns& cols,slong s,bool exceptional,Run& run);
Groups lattice(const Columns& cols,slong s,bool exceptional,Run& run,
               Basis& prior,bool retain);
}
