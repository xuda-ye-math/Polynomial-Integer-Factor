#pragma once
#include "common.hpp"
namespace sp {
// b denotes input generator width or translation size, not the resulting H.
Poly make_case(const std::string& family,slong d,slong b,uint64_t seed,
               uint64_t* origin=nullptr);
}
