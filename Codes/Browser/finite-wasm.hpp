#pragma once

#include <flint/flint.h>

// Included only when compiling Prism's finite.cpp for the browser. Keeping
// the row update separate lets the engine optimize it during the first
// elimination, even when the caller runs just once per factorization.
namespace sp::large {
namespace {
[[clang::noinline]] void add_bytes(unsigned char*, const unsigned char*, slong, unsigned char);
}
}
