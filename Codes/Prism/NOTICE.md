# Source and dependencies

Prism contains a C++ engineering implementation of polynomial factorization. [SOURCE.txt](SOURCE.txt) identifies the library sources and the FLINT dependency. The tests and their input generators are separate from the installed library.

The file `core/generated/dispatch.c` adapts the FLINT 3.6.0 files `src/fmpz_poly_factor/factor.c` and `factor_zassenhaus.c`. Their original copyright notices and GNU Lesser General Public License version 3 or later terms are retained. Changes rename the front-end functions, expose the number of primes as a parameter, and provide hooks for modular recombination and inverse substitution. The unmodified FLINT library is linked separately. See [upstream FLINT](https://github.com/flintlib/flint/tree/v3.6.0), [COPYING.LESSER](licenses/COPYING.LESSER) and [COPYING](licenses/COPYING).

This local source package does not assign a new license to the project's original code. No FLINT, MPFR or GMP library binaries are included.
