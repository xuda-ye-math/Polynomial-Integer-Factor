# Prism licensing and source

## Original Prism code

The original Prism code and its documentation are licensed under [MIT No Attribution](LICENSE) (SPDX `MIT-0`). This covers the projection solver, including `core/src/projection.cpp`, `core/src/rows.cpp`, `core/large/fastrows.cpp` and `core/large/kernel.cpp`. You may use, modify, sell, redistribute or sublicense this code without crediting the authors or retaining the Prism copyright or license notice. This includes incorporating it into a project distributed under `LGPL-3.0-or-later`.

## FLINT and other dependencies

`core/generated/dispatch.c` remains under the GNU Lesser General Public License version 3 or later (SPDX `LGPL-3.0-or-later`). It adapts FLINT 3.6.0's [factor.c](https://github.com/flintlib/flint/blob/v3.6.0/src/fmpz_poly_factor/factor.c) and [factor_zassenhaus.c](https://github.com/flintlib/flint/blob/v3.6.0/src/fmpz_poly_factor/factor_zassenhaus.c) and retains their copyright notices. The changes rename the front-end functions, expose the number of primes as a parameter, and provide hooks for modular recombination and inverse substitution. See [COPYING.LESSER](licenses/COPYING.LESSER) and [COPYING](licenses/COPYING).

Third-party licenses still apply when distributing a library or executable containing those components. The native build links FLINT separately. The source package includes no FLINT, MPFR or GMP binaries. [SOURCE.txt](SOURCE.txt) identifies the library sources and FLINT archive.
