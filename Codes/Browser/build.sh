#!/usr/bin/env bash
# Run with Emscripten 7.0.5 active. All dependency builds stay out of tree.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
work=${PRISM_BUILD:-"$root/build/browser"}
variant=${PRISM_VARIANT:-both}
case "$variant" in
    both)
        PRISM_VARIANT=single bash "$here/build.sh"
        PRISM_VARIANT=threads bash "$here/build.sh"
        exit 0 ;;
    single)
        name=prism
        thread_flags=()
        thread_safe=--disable-thread-safe
        pthread=--disable-pthread
        link_flags=()
        ;;
    threads)
        name=prism-mt
        work="$work/threads"
        PRISM_PREFIX=${PRISM_THREADS_PREFIX:-}
        thread_flags=(-pthread)
        thread_safe=--enable-thread-safe
        pthread=--enable-pthread
        # The main Wasm instance runs in a dedicated worker. Its synchronous
        # joins require a ready pool before the first call into Prism.
        link_flags=(-sDEFAULT_PTHREAD_STACK_SIZE=2097152
                    "-sPTHREAD_POOL_SIZE=(Module['prismThreads']||1)-1"
                    -sPTHREAD_POOL_SIZE_STRICT=2)
        ;;
    *) echo "PRISM_VARIANT must be single, threads or both" >&2; exit 1 ;;
esac
mkdir -p "$work"
cd "$work"
work=$PWD
prefix=${PRISM_PREFIX:-"$work/prefix"}
jobs=${JOBS:-6}
target=${PRISM_TARGET:-"$root/Factor"}
[[ "$prefix" == /* && "$target" == /* && "$work$prefix" != *" "* ]] || {
    echo "Use absolute paths, without spaces in build and prefix paths." >&2; exit 1;
}
emcc --version | grep -F ' 7.0.5 ' >/dev/null || {
    echo "Activate Emscripten 7.0.5 before building." >&2; exit 1;
}
export EMCC_CORES="$jobs"
export CC=emcc CXX=em++ AR=emar NM=emnm RANLIB=emranlib STRIP=emstrip CC_FOR_BUILD=cc
export CFLAGS="${thread_flags[*]} -m64 -O2 -fno-strict-aliasing -ffunction-sections -fdata-sections -ffile-prefix-map=$work=/build"
export CXXFLAGS="$CFLAGS -fexceptions"
export CPPFLAGS="-I$prefix/include" LDFLAGS="${thread_flags[*]} -m64 -L$prefix/lib"
common=(--host=wasm64-unknown-emscripten --build="$(cc -dumpmachine)" --prefix="$prefix"
        --enable-static --disable-shared)
mkdir -p dist src obj "$target"
fetch() {
    local file=${1##*/}
    if [[ ! -f dist/$file ]]; then
        curl --proto '=https' --fail --location --retry 3 "$1" -o "dist/$file.tmp"
        mv "dist/$file.tmp" "dist/$file"
    fi
    printf '%s  %s\n' "$2" "dist/$file" | sha256sum -c -
    tar -xf "dist/$file" -C src
}

# A caller can supply compatible static libraries to relink instead.
if [[ -z ${PRISM_PREFIX:-} && ! -e prefix/.built-7.0.5 ]]; then
    fetch https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz \
        a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898
    fetch https://www.mpfr.org/mpfr-4.2.2/mpfr-4.2.2.tar.xz \
        b67ba0383ef7e8a8563734e2e889ef5ec3c3b898a01d00fa0a6869ad81c6ce01
    fetch https://flintlib.org/download/flint-3.6.0.tar.gz \
        b95e2c7792f5eea4a1c8d2d42c4098434756832e57a094b295eb5dfdc9b4c36b
    (
        cd src/gmp-6.3.0
        ./configure "${common[@]}" --disable-assembly --disable-cxx --disable-fat
        make -j"$jobs"
        make install
    )
    (
        cd src/mpfr-4.2.2
        ./configure "${common[@]}" --with-gmp="$prefix" "$thread_safe" \
            --disable-shared-cache --disable-decimal-float --disable-float128
        make -j"$jobs"
        make install
    )
    (
        cd src/flint-3.6.0
        ./configure "${common[@]}" --with-gmp="$prefix" --with-mpfr="$prefix" \
            --disable-assembly "$pthread" "$thread_safe" \
            --disable-debug --disable-gmp-internals
        # Use a response file for the full archive. FLINT's default merge
        # uses the host linker, and the expanded object list exceeds ARG_MAX.
        make -j"$jobs" -f Makefile -f - prism-archive <<'MAKE'
prism-archive: $(OBJS)
	$(file >$(BUILD_DIR)/prism-objs.rsp,$(OBJS))
	$(AR) rcs $(FLINT_LIB_STATIC) @$(BUILD_DIR)/prism-objs.rsp
MAKE
        make install STATIC_LIB_DEPS=
    )
    touch prefix/.built-7.0.5
fi

prism="$root/Codes/Prism"
core="$prism/core"
bench="$root/Codes/Benchmarks"
flags=("${thread_flags[@]}" -m64 -O2 -fno-strict-aliasing -ffunction-sections -fdata-sections
       "-ffile-prefix-map=$prefix=/deps" "-ffile-prefix-map=$root=/prism"
       -DSP_SCALAR_DIGITS=1 -I"$prism/include" -I"$prism/include/prism/detail"
       -I"$core/include" -I"$core/large" -I"$bench"
       -isystem "$prefix/include" -isystem "$prefix/include/flint")
emcc "${flags[@]}" -std=c11 -c "$core/generated/dispatch.c" -o obj/dispatch.o
objects=(obj/dispatch.o)
for file in "$core"/src/{prototype,rows,wordlift,classical}.cpp \
            "$core"/large/{kernel,finite,widelift,fastrows,digits,structure,api}.cpp \
            "$core/generated/largeinterface.cpp" "$bench/cases.cpp" "$here/bridge.cpp"; do
    obj=obj/$(basename "${file%.cpp}").o
    simd=()
    if [[ "$file" == "$core/large/finite.cpp" ]]; then
        # Row updates process multiples of 64 bytes. Group four 16-byte
        # vectors together and limit loop expansion to two copies.
        simd=(-msimd128 -include "$here/finite-wasm.hpp"
              -mllvm -force-vector-interleave=4 -mllvm -unroll-count=2)
    fi
    em++ "${simd[@]}" "${flags[@]}" -std=c++20 -fwasm-exceptions -c "$file" -o "$obj"
    objects+=("$obj")
done

# Preserve the library's LP64 ABI internally and lower memory accesses to wasm32.
em++ "${thread_flags[@]}" "${link_flags[@]}" -O2 -msimd128 -sMEMORY64=2 -fwasm-exceptions --no-entry \
    -sMODULARIZE=1 -sEXPORT_NAME=createPrism -sEXPORT_ES6=1 -sENVIRONMENT=worker \
    -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=536870912 -sINITIAL_MEMORY=33554432 \
    -sSTACK_SIZE=8388608 -sFILESYSTEM=0 -sDYNAMIC_EXECUTION=0 \
    -sEXPORTED_FUNCTIONS='["_prism_input","_prism_input_capacity","_prism_run","_prism_factor_ms","_prism_output","_prism_sample"]' \
    -sEXPORTED_RUNTIME_METHODS='["HEAPU8"]' \
    "${objects[@]}" "$prefix"/lib/{libflint,libmpfr,libgmp}.a -o "$name.js"
if [[ "$variant" == threads ]]; then
    # Preserve the module revision on nested worker requests. The generated
    # relative URL would otherwise discard the cache-busting query string.
    grep -Fq 'new Worker(new URL("prism-mt.js",import.meta.url),' "$name.js"
    sed -i 's/new Worker(new URL("prism-mt.js",import.meta.url),/new Worker(import.meta.url,/' "$name.js"
fi
install -m 644 "$name.js" "$name.wasm" "$target"
