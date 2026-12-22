// Boundary between the browser worker and the unmodified C++ library.
// Only decimal integers cross it. The two exported addresses point into
// linear memory and remain owned by this module.
#include "prism.hpp"
#include "cases.hpp"
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace {
constexpr unsigned max_degree = 4096;
constexpr unsigned max_digits = 8192;
constexpr unsigned max_input = 4 * 1024 * 1024;
constexpr unsigned max_output = 4 * 1024 * 1024;
char input[max_input + 1];
std::string output;
double factor_ms=0;

int error(const char* code) {
    output = std::string("{\"error\":\"") + code + "\"}";
    return static_cast<int>(output.size());
}

// A dense list from the constant term upwards, separated by newlines.
// Reject malformed records before handing a decimal string to FLINT.
bool read_input(sp::Poly& f, unsigned size) {
    if (!size || size > max_input || input[size - 1] == '\n') return false;
    input[size] = '\0';
    unsigned pos = 0;
    sp::Z z;
    for (unsigned i = 0; pos < size; ++i) {
        if (i > max_degree) return false;
        const unsigned start = pos;
        if (input[pos] == '-') ++pos;
        const unsigned digits = pos;
        while (pos < size && input[pos] >= '0' && input[pos] <= '9') ++pos;
        if (pos == digits || pos - digits > max_digits) return false;
        if (pos < size && input[pos] != '\n') return false;
        input[pos++] = '\0';
        if (fmpz_set_str(z, input + start, 10)) return false;
        fmpz_poly_set_coeff_fmpz(f, i, z);
    }
    return true;
}

void integer(const fmpz* z) {
    char* decimal = fmpz_get_str(nullptr, 10, z);
    output += '"';
    output += decimal;
    output += '"';
    flint_free(decimal);
}

bool coefficients(const fmpz_poly_struct* f, bool sample = false) {
    output += '[';
    // In a sample the commas replace newlines. The JSON quotes and wrapper
    // are not part of the input that will be passed back to prism_run.
    const size_t limit = sample ? output.size() + 2 * f->length + max_input : max_output;
    for (slong i = 0; i < f->length; ++i) {
        if (i) output += ',';
        const size_t start = output.size();
        integer(f->coeffs + i);
        if (output.size() > limit) return false;
        if (sample && output.size() - start > max_digits + 2 + (output[start + 1] == '-'))
            return false;
    }
    output += ']';
    return true;
}

// Index order matches the family selector. The width is a generator
// parameter, not a bound on the coefficients of a product.
struct Family {
    const char* name;
    unsigned width, minimum, maximum, step;
};
constexpr Family families[] = {
    {"dense", 12, 1, max_degree, 1},
    {"few", 12, 6, max_degree, 1},
    {"binary", 1, 6, max_degree, 1},
    {"eisen", 12, 1, max_degree, 1},
    {"repeated", 6, 12, max_degree, 6},
    {"linear", 0, 1, 192, 1},
    {"sd", 0, 2, 256, 1},
    {"quad", 8, 2, 512, 2},
};

// The web example varies the split without changing the benchmark families.
bool eisenstein_product(sp::Poly& product, unsigned degree, unsigned count, uint32_t seed) {
    uint64_t state = sp::mix(seed);
    auto draw = [&]() { return sp::mix(state++); };

    // Give every factor positive degree, then distribute the remaining powers.
    std::vector<unsigned> degrees(count, 1);
    for (unsigned i = count; i < degree; ++i) ++degrees[draw() % count];
    if (degree > count && std::ranges::all_of(degrees, [&](unsigned d) { return d == degrees[0]; })) {
        --degrees[0];
        ++degrees[1];
    }

    // Sample distinct constants congruent to 2 mod 4 without replacement.
    // Even when every factor is linear, they are distinct and Eisenstein at 2.
    const unsigned pool = std::max(128u, std::bit_ceil(2 * count));
    std::vector<slong> constants(pool);
    for (unsigned i = 0; i < pool; ++i) constants[i] = 4 * slong(i) + 2 - 2 * slong(pool);
    fmpz_poly_one(product);
    for (unsigned i = 0; i < count; ++i) {
        std::swap(constants[i], constants[i + draw() % (pool - i)]);
        auto factor = sp::make_case("eisen", degrees[i], 8, draw());
        fmpz_poly_set_coeff_si(factor, 0, constants[i]);
        fmpz_poly_mul(product, product, factor);

        // Bound intermediate storage before converting very large products
        // to decimal. The worker checks the exact length of the final input.
        size_t bits = 0;
        for (slong j = 0; j <= product.degree(); ++j) bits += fmpz_bits(product.c(j));
        if (bits > 4 * max_input) return false;
    }
    return true;
}
} // namespace

extern "C" {
char* prism_input() { return input; }
unsigned prism_input_capacity() { return max_input; }
const char* prism_output() { return output.data(); }
double prism_factor_ms() { return factor_ms; }

int prism_sample(unsigned id, unsigned degree, uint32_t seed, unsigned factor_count) {
    if (id >= std::size(families)) return error("family");
    const auto& family = families[id];
    if (degree < family.minimum || degree > family.maximum || degree % family.step ||
        (std::string_view(family.name) == "sd" && !std::has_single_bit(degree)))
        return error("degree");
    try {
        sp::Poly f;
        if (std::string_view(family.name) == "eisen" && factor_count != 1) {
            if (!factor_count || factor_count > degree) return error("factorCount");
            if (!eisenstein_product(f, degree, factor_count, seed)) return error("sampleSize");
        } else {
            f = sp::make_case(family.name, degree, family.width, seed);
        }
        if (f.degree() != degree) return error("degree");
        output = "{\"coefficients\":";
        if (!coefficients(f, true)) return error("sampleSize");
        output += '}';
        return static_cast<int>(output.size());
    } catch (...) {
        return error("generation");
    }
}

int prism_run(unsigned size, uint32_t seed, unsigned threads) {
    try {
        factor_ms=0;
        if (!threads || threads > prism::max_threads) return error("threads");
#if defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__)
        if (threads != 1) return error("threads");
#endif
        sp::Poly f;
        if (!read_input(f, size)) return error("invalid");
        if (f.degree() < 0) return error("zero");

        prism::Options options;
        options.seed = seed;
        options.threads = threads;
        options.timeout_ms = 30000;
        prism::Factors factors;
        prism::Statistics stats{};
        const auto start = std::chrono::steady_clock::now();
        const auto status = prism::factor(factors, f, options, &stats);
        factor_ms = std::chrono::duration<double,std::milli>(
            std::chrono::steady_clock::now()-start).count();
        if (status != prism::Status::Ok) return error(prism::status_name(status));
        if (!prism::reconstructs(factors.get(), f)) return error("verification");

        output = "{\"content\":";
        integer(factors.content());
        output += ",\"threads\":" + std::to_string(stats.threads);
        output += ",\"trials\":" + std::to_string(stats.trials) + ",\"factors\":[";
        for (slong i = 0; i < factors.size(); ++i) {
            if (i) output += ',';
            output += "{\"multiplicity\":" + std::to_string(factors.exponent(i));
            output += ",\"coefficients\":";
            if (!coefficients(factors[i])) return error("output");
            output += '}';
        }
        output += "]}";
        if (output.size() > max_output) return error("output");
        return static_cast<int>(output.size());
    } catch (...) {
        return error("engine");
    }
}
}
