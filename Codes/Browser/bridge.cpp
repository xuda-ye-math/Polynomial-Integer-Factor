// Boundary between the browser worker and the unmodified C++ library.
// Only decimal integers cross it. The two exported addresses point into
// linear memory and remain owned by this module.
#include "prism.hpp"
#include "cases.hpp"
#include <cstdint>
#include <string>
#include <string_view>

namespace {
constexpr unsigned max_degree = 4096;
constexpr unsigned max_digits = 8192;
constexpr unsigned max_input = 262144;
constexpr unsigned max_output = 4 * 1024 * 1024;
char input[max_input + 1];
std::string output;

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

bool coefficients(const fmpz_poly_struct* f) {
    output += '[';
    for (slong i = 0; i < f->length; ++i) {
        if (i) output += ',';
        integer(f->coeffs + i);
        if (output.size() > max_output) return false;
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
    {"two", 8, 2, max_degree, 1},
    {"four", 6, 4, max_degree, 1},
    {"repeated", 6, 12, max_degree, 6},
    {"eisen", 12, 1, max_degree, 1},
    {"linear", 0, 1, 192, 1},
    {"sd", 0, 2, 256, 1},
    {"quad", 8, 2, 512, 2},
};
} // namespace

extern "C" {
char* prism_input() { return input; }
const char* prism_output() { return output.data(); }

int prism_sample(unsigned id, unsigned degree, uint32_t seed) {
    if (id >= std::size(families)) return error("family");
    const auto& family = families[id];
    if (degree < family.minimum || degree > family.maximum || degree % family.step ||
        (std::string_view(family.name) == "sd" && !std::has_single_bit(degree)))
        return error("degree");
    try {
        auto f = sp::make_case(family.name, degree, family.width, seed);
        if (f.degree() != degree) return error("degree");
        output = "{\"coefficients\":";
        if (!coefficients(f)) return error("output");
        output += '}';
        return static_cast<int>(output.size());
    } catch (...) {
        return error("generation");
    }
}

int prism_run(unsigned size, uint32_t seed) {
    try {
        sp::Poly f;
        if (!read_input(f, size)) return error("invalid");
        if (f.degree() < 0) return error("zero");

        prism::Options options;
        options.seed = seed;
        options.timeout_ms = 30000;
        prism::Factors factors;
        prism::Statistics stats{};
        const auto status = prism::factor(factors, f, options, &stats);
        if (status != prism::Status::Ok) return error(prism::status_name(status));
        if (!prism::reconstructs(factors.get(), f)) return error("verification");

        output = "{\"content\":";
        integer(factors.content());
        output += ",\"trials\":" + std::to_string(stats.trials) + ",\"factors\":[";
        for (slong i = 0; i < factors.size(); ++i) {
            if (i) output += ',';
            output += "{\"multiplicity\":" + std::to_string(factors.exponent(i));
            output += ",\"coefficients\":";
            if (!coefficients(factors[i])) return error("output");
            output += '}';
        }
        output += "]}";
        return static_cast<int>(output.size());
    } catch (...) {
        return error("engine");
    }
}
}
