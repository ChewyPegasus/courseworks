#pragma once

#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace algebra {

// Result of division with remainder: a = quotient * b + remainder.
template<typename T>
struct DivisionResult {
    T quotient;
    T remainder;
};

// Result of the extended Euclidean algorithm: gcd = x * a + y * b.
template<typename T>
struct ExtendedGcdResult {
    T gcd;
    T x;
    T y;
};

// Factorization a = unit * prod(factor_i ^ multiplicity_i).
template<typename T>
struct Factorization {
    T unit;
    std::vector<std::pair<T, std::size_t>> factors;
};

// Result of a single axiom check, with a counterexample when the check fails.
struct ValidationResult {
    bool passed = true;
    std::string axiom_name;
    std::optional<std::string> counterexample;

    explicit operator bool() const { return passed; }
};

} // namespace algebra
