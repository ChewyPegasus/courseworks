#pragma once

// Random polynomials for property-based tests and benchmarks.

#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#include "../rings/integer.hpp"
#include "../rings/modular.hpp"
#include "polynomial.hpp"
#include "univariate.hpp"

namespace algebra {

// Random coefficient of a ring: uniform in GF(p), small integers otherwise.
template<typename R>
struct RandomCoefficient {
    long long bound = 100;
    R operator()(std::mt19937_64& rng) const {
        if constexpr (requires { R::modulus; }) {
            std::uniform_int_distribution<std::uint64_t> d(0, R::modulus - 1);
            return R::from_raw(d(rng));
        } else {
            std::uniform_int_distribution<long long> d(-bound, bound);
            return from_int<R>(d(rng));
        }
    }
};

// nterms random terms (before combining) with exponents of total degree <= max_degree.
template<typename P>
P random_polynomial(std::mt19937_64& rng, std::size_t nvars, std::size_t nterms, unsigned max_degree,
                    RandomCoefficient<typename P::coefficient_type> coeff = {}) {
    using M = typename P::monomial_type;
    std::vector<typename P::Term> terms;
    std::vector<exponent_t> e(nvars);
    std::uniform_int_distribution<std::size_t> pick(0, nvars - 1);
    std::uniform_int_distribution<unsigned> deg(0, max_degree);
    for (std::size_t k = 0; k < nterms; ++k) {
        std::fill(e.begin(), e.end(), 0);
        unsigned d = deg(rng);
        for (unsigned i = 0; i < d; ++i) ++e[pick(rng)];
        terms.push_back({M::from_exponents(e), coeff(rng)});
    }
    return P::from_terms(std::move(terms));
}

// Dense random univariate polynomial of exact degree n (if the ring allows it).
template<typename R>
UPoly<R> random_upoly(std::mt19937_64& rng, std::size_t degree, RandomCoefficient<R> coeff = {}) {
    std::vector<R> c(degree + 1);
    for (auto& x : c) x = coeff(rng);
    while (is_zero(c.back())) c.back() = coeff(rng);
    return UPoly<R>(std::move(c));
}

} // namespace algebra
