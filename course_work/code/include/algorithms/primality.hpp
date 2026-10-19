#pragma once

#include <cstddef>
#include <vector>

#include "../rings/integer.hpp"
#include "../rings/gfp.hpp"
#include "../rings/polynomial.hpp"

inline bool is_prime_element(const Integer& n) {
    long long value = n.value();

    if (value < 2) {
        return false;
    }

    if (value == 2) {
        return true;
    }

    if (value % 2 == 0) {
        return false;
    }

    for (long long d = 3; d * d <= value; d += 2) {
        if (value % d == 0) {
            return false;
        }
    }

    return true;
}

template<std::size_t P>
std::vector<Polynomial<GFp<P>>> generate_monic_polynomials_of_degree(std::size_t degree) {
    using Field = GFp<P>;
    using Poly = Polynomial<Field>;

    std::vector<Poly> result;

    if (degree == 0) {
        result.push_back(Poly{Field::one()});
        return result;
    }

    std::size_t total = 1;
    for (std::size_t i = 0; i < degree; ++i) {
        total *= P;
    }

    for (std::size_t mask = 0; mask < total; ++mask) {
        std::vector<Field> coeffs(degree + 1, Field::zero());
        coeffs[degree] = Field::one();

        std::size_t x = mask;
        for (std::size_t i = 0; i < degree; ++i) {
            coeffs[i] = Field(static_cast<long long>(x % P));
            x /= P;
        }

        result.emplace_back(coeffs);
    }

    return result;
}

template<std::size_t P>
bool is_irreducible(const Polynomial<GFp<P>>& f) {
    using Field = GFp<P>;
    using Poly = Polynomial<Field>;

    if (f.is_zero()) {
        return false;
    }

    if (f.degree() == 0) {
        return false;
    }

    if (f.degree() == 1) {
        return true;
    }

    for (std::size_t d = 1; d <= f.degree() / 2; ++d) {
        auto candidates = generate_monic_polynomials_of_degree<P>(d);

        for (const auto& g : candidates) {
            auto div = divide(f, g);
            if (div.remainder == Poly::zero()) {
                return false;
            }
        }
    }

    return true;
}