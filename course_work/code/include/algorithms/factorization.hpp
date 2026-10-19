#pragma once

#include <cstddef>
#include <vector>

#include "../core/factorization_result.hpp"
#include "../rings/integer.hpp"
#include "../rings/gfp.hpp"
#include "../rings/polynomial.hpp"
#include "primality.hpp"

inline FactorizationResult<Integer> factorize(const Integer& n) {
    FactorizationResult<Integer> result;

    long long value = n.value();

    if (value == 0) {
        result.factors.push_back(Integer(0));
        return result;
    }

    if (value < 0) {
        result.factors.push_back(Integer(-1));
        value = -value;
    }

    while (value % 2 == 0 && value > 1) {
        result.factors.push_back(Integer(2));
        value /= 2;
    }

    for (long long d = 3; d * d <= value; d += 2) {
        while (value % d == 0) {
            result.factors.push_back(Integer(d));
            value /= d;
        }
    }

    if (value > 1) {
        result.factors.push_back(Integer(value));
    }

    return result;
}

template<std::size_t P>
FactorizationResult<Polynomial<GFp<P>>> factorize(const Polynomial<GFp<P>>& f) {
    using Field = GFp<P>;
    using Poly = Polynomial<Field>;

    FactorizationResult<Poly> result;

    if (f.is_zero()) {
        result.factors.push_back(Poly::zero());
        return result;
    }

    if (f.degree() == 0) {
        result.factors.push_back(f);
        return result;
    }

    if (is_irreducible<P>(f)) {
        result.factors.push_back(f);
        return result;
    }

    for (std::size_t d = 1; d <= f.degree() / 2; ++d) {
        auto candidates = generate_monic_polynomials_of_degree<P>(d);

        for (const auto& g : candidates) {
            auto div = divide(f, g);
            if (div.remainder == Poly::zero()) {
                auto left = factorize<P>(g);
                auto right = factorize<P>(div.quotient);

                result.factors.insert(result.factors.end(),
                                      left.factors.begin(),
                                      left.factors.end());

                result.factors.insert(result.factors.end(),
                                      right.factors.begin(),
                                      right.factors.end());

                return result;
            }
        }
    }

    result.factors.push_back(f);
    return result;
}