#pragma once

// Standard benchmark systems of polynomial equations (as in the PoSSo / SymbolicData
// collections) and random systems.
//
//   cyclic(n)   - cyclic n-roots: sum_i prod_{j<k} x_{(i+j) mod n} = 0 for
//                 k = 1..n-1 and x_1 ... x_n = 1 (n variables); finite number of
//                 solutions for n = 5, 6, 7 (70, 156, 924);
//   katsura(n)  - Katsura's system in u_0..u_n (n + 1 variables):
//                 sum_{l=-n..n} u_|l| u_|m-l| = u_m for m = 0..n-1 and
//                 u_0 + 2 (u_1 + ... + u_n) = 1 (u_k = 0 for k > n); 2^n solutions;
//   random_quadratic_system - dense random quadrics, optionally with the field
//                 equations x_i^2 - x_i (systems over GF(2) as in Agievich's
//                 experiments).

#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#include "../poly/concepts.hpp"

namespace algebra {

template<PolynomialType P>
std::vector<P> cyclic(std::size_t n) {
    std::vector<P> F;
    std::vector<P> x;
    for (std::size_t i = 0; i < n; ++i) x.push_back(P::variable(i));
    for (std::size_t k = 1; k < n; ++k) {
        P f;
        for (std::size_t i = 0; i < n; ++i) {
            P t = P::one();
            for (std::size_t j = 0; j < k; ++j) t *= x[(i + j) % n];
            f += t;
        }
        F.push_back(std::move(f));
    }
    P prod = P::one();
    for (std::size_t i = 0; i < n; ++i) prod *= x[i];
    F.push_back(prod - P::one());
    return F;
}

template<PolynomialType P>
std::vector<P> katsura(std::size_t n) {
    std::vector<P> u;
    for (std::size_t i = 0; i <= n; ++i) u.push_back(P::variable(i));
    auto U = [&](long long k) -> P {
        const auto a = static_cast<std::size_t>(k < 0 ? -k : k);
        return a <= n ? u[a] : P();
    };
    std::vector<P> F;
    for (std::size_t m = 0; m < n; ++m) {
        P f;
        const auto nn = static_cast<long long>(n);
        for (long long l = -nn; l <= nn; ++l) f += U(l) * U(static_cast<long long>(m) - l);
        F.push_back(f - u[m]);
    }
    P lin = u[0] - P::one();
    for (std::size_t l = 1; l <= n; ++l) lin += u[l] * P(from_int<typename P::coefficient_type>(2));
    F.push_back(std::move(lin));
    return F;
}

// neqs random polynomials of degree <= 2 in nvars variables: every monomial
// of degree <= 2 is present with probability density, with a coefficient from
// from_int(1..range); with field_equations the polynomials x_i^2 - x_i are
// appended (over GF(2) they make the solutions lie in GF(2)^n).
template<PolynomialType P>
std::vector<P> random_quadratic_system(std::mt19937_64& rng, std::size_t nvars, std::size_t neqs, double density,
                                       long long range = 1, bool field_equations = false) {
    using K = typename P::coefficient_type;
    std::bernoulli_distribution present(density);
    std::uniform_int_distribution<long long> coef(1, range);
    std::vector<P> x;
    for (std::size_t i = 0; i < nvars; ++i) x.push_back(P::variable(i));
    std::vector<P> F;
    for (std::size_t e = 0; e < neqs; ++e) {
        P f;
        auto add = [&](const P& m) {
            if (present(rng)) f += m * P(from_int<K>(coef(rng)));
        };
        for (std::size_t i = 0; i < nvars; ++i)
            for (std::size_t j = i; j < nvars; ++j) add(x[i] * x[j]);
        for (std::size_t i = 0; i < nvars; ++i) add(x[i]);
        add(P::one());
        if (!f.is_zero()) F.push_back(std::move(f));
    }
    if (field_equations)
        for (std::size_t i = 0; i < nvars; ++i) F.push_back(x[i] * x[i] - x[i]);
    return F;
}

} // namespace algebra
