#pragma once

// S-polynomials and Buchberger's criterion (Cox, Little, O'Shea, ch. 2, par. 6).
//
//   S(f, g) = x^gamma / LT(f) * f  -  x^gamma / LT(g) * g,
//   x^gamma = lcm(LM(f), LM(g)),
//
// is designed to cancel the leading terms of f and g. Buchberger's criterion:
// G = {g_1, ..., g_t} is a Groebner basis of <G> iff the remainder of every
// S(g_i, g_j) on division by G is zero. These building blocks are generic over
// PolynomialOverField; the algorithms that construct Groebner bases from them
// (Buchberger's algorithm and its improvements, F4) are the subject of the
// subsequent work.

#include <cstddef>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "concepts.hpp"
#include "division.hpp"

namespace algebra {

template<PolynomialOverField P>
P s_polynomial(const P& f, const P& g) {
    if (f.is_zero() || g.is_zero()) return P();
    const auto& ltf = f.leading_term();
    const auto& ltg = g.leading_term();
    const auto gamma = lcm(ltf.monomial, ltg.monomial);
    // (x^gamma / LT(f)) f - (x^gamma / LT(g)) g, both parts computed by one
    // linear pass each (multiplication by a term keeps the order)
    P s = f.mul_term(one<typename P::coefficient_type>() / ltf.coefficient, gamma / ltf.monomial);
    s.add_scaled(g, -(one<typename P::coefficient_type>() / ltg.coefficient), gamma / ltg.monomial);
    return s;
}

// Fraction-free S-polynomial over a GCD domain, with g = gcd(LC(f), LC(g)):
//
//   S(f, g) = (LC(g)/g) (x^gamma / LM(f)) f  -  (LC(f)/g) (x^gamma / LM(g)) g,
//
// a constant multiple of the S-polynomial over the field of fractions.
template<PolynomialOverGCDDomain P>
P s_polynomial(const P& f, const P& g) {
    using K = typename P::coefficient_type;
    if (f.is_zero() || g.is_zero()) return P();
    const auto& ltf = f.leading_term();
    const auto& ltg = g.leading_term();
    const auto gamma = lcm(ltf.monomial, ltg.monomial);
    const K c = gcd(ltf.coefficient, ltg.coefficient);
    P s = f.mul_term(exact_div(ltg.coefficient, c), gamma / ltf.monomial);
    s.add_scaled(g, -exact_div(ltf.coefficient, c), gamma / ltg.monomial);
    return s;
}

// Product criterion (Buchberger's first criterion): if LM(f) and LM(g) are
// coprime, S(f, g) reduces to zero modulo {f, g} - the pair can be skipped.
template<PolynomialOverField P>
bool leading_monomials_coprime(const P& f, const P& g) {
    return gcd(f.leading_monomial(), g.leading_monomial()).is_one();
}

// Pair (i, j) whose S-polynomial does not reduce to zero, if any.
template<PolynomialOverField P>
std::optional<std::pair<std::size_t, std::size_t>> buchberger_counterexample(std::span<const P> G) {
    for (std::size_t i = 0; i < G.size(); ++i)
        for (std::size_t j = i + 1; j < G.size(); ++j) {
            if (G[i].is_zero() || G[j].is_zero()) continue;
            if (!reduce(s_polynomial(G[i], G[j]), G).is_zero()) return std::pair{i, j};
        }
    return std::nullopt;
}

// Buchberger's criterion: G is a Groebner basis of the ideal it generates.
template<PolynomialOverField P>
bool is_groebner_basis(std::span<const P> G) {
    return !buchberger_counterexample(G).has_value();
}

template<PolynomialOverField P>
bool is_groebner_basis(std::initializer_list<P> G) {
    return is_groebner_basis(std::span<const P>(G.begin(), G.size()));
}

} // namespace algebra
