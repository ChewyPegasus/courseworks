#pragma once

// Concepts of the polynomial layer: requirements on coefficient types,
// monomials (MonomialType, monomial.hpp), monomial orders (MonomialOrder,
// order.hpp) and on multivariate polynomial types themselves.
//
// Algorithms of division, reduction and S-polynomials are written against
// PolynomialType rather than against the Polynomial template, so any other
// representation (e.g. a geobucket or a packed-monomial polynomial of the
// subsequent diploma work) can be plugged in by satisfying the concept.

#include <concepts>
#include <ranges>
#include <vector>

#include "../core/concepts.hpp"
#include "monomial.hpp"
#include "order.hpp"

namespace algebra {

// A coefficient ring of polynomials: commutative ring of the library; over a
// field (CoefficientField) division by leading coefficients is possible.
template<typename R>
concept CoefficientRing = CommutativeRing<R>;

template<typename R>
concept CoefficientField = CoefficientRing<R> && Field<R>;

// A term c * x^a of a polynomial.
template<typename T, typename R, typename M>
concept TermOf = requires(T t) {
    { t.monomial } -> std::convertible_to<M>;
    { t.coefficient } -> std::convertible_to<R>;
};

// Sparse multivariate polynomial in distributive representation with a fixed
// monomial order: the operations the generic algorithms are built from.
template<typename P>
concept PolynomialType =
    CommutativeRing<P> &&
    requires {
        typename P::coefficient_type;
        typename P::monomial_type;
        typename P::order_type;
        typename P::Term;
    } &&
    CoefficientRing<typename P::coefficient_type> &&
    MonomialOrder<typename P::order_type, typename P::monomial_type> &&
    TermOf<typename P::Term, typename P::coefficient_type, typename P::monomial_type> &&
    requires(const P p, P q, const typename P::coefficient_type c, const typename P::monomial_type m,
             std::vector<typename P::Term> terms) {
        { p.is_zero() } -> std::convertible_to<bool>;
        { p.size() } -> std::convertible_to<std::size_t>;
        { p.terms() } -> std::ranges::random_access_range;
        { p.leading_term() } -> std::convertible_to<const typename P::Term&>;
        { p.leading_monomial() } -> std::convertible_to<const typename P::monomial_type&>;
        { p.leading_coefficient() } -> std::convertible_to<const typename P::coefficient_type&>;
        { p.mul_term(c, m) } -> std::same_as<P>;           // p * c x^m
        { q.add_scaled(p, c, m) } -> std::same_as<P&>;     // q += c x^m p
        { q.pop_leading_term() } -> std::same_as<typename P::Term>;
        q.push_leading_term(std::move(terms.front()));      // precondition: a new largest monomial
        { P::from_sorted_terms(std::move(terms)) } -> std::same_as<P>;
    };

// Polynomials over a field: the setting of the division algorithm,
// S-polynomials and Groebner bases.
template<typename P>
concept PolynomialOverField = PolynomialType<P> && CoefficientField<typename P::coefficient_type>;

// Polynomials over a GCD domain that is not a field (e.g. Z): the setting of
// pseudo-division. A Groebner basis of an ideal over the field of fractions
// can be computed fraction-free in these polynomials (the integer strategy).
template<typename P>
concept PolynomialOverGCDDomain = PolynomialType<P> && GCDDomain<typename P::coefficient_type> &&
                                  !CoefficientField<typename P::coefficient_type>;

// The coefficient settings in which the Groebner-basis algorithms work.
template<typename P>
concept GroebnerPolynomial = PolynomialOverField<P> || PolynomialOverGCDDomain<P>;

} // namespace algebra
