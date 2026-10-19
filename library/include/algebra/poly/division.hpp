#pragma once

// Division algorithm in k[x_1, ..., x_n] (Cox, Little, O'Shea, ch. 2, par. 3,
// Theorem 3): for an ordered s-tuple F = (f_1, ..., f_s) every f can be written
//
//     f = q_1 f_1 + ... + q_s f_s + r,
//
// where no term of r is divisible by any LT(f_i), and
// multideg(q_i f_i) <= multideg(f). Unlike the univariate case the remainder
// depends on the order of the divisors - this is exactly the defect that
// Groebner bases remove.
//
// All functions are generic over the PolynomialOverField concept.

#include <algorithm>
#include <cstddef>
#include <initializer_list>
#include <span>
#include <vector>

#include "concepts.hpp"

namespace algebra {

template<typename P>
struct MultivariateDivision {
    std::vector<P> quotients;
    P remainder;
};

// Optional counters of the elementary steps (for experiments).
struct ReductionStats {
    std::size_t reduction_steps = 0;   // p := p - (LT(p)/LT(f_i)) f_i
    std::size_t remainder_terms = 0;   // r := r + LT(p)
};

namespace detail {

// Index of the first divisor whose leading monomial divides m, or s if none.
template<PolynomialOverField P>
std::size_t find_divisor(std::span<const P> divisors, const typename P::monomial_type& m) {
    for (std::size_t i = 0; i < divisors.size(); ++i)
        if (!divisors[i].is_zero() && divisors[i].leading_monomial().divides(m)) return i;
    return divisors.size();
}

} // namespace detail

template<PolynomialOverField P>
MultivariateDivision<P> divide(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    using Term = typename P::Term;
    const std::size_t s = divisors.size();
    std::vector<std::vector<Term>> q(s);  // quotient terms, produced in descending order
    std::vector<Term> r;                  // remainder terms, produced in descending order
    P p = f;
    while (!p.is_zero()) {
        const Term& lt = p.leading_term();
        const std::size_t i = detail::find_divisor(divisors, lt.monomial);
        if (i < s) {
            const Term& ltf = divisors[i].leading_term();
            auto c = lt.coefficient / ltf.coefficient;
            auto m = lt.monomial / ltf.monomial;
            p.add_scaled(divisors[i], -c, m);  // p := p - (LT(p)/LT(f_i)) f_i
            q[i].push_back({std::move(m), std::move(c)});
            if (stats) ++stats->reduction_steps;
        } else {
            r.push_back(p.pop_leading_term());  // r := r + LT(p), p := p - LT(p)
            if (stats) ++stats->remainder_terms;
        }
    }
    MultivariateDivision<P> result;
    result.quotients.reserve(s);
    for (auto& qi : q) {
        std::ranges::reverse(qi);
        result.quotients.push_back(P::from_sorted_terms(std::move(qi)));
    }
    std::ranges::reverse(r);
    result.remainder = P::from_sorted_terms(std::move(r));
    return result;
}

template<PolynomialOverField P>
MultivariateDivision<P> divide(const P& f, std::initializer_list<P> divisors) {
    return divide(f, std::span<const P>(divisors.begin(), divisors.size()));
}

// Remainder only ("normal form" of f w.r.t. F, written f with bar F in Cox):
// the same algorithm without bookkeeping of quotients.
template<PolynomialOverField P>
P reduce(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    using Term = typename P::Term;
    std::vector<Term> r;
    P p = f;
    while (!p.is_zero()) {
        const Term& lt = p.leading_term();
        const std::size_t i = detail::find_divisor(divisors, lt.monomial);
        if (i < divisors.size()) {
            const Term& ltg = divisors[i].leading_term();
            p.add_scaled(divisors[i], -(lt.coefficient / ltg.coefficient), lt.monomial / ltg.monomial);
            if (stats) ++stats->reduction_steps;
        } else {
            r.push_back(p.pop_leading_term());
            if (stats) ++stats->remainder_terms;
        }
    }
    std::ranges::reverse(r);
    return P::from_sorted_terms(std::move(r));
}

template<PolynomialOverField P>
P reduce(const P& f, std::initializer_list<P> divisors) {
    return reduce(f, std::span<const P>(divisors.begin(), divisors.size()));
}

// Top reduction: cancel leading terms while possible, stop at the first
// leading term that is not divisible by any LT(f_i). The result is zero or
// has a leading term irreducible modulo F (enough for Buchberger's criterion).
template<PolynomialOverField P>
P top_reduce(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    P p = f;
    while (!p.is_zero()) {
        const auto& lt = p.leading_term();
        const std::size_t i = detail::find_divisor(divisors, lt.monomial);
        if (i == divisors.size()) break;
        const auto& ltg = divisors[i].leading_term();
        p.add_scaled(divisors[i], -(lt.coefficient / ltg.coefficient), lt.monomial / ltg.monomial);
        if (stats) ++stats->reduction_steps;
    }
    return p;
}

} // namespace algebra
