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

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

#include "../core/concepts.hpp"
#include "polynomial.hpp"

namespace algebra {

template<typename P>
struct MultivariateDivision {
    std::vector<P> quotients;
    P remainder;
};

template<Field R, typename O, MonomialType M>
MultivariateDivision<Polynomial<R, O, M>> divide(const Polynomial<R, O, M>& f,
                                                 std::span<const Polynomial<R, O, M>> divisors) {
    using P = Polynomial<R, O, M>;
    using Term = typename P::Term;
    const std::size_t s = divisors.size();
    std::vector<std::vector<Term>> q(s);  // quotient terms, produced in descending order
    std::vector<Term> r;                  // remainder terms, produced in descending order
    P p = f;
    while (!p.is_zero()) {
        const Term& lt = p.leading_term();
        bool divided = false;
        for (std::size_t i = 0; i < s; ++i) {
            if (divisors[i].is_zero()) continue;
            const Term& ltf = divisors[i].leading_term();
            if (ltf.monomial.divides(lt.monomial)) {
                R c = lt.coefficient / ltf.coefficient;
                M m = lt.monomial / ltf.monomial;
                p.add_scaled(divisors[i], -c, m);  // p := p - (LT(p)/LT(f_i)) f_i
                q[i].push_back({std::move(m), std::move(c)});
                divided = true;
                break;
            }
        }
        if (!divided) r.push_back(p.pop_leading_term());  // r := r + LT(p), p := p - LT(p)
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

template<Field R, typename O, MonomialType M>
MultivariateDivision<Polynomial<R, O, M>> divide(const Polynomial<R, O, M>& f,
                                                 std::initializer_list<Polynomial<R, O, M>> divisors) {
    return divide(f, std::span<const Polynomial<R, O, M>>(divisors.begin(), divisors.size()));
}

// Remainder only ("normal form" of f w.r.t. F); the same algorithm without
// bookkeeping of quotients.
template<Field R, typename O, MonomialType M>
Polynomial<R, O, M> reduce(const Polynomial<R, O, M>& f, std::span<const Polynomial<R, O, M>> divisors) {
    using P = Polynomial<R, O, M>;
    using Term = typename P::Term;
    std::vector<Term> r;
    P p = f;
    while (!p.is_zero()) {
        const Term& lt = p.leading_term();
        bool divided = false;
        for (const auto& g : divisors) {
            if (g.is_zero()) continue;
            const Term& ltg = g.leading_term();
            if (ltg.monomial.divides(lt.monomial)) {
                p.add_scaled(g, -(lt.coefficient / ltg.coefficient), lt.monomial / ltg.monomial);
                divided = true;
                break;
            }
        }
        if (!divided) r.push_back(p.pop_leading_term());
    }
    std::ranges::reverse(r);
    return P::from_sorted_terms(std::move(r));
}

template<Field R, typename O, MonomialType M>
Polynomial<R, O, M> reduce(const Polynomial<R, O, M>& f, std::initializer_list<Polynomial<R, O, M>> divisors) {
    return reduce(f, std::span<const Polynomial<R, O, M>>(divisors.begin(), divisors.size()));
}

} // namespace algebra
