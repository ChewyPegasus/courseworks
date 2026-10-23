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
#include <utility>
#include <vector>

#include "concepts.hpp"
#include "geobucket.hpp"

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
    // Optional sugar tracking (Giovini et al.): if divisor_sugar holds the
    // sugar of every divisor, each step p := p - c x^m f_i raises sugar to
    // max(sugar, deg x^m + sugar(f_i)); the caller sets the initial value.
    std::span<const std::uint64_t> divisor_sugar{};
    std::uint64_t sugar = 0;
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

namespace detail {

// The dividend p stored as one sorted array: every step is a merge with p.
template<PolynomialOverField P>
class MergingDividend {
public:
    using Term = typename P::Term;
    explicit MergingDividend(P p) : p_(std::move(p)) {}
    const Term* leading_term() { return p_.is_zero() ? nullptr : &p_.leading_term(); }
    void add_scaled(const P& g, const typename P::coefficient_type& c, const typename P::monomial_type& m) {
        p_.add_scaled(g, c, m);
    }
    Term pop_leading_term() { return p_.pop_leading_term(); }
    P to_polynomial() && { return std::move(p_); }

private:
    P p_;
};

// The division algorithm over any storage of the dividend (MergingDividend or
// Geobucket). Quotients are collected only when `quotients` is not null.
template<typename Dividend, PolynomialOverField P>
P division_loop(Dividend p, std::span<const P> divisors, std::vector<std::vector<typename P::Term>>* quotients,
                ReductionStats* stats) {
    using Term = typename P::Term;
    std::vector<Term> r;  // remainder terms, produced in descending order
    while (const Term* lt = p.leading_term()) {
        const std::size_t i = find_divisor(divisors, lt->monomial);
        if (i < divisors.size()) {
            const Term& ltf = divisors[i].leading_term();
            auto c = lt->coefficient / ltf.coefficient;
            auto m = lt->monomial / ltf.monomial;   // lt is invalidated by the update below
            p.add_scaled(divisors[i], -c, m);       // p := p - (LT(p)/LT(f_i)) f_i
            if (stats) {
                ++stats->reduction_steps;
                if (i < stats->divisor_sugar.size())
                    stats->sugar = std::max<std::uint64_t>(stats->sugar, m.degree() + stats->divisor_sugar[i]);
            }
            if (quotients) (*quotients)[i].push_back({std::move(m), std::move(c)});
        } else {
            r.push_back(p.pop_leading_term());      // r := r + LT(p), p := p - LT(p)
            if (stats) ++stats->remainder_terms;
        }
    }
    std::ranges::reverse(r);
    return P::from_sorted_terms(std::move(r));
}

template<PolynomialOverField P>
MultivariateDivision<P> collect(std::vector<std::vector<typename P::Term>>& q, P remainder) {
    MultivariateDivision<P> result;
    result.quotients.reserve(q.size());
    for (auto& qi : q) {
        std::ranges::reverse(qi);
        result.quotients.push_back(P::from_sorted_terms(std::move(qi)));
    }
    result.remainder = std::move(remainder);
    return result;
}

} // namespace detail

// Division with quotients; the dividend is kept in a geobucket.
template<PolynomialOverField P>
MultivariateDivision<P> divide(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    std::vector<std::vector<typename P::Term>> q(divisors.size());
    P r = detail::division_loop(Geobucket<P>(f), divisors, &q, stats);
    return detail::collect(q, std::move(r));
}

template<PolynomialOverField P>
MultivariateDivision<P> divide(const P& f, std::initializer_list<P> divisors) {
    return divide(f, std::span<const P>(divisors.begin(), divisors.size()));
}

// Remainder only ("normal form" of f w.r.t. F, written f with bar F in Cox):
// the same algorithm without bookkeeping of quotients.
template<PolynomialOverField P>
P reduce(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    return detail::division_loop(Geobucket<P>(f), divisors, nullptr, stats);
}

template<PolynomialOverField P>
P reduce(const P& f, std::initializer_list<P> divisors) {
    return reduce(f, std::span<const P>(divisors.begin(), divisors.size()));
}

// The same algorithms with the dividend kept as one sorted array (every step
// is a merge with the whole dividend); kept for comparison.
template<PolynomialOverField P>
MultivariateDivision<P> divide_merging(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    std::vector<std::vector<typename P::Term>> q(divisors.size());
    P r = detail::division_loop(detail::MergingDividend<P>(f), divisors, &q, stats);
    return detail::collect(q, std::move(r));
}

template<PolynomialOverField P>
P reduce_merging(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    return detail::division_loop(detail::MergingDividend<P>(f), divisors, nullptr, stats);
}

// Top reduction: cancel leading terms while possible, stop at the first
// leading term that is not divisible by any LT(f_i). The result is zero or
// has a leading term irreducible modulo F (enough for Buchberger's criterion).
template<PolynomialOverField P>
P top_reduce(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    Geobucket<P> p(f);
    while (const auto* lt = p.leading_term()) {
        const std::size_t i = detail::find_divisor(divisors, lt->monomial);
        if (i == divisors.size()) break;
        const auto& ltg = divisors[i].leading_term();
        auto c = lt->coefficient / ltg.coefficient;
        auto m = lt->monomial / ltg.monomial;
        p.add_scaled(divisors[i], -c, m);
        if (stats) ++stats->reduction_steps;
    }
    return std::move(p).to_polynomial();
}

template<PolynomialOverField P>
P top_reduce(const P& f, std::initializer_list<P> divisors) {
    return top_reduce(f, std::span<const P>(divisors.begin(), divisors.size()));
}

} // namespace algebra
