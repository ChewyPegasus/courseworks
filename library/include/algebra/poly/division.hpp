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

#include "../rings/gcd.hpp"
#include "concepts.hpp"
#include "divmask.hpp"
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

// Divmasks of the leading monomials of the divisors, computed once per
// division; a zero divisor gets the mask that lets nothing pass.
template<PolynomialType P>
std::vector<DivMask> divisor_masks(std::span<const P> divisors) {
    std::vector<DivMask> masks(divisors.size());
    for (std::size_t i = 0; i < divisors.size(); ++i)
        masks[i] = divisors[i].is_zero() ? DivMask::none() : divmask(divisors[i].leading_monomial());
    return masks;
}

// Index of the first divisor whose leading monomial divides m, or s if none.
template<PolynomialType P>
std::size_t find_divisor(std::span<const P> divisors, std::span<const DivMask> masks,
                         const typename P::monomial_type& m, DivMask mm) {
    for (std::size_t i = 0; i < divisors.size(); ++i)
        if (may_divide(masks[i], mm) && divisors[i].leading_monomial().divides(m)) return i;
    return divisors.size();
}

} // namespace detail

namespace detail {

// The dividend p stored as one sorted array: every step is a merge with p.
template<PolynomialType P>
class MergingDividend {
public:
    using Term = typename P::Term;
    explicit MergingDividend(P p) : p_(std::move(p)) {}
    const Term* leading_term() { return p_.is_zero() ? nullptr : &p_.leading_term(); }
    // *this *= c, c != 0 (pseudo-division over a GCD domain)
    void scale(const typename P::coefficient_type& c) { p_ = p_.mul_term(c, P::monomial_type::one()); }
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
    const std::vector<DivMask> masks = divisor_masks(divisors);
    std::vector<Term> r;  // remainder terms, produced in descending order
    while (const Term* lt = p.leading_term()) {
        const std::size_t i = find_divisor(divisors, masks, lt->monomial, divmask(lt->monomial));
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

// ---- pseudo-division over a GCD domain (the integer strategy) -----------------

// Content (gcd of the coefficients) and the primitive normal form: the
// polynomial divided by its content and by the unit part of its leading
// coefficient (over Z: coprime coefficients, positive leading one).
template<PolynomialOverGCDDomain P>
typename P::coefficient_type content(const P& p) {
    using K = typename P::coefficient_type;
    K c = zero<K>();
    for (const auto& t : p.terms()) {
        c = gcd(c, t.coefficient);
        if (c == one<K>()) break;
    }
    return c;
}

template<PolynomialOverGCDDomain P>
P make_primitive(const P& p) {
    using K = typename P::coefficient_type;
    using Term = typename P::Term;
    if (p.is_zero()) return p;
    const K d = content(p) * unit_part(p.leading_coefficient());
    if (d == one<K>()) return p;
    std::vector<Term> terms(p.terms().begin(), p.terms().end());
    for (auto& t : terms) t.coefficient = exact_div(t.coefficient, d);
    return P::from_sorted_terms(std::move(terms));
}

namespace detail {

// Fraction-free reduction: a division step with the divisor f and
// g = gcd(LC(p), LC(f)) replaces p by (LC(f)/g) p - (LC(p)/g) x^m f; the
// dividend lives in a geobucket (the merges stay logarithmic), and the
// remainder terms collected so far are scaled together with p. The result r
// therefore satisfies r = c f - sum q_i f_i for a constant c != 0, and no
// term of r is divisible by a leading monomial of the divisors. The contents
// of p and r are stripped periodically to bound the coefficient growth; when
// the caller asks for the constant c (`multiplier`), stripping is off, so
// that c stays an exact element of the domain.
template<PolynomialOverGCDDomain P>
P pseudo_reduce_raw(const P& f, std::span<const P> divisors, ReductionStats* stats,
                    typename P::coefficient_type* multiplier = nullptr) {
    using K = typename P::coefficient_type;
    using M = typename P::monomial_type;
    using Term = typename P::Term;
    const std::vector<DivMask> masks = divisor_masks(divisors);
    MergingDividend<P> p(f);
    if (multiplier) *multiplier = one<K>();
    std::vector<Term> r;   // descending
    std::size_t since_strip = 0;
    while (const Term* lt = p.leading_term()) {
        const std::size_t i = find_divisor(divisors, masks, lt->monomial, divmask(lt->monomial));
        if (i == divisors.size()) {
            r.push_back(p.pop_leading_term());
            if (stats) ++stats->remainder_terms;
            continue;
        }
        const P& d = divisors[i];
        const K g = gcd(lt->coefficient, d.leading_coefficient());
        const K a = exact_div(d.leading_coefficient(), g);
        const K b = exact_div(lt->coefficient, g);
        const M m = lt->monomial / d.leading_monomial();   // lt is invalidated below
        if (stats) {
            ++stats->reduction_steps;
            if (i < stats->divisor_sugar.size())
                stats->sugar = std::max<std::uint64_t>(stats->sugar, m.degree() + stats->divisor_sugar[i]);
        }
        if (!(a == one<K>())) {
            p.scale(a);
            for (auto& t : r) t.coefficient = t.coefficient * a;
            if (multiplier) *multiplier = *multiplier * a;
        }
        p.add_scaled(d, -b, m);
        if (!multiplier && ++since_strip == 64) {
            since_strip = 0;
            P rest = std::move(p).to_polynomial();
            K c = zero<K>();
            for (const auto& t : r) c = gcd(c, t.coefficient);
            for (const auto& t : rest.terms()) {
                if (c == one<K>()) break;
                c = gcd(c, t.coefficient);
            }
            if (!(c == one<K>()) && !is_zero(c)) {
                for (auto& t : r) t.coefficient = exact_div(t.coefficient, c);
                std::vector<Term> pt(rest.terms().begin(), rest.terms().end());
                for (auto& t : pt) t.coefficient = exact_div(t.coefficient, c);
                rest = P::from_sorted_terms(std::move(pt));
            }
            p = MergingDividend<P>(std::move(rest));
        }
    }
    std::ranges::reverse(r);
    return P::from_sorted_terms(std::move(r));
}

} // namespace detail

// Normal form of f over a GCD domain, fraction-free: equal, up to a nonzero
// constant of the fraction field, to the remainder of the division; returned
// primitive with a normalized leading unit.
template<PolynomialOverGCDDomain P>
P reduce(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    return make_primitive(detail::pseudo_reduce_raw(f, divisors, stats));
}

// Top reduction: cancel leading terms while possible, stop at the first
// leading term that is not divisible by any LT(f_i). The result is zero or
// has a leading term irreducible modulo F (enough for Buchberger's criterion).
template<PolynomialOverField P>
P top_reduce(const P& f, std::span<const P> divisors, ReductionStats* stats = nullptr) {
    const std::vector<DivMask> masks = detail::divisor_masks(divisors);
    Geobucket<P> p(f);
    while (const auto* lt = p.leading_term()) {
        const std::size_t i = detail::find_divisor(divisors, masks, lt->monomial, divmask(lt->monomial));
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
