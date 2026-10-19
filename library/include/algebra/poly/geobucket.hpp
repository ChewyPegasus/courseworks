#pragma once

// Geobuckets (T. Yan, "The geobucket data structure for polynomials", 1998).
//
// In the division algorithm the dividend p is updated by p := p - c x^m f_i
// many times. With a plain sorted array every update is a merge with the whole
// of p, O(|p| + |f_i|) per step even when f_i is short. A geobucket keeps p as
// a sum of polynomials ("buckets") of geometrically growing capacity
// (16, 64, 256, ... terms): an update is merged into the smallest bucket that
// can hold it, and a bucket that overflows is merged into the next one, so
// each term takes part in O(log |p|) merges. The leading term of p is found
// among the leading terms of the buckets (equal ones are added up, cancelled
// ones removed).

#include <cstddef>
#include <utility>
#include <vector>

#include "../core/traits.hpp"
#include "concepts.hpp"

namespace algebra {

template<PolynomialType P>
class Geobucket {
public:
    using Term = typename P::Term;
    using R = typename P::coefficient_type;
    using M = typename P::monomial_type;
    using O = typename P::order_type;

    Geobucket() = default;
    explicit Geobucket(P p) { insert(std::move(p)); }

    // *this += c x^m g
    void add_scaled(const P& g, const R& c, const M& m) {
        if (g.is_zero() || algebra::is_zero(c)) return;
        const std::size_t k = index_for(g.size());
        ensure(k);
        buckets_[k].add_scaled(g, c, m);
        carry(k);
        lead_ = none;
    }

    // The leading term of the sum, or nullptr if the sum is zero. The pointer is
    // valid until the next modification.
    const Term* leading_term() {
        if (lead_ != none) return &buckets_[lead_].leading_term();
        while (true) {
            std::size_t best = none;
            for (std::size_t j = 0; j < buckets_.size(); ++j) {
                if (buckets_[j].is_zero()) continue;
                if (best == none || O{}(buckets_[j].leading_monomial(), buckets_[best].leading_monomial()) > 0) best = j;
            }
            if (best == none) return nullptr;
            // add up the equal leading terms of other buckets into bucket `best`
            bool merged = false;
            R sum = buckets_[best].leading_coefficient();
            for (std::size_t j = 0; j < buckets_.size(); ++j) {
                if (j == best || buckets_[j].is_zero()) continue;
                if (buckets_[j].leading_monomial() == buckets_[best].leading_monomial()) {
                    sum += buckets_[j].pop_leading_term().coefficient;
                    merged = true;
                }
            }
            if (merged) {
                Term t = buckets_[best].pop_leading_term();
                if (algebra::is_zero(sum)) continue;  // cancelled: look again
                t.coefficient = std::move(sum);
                buckets_[best].push_leading_term(std::move(t));
            }
            lead_ = best;
            return &buckets_[best].leading_term();
        }
    }

    bool is_zero() { return leading_term() == nullptr; }

    // Removes and returns the leading term; precondition: !is_zero().
    Term pop_leading_term() {
        leading_term();
        Term t = buckets_[lead_].pop_leading_term();
        lead_ = none;
        return t;
    }

    // The sum of all buckets as one polynomial.
    P to_polynomial() && {
        P result;
        for (auto& b : buckets_) result.add_scaled(b, algebra::one<R>(), M::one());
        buckets_.clear();
        lead_ = none;
        return result;
    }

private:
    static constexpr std::size_t none = static_cast<std::size_t>(-1);
    std::vector<P> buckets_;
    std::size_t lead_ = none;  // bucket holding the canonical leading term, if known

    static std::size_t capacity(std::size_t k) { return std::size_t(16) << (2 * k); }  // 16 * 4^k
    static std::size_t index_for(std::size_t n) {
        std::size_t k = 0;
        while (capacity(k) < n) ++k;
        return k;
    }
    void ensure(std::size_t k) {
        if (buckets_.size() <= k) buckets_.resize(k + 1);
    }
    void insert(P p) {
        if (p.is_zero()) return;
        const std::size_t k = index_for(p.size());
        ensure(k);
        buckets_[k].add_scaled(p, algebra::one<R>(), M::one());
        carry(k);
    }
    // move overflowing buckets up
    void carry(std::size_t k) {
        while (buckets_[k].size() > capacity(k)) {
            ensure(k + 1);
            buckets_[k + 1].add_scaled(buckets_[k], algebra::one<R>(), M::one());
            buckets_[k] = P();
            ++k;
        }
    }
};

} // namespace algebra
