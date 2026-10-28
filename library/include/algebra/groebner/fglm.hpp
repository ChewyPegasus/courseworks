#pragma once

// FGLM (Faugere, Gianni, Lazard, Mora, Efficient computation of
// zero-dimensional Groebner bases by change of ordering, J. Symb. Comput. 16,
// 1993): the reduced Groebner basis of a zero-dimensional ideal with respect
// to a new order O2 from the reduced basis G1 with respect to O1.
//
// The quotient ring k[x]/I is a finite-dimensional vector space with the
// basis B1 of monomials standard for G1 (the finiteness theorem). The normal
// form NF(f) of a polynomial is a vector in k^D, D = |B1|, and multiplication
// by a variable is a linear map T_i. Monomials m are visited in increasing
// O2-order; v(m) = NF(m) is computed as T_i v(m') for m = x_i m'. If v(m) is
// a linear combination of the vectors of the O2-standard monomials found so
// far, then m - sum c_s s lies in the ideal and is an element of the new
// basis (its tail is O2-standard, so the basis is reduced by construction);
// otherwise m is O2-standard itself and its multiples enter the queue.
// Candidates divisible by a found leading monomial are skipped, so every
// visited monomial costs O(D^2) field operations and the whole conversion
// costs O(n D^3) (the complexity of the original paper).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <queue>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "../poly/concepts.hpp"
#include "../poly/division.hpp"
#include "../poly/divmask.hpp"
#include "../poly/polynomial.hpp"
#include "basis.hpp"

namespace algebra {

// The reduced Groebner basis of <G1> with respect to O2, where G1 is the
// reduced basis of a zero-dimensional ideal with respect to its own order.
template<typename O2, PolynomialOverField P>
std::vector<Polynomial<typename P::coefficient_type, O2, typename P::monomial_type>> fglm(std::span<const P> G1) {
    using K = typename P::coefficient_type;
    using M = typename P::monomial_type;
    using P2 = Polynomial<K, O2, M>;

    if (G1.empty()) return {};
    // the ideal (1): the basis of any order is {1}
    if (G1.size() == 1 && G1.front().leading_monomial().is_one())
        return {make_monic(P2::from_terms({{M::one(), one<K>()}}))};

    // number of variables and the zero-dimensionality test: every variable
    // carries a pure power among the leading monomials (finiteness theorem)
    std::size_t nvars = 0;
    for (const P& g : G1)
        for (const auto& t : g.terms()) nvars = std::max(nvars, t.monomial.size());
    std::vector<M> lms1;
    for (const P& g : G1) lms1.push_back(g.leading_monomial());
    for (std::size_t i = 0; i < nvars; ++i) {
        const bool pure = std::ranges::any_of(lms1, [&](const M& m) {
            if (m[i] == 0) return false;
            for (std::size_t j = 0; j < m.size(); ++j)
                if (j != i && m[j] != 0) return false;
            return true;
        });
        if (!pure) throw std::invalid_argument("fglm: the ideal is not zero-dimensional");
    }

    // B1: monomials standard for G1 (not divisible by a leading monomial)
    std::vector<DivMask> lm_masks;
    for (const M& m : lms1) lm_masks.push_back(divmask(m));
    auto reducible = [&](const M& m) {
        const DivMask mm = divmask(m);
        for (std::size_t k = 0; k < lms1.size(); ++k)
            if (may_divide(lm_masks[k], mm) && lms1[k].divides(m)) return true;
        return false;
    };
    std::vector<M> B1{M::one()};
    std::unordered_map<M, std::uint32_t> index_of{{M::one(), 0}};
    for (std::size_t head = 0; head < B1.size(); ++head) {
        const M m = B1[head];   // by value: B1 reallocates
        for (std::size_t i = 0; i < nvars; ++i) {
            M mi = m * M::variable(i);
            if (index_of.contains(mi) || reducible(mi)) continue;
            index_of.emplace(mi, static_cast<std::uint32_t>(B1.size()));
            B1.push_back(std::move(mi));
        }
    }
    const std::size_t D = B1.size();

    // multiplication matrices: column b of T_i is NF(x_i * B1[b])
    auto nf_vector = [&](const M& m) {
        std::vector<K> v(D, zero<K>());
        if (const auto it = index_of.find(m); it != index_of.end()) {
            v[it->second] = one<K>();
            return v;
        }
        const P r = reduce(P::from_terms({{m, one<K>()}}), G1);
        for (const auto& t : r.terms()) v[index_of.at(t.monomial)] = t.coefficient;
        return v;
    };
    std::vector<std::vector<std::vector<K>>> T(nvars);
    for (std::size_t i = 0; i < nvars; ++i) {
        T[i].resize(D);
        detail::run_jobs_over<K>(D, [&](std::size_t b) { T[i][b] = nf_vector(B1[b] * M::variable(i)); });
    }

    // monomials in increasing O2-order; a candidate remembers its parent
    // among the O2-standard monomials, so v(m) is one matrix-vector product
    struct Cand {
        M m;
        std::size_t parent;   // index into S2 (unused for m = 1)
        std::size_t var;
    };
    auto later = [](const Cand& a, const Cand& b) { return O2{}(a.m, b.m) > 0; };
    std::priority_queue<Cand, std::vector<Cand>, decltype(later)> queue(later);
    std::unordered_set<M> enqueued;

    std::vector<M> S2;                        // O2-standard monomials
    std::vector<std::vector<K>> S2v;          // their normal-form vectors
    struct EchelonRow {
        std::size_t pivot;
        std::vector<K> row;     // reduced vector, row[pivot] = 1
        std::vector<K> combo;   // its expression over S2 (indices 0..|S2|-1)
    };
    std::vector<EchelonRow> echelon;
    std::vector<M> lms2;                      // leading monomials found
    std::vector<DivMask> lms2_mask;
    std::vector<P2> G2;

    queue.push({M::one(), 0, 0});
    enqueued.insert(M::one());
    while (!queue.empty()) {
        Cand c = queue.top();
        queue.pop();
        {
            const DivMask cm = divmask(c.m);
            bool skip = false;
            for (std::size_t k = 0; k < lms2.size() && !skip; ++k)
                skip = may_divide(lms2_mask[k], cm) && lms2[k].divides(c.m);
            if (skip) continue;
        }
        // v(m): the unit vector for 1, otherwise T_var * v(parent)
        std::vector<K> v(D, zero<K>());
        if (c.m.is_one()) {
            v[index_of.at(M::one())] = one<K>();
        } else {
            const auto& pv = S2v[c.parent];
            const auto& Ti = T[c.var];
            for (std::size_t b = 0; b < D; ++b) {
                if (algebra::is_zero(pv[b])) continue;
                const auto& col = Ti[b];
                for (std::size_t r = 0; r < D; ++r) v[r] += pv[b] * col[r];
            }
        }
        // reduce against the echelon rows, keeping the expression over S2
        std::vector<K> u = v;
        std::vector<K> combo(S2.size(), zero<K>());
        for (const auto& e : echelon) {
            const K x = u[e.pivot];
            if (algebra::is_zero(x)) continue;
            for (std::size_t r = 0; r < D; ++r) u[r] -= x * e.row[r];
            for (std::size_t s = 0; s < e.combo.size(); ++s) combo[s] += x * e.combo[s];
        }
        const auto nz = std::ranges::find_if(u, [](const K& x) { return !algebra::is_zero(x); });
        if (nz == u.end()) {
            // m - sum combo_s s lies in the ideal: a new basis element
            std::vector<typename P2::Term> terms{{c.m, one<K>()}};
            for (std::size_t s = 0; s < combo.size(); ++s)
                if (!algebra::is_zero(combo[s])) terms.push_back({S2[s], -combo[s]});
            G2.push_back(P2::from_terms(std::move(terms)));
            lms2.push_back(c.m);
            lms2_mask.push_back(divmask(c.m));
            continue;
        }
        // m is O2-standard: normalize, add to the echelon, enqueue multiples.
        // The invariant of a row is row = sum combo_t v(S2[t]): here
        // u = inv v - sum (inv combo_t) v(S2[t]) with v = v(S2[new]).
        const std::size_t pivot = static_cast<std::size_t>(nz - u.begin());
        const K inv = one<K>() / u[pivot];
        for (auto& x : u) x *= inv;
        for (auto& x : combo) x = -(x * inv);
        combo.push_back(inv);
        S2.push_back(c.m);
        S2v.push_back(std::move(v));
        echelon.push_back({pivot, std::move(u), std::move(combo)});
        if (S2.size() > D) throw std::logic_error("fglm: more standard monomials than the dimension");
        for (std::size_t i = 0; i < nvars; ++i) {
            M mi = S2.back() * M::variable(i);
            if (enqueued.insert(mi).second) queue.push({std::move(mi), S2.size() - 1, i});
        }
    }

    std::ranges::sort(G2, [](const P2& a, const P2& b) { return O2{}(a.leading_monomial(), b.leading_monomial()) < 0; });
    return G2;
}

template<typename O2, PolynomialOverField P>
std::vector<Polynomial<typename P::coefficient_type, O2, typename P::monomial_type>> fglm(const std::vector<P>& G1) {
    return fglm<O2>(std::span<const P>(G1));
}

} // namespace algebra
