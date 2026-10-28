#pragma once

// Normalization of Groebner bases (Cox, Little, O'Shea, ch. 2, par. 7).
//
// A Groebner basis G is minimal if LC(g) = 1 and LM(g) is not divisible by
// the leading monomial of another element; it is reduced if moreover no
// monomial of g lies in <LT(G \ {g})>. The reduced Groebner basis of an ideal
// is unique for a fixed monomial order, so two ideals are equal iff their
// reduced bases coincide. Every algorithm of this module returns it.

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

#include "../core/thread_pool.hpp"
#include "../poly/concepts.hpp"
#include "../poly/division.hpp"

namespace algebra {

namespace detail {

// Parallel loop that carries the run-time modulus (ModP) into the workers:
// a coefficient type with a Scope has a thread-local context that the jobs
// must set up before they may do arithmetic.
template<typename K, typename F>
void run_jobs_over(std::size_t jobs, F&& f) {
    // note: inside a template "K::Scope(p)" would parse as a call of a static
    // function, so the constructibility is asked for via the concept
    if constexpr (requires {
                      typename K::Scope;
                      { K::current_modulus() } -> std::convertible_to<std::uint64_t>;
                      requires std::constructible_from<typename K::Scope, std::uint64_t>;
                  }) {
        const std::uint64_t p = K::current_modulus();
        ThreadPool::instance().run(jobs, [&](std::size_t i) {
            typename K::Scope scope(p);
            f(i);
        });
    } else {
        ThreadPool::instance().run(jobs, std::forward<F>(f));
    }
}

} // namespace detail

// p / LC(p) (zero stays zero).
template<PolynomialOverField P>
P make_monic(const P& p) {
    if (p.is_zero()) return p;
    using K = typename P::coefficient_type;
    using M = typename P::monomial_type;
    const K& lc = p.leading_coefficient();
    if (lc == one<K>()) return p;
    return p.mul_term(one<K>() / lc, M::one());
}

// The canonical generator: monic over a field, primitive with a normalized
// leading unit over a GCD domain (the integer strategy).
template<GroebnerPolynomial P>
P normalize_generator(const P& p) {
    if constexpr (PolynomialOverField<P>) return make_monic(p);
    else return make_primitive(p);
}

// Normalized elements of G whose leading monomials are not divisible by the
// leading monomial of another element (of equal leading monomials the first
// one is kept); a minimal Groebner basis if G is a Groebner basis.
template<GroebnerPolynomial P>
std::vector<P> minimal_basis(std::span<const P> G) {
    std::vector<P> out;
    for (std::size_t i = 0; i < G.size(); ++i) {
        if (G[i].is_zero()) continue;
        const auto& mi = G[i].leading_monomial();
        bool redundant = false;
        for (std::size_t j = 0; j < G.size() && !redundant; ++j) {
            if (j == i || G[j].is_zero()) continue;
            const auto& mj = G[j].leading_monomial();
            // a proper divisor, or an equal leading monomial of an earlier element
            if (mj.divides(mi) && (!(mj == mi) || j < i)) redundant = true;
        }
        if (!redundant) out.push_back(normalize_generator(G[i]));
    }
    return out;
}

// Reduces every element of a minimal basis modulo the others (the leading
// monomials do not change, so the result is the reduced Groebner basis),
// sorted by the leading monomial in ascending order.
//
// Only the tail of an element reduces: its monomials are smaller than the
// leading monomial, so they are never divisible by it (m | m' implies
// m <= m'), and the whole set serves as the divisors without excluding the
// element itself. Each element is therefore reduced against the original set
// independently of the others - in parallel - and the answer is the reduced
// basis of the ideal, which is unique, the same as of the sequential passes.
template<GroebnerPolynomial P>
std::vector<P> interreduce(std::vector<P> G) {
    using K = typename P::coefficient_type;
    using O = typename P::order_type;
    using Term = typename P::Term;
    const std::vector<P> orig = G;
    const std::span<const P> all(orig);
    detail::run_jobs_over<K>(G.size(), [&](std::size_t i) {
        P tail = normalize_generator(orig[i]);
        Term lt = tail.pop_leading_term();
        if constexpr (PolynomialOverField<P>) {
            const P r = reduce(tail, all);
            std::vector<Term> terms(r.terms().begin(), r.terms().end());
            terms.push_back(std::move(lt));
            G[i] = P::from_sorted_terms(std::move(terms));
        } else {
            // fraction-free: the raw remainder is c * tail - sum q_j g_j, so
            // the leading term is scaled by the same c before normalization
            K c;
            const P r = detail::pseudo_reduce_raw(tail, all, nullptr, &c);
            std::vector<Term> terms(r.terms().begin(), r.terms().end());
            terms.push_back({lt.monomial, lt.coefficient * c});
            G[i] = make_primitive(P::from_sorted_terms(std::move(terms)));
        }
    });
    std::ranges::sort(G, [](const P& a, const P& b) { return O{}(a.leading_monomial(), b.leading_monomial()) < 0; });
    return G;
}

// The reduced Groebner basis of <G>, provided that G is a Groebner basis.
template<GroebnerPolynomial P>
std::vector<P> reduced_basis(std::span<const P> G) {
    return interreduce(minimal_basis(G));
}

template<GroebnerPolynomial P>
std::vector<P> reduced_basis(const std::vector<P>& G) {
    return reduced_basis(std::span<const P>(G));
}

// Is G (a list of polynomials) the reduced Groebner basis of the ideal it
// generates: a Groebner basis, monic, and no monomial reducible by another
// element's leading monomial.
template<PolynomialOverField P>
bool is_reduced_groebner_basis(std::span<const P> G) {
    for (std::size_t i = 0; i < G.size(); ++i) {
        if (G[i].is_zero() || !(G[i].leading_coefficient() == one<typename P::coefficient_type>())) return false;
        for (std::size_t j = 0; j < G.size(); ++j) {
            if (i == j) continue;
            const auto& lm = G[j].leading_monomial();
            for (const auto& t : G[i].terms())
                if (lm.divides(t.monomial)) return false;
        }
    }
    return is_groebner_basis(G);
}

} // namespace algebra
