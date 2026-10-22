#pragma once

// Applications of Groebner bases (Cox, Little, O'Shea, ch. 2-5; Arzhantsev;
// Davenport, Siret, Tournier, ch. 3).
//
//   ideal_member(f, G)        - f in I iff its remainder modulo a Groebner basis is 0;
//   eliminate(G, k)           - G cap k[x_k, ..., x_{n-1}] for a lex (elimination)
//                               basis G: the k-th elimination ideal;
//   is_zero_dimensional(G, n) - finitely many solutions over the algebraic closure
//                               iff every variable has a pure power among LM(G);
//   standard_monomials(G, n)  - monomials outside <LT(G)>: a basis of k[x]/I; their
//                               number is the number of solutions with multiplicities;
//   solve_triangular(G, n, roots) - all solutions in K^n of a zero-dimensional
//                               ideal from its lex basis by back substitution;
//   roots_mod_p, rational_roots - root finders for GF(p)[x] and Q[x];
//   ideal_intersection(F1, F2) - I cap J = (t I + (1 - t) J) cap k[x];
//   radical_member(f, F)       - f in sqrt(I) iff 1 in <F, 1 - t f> (Rabinowitsch).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <span>
#include <vector>

#include "../poly/concepts.hpp"
#include "../poly/operations.hpp"
#include "../poly/order.hpp"
#include "../poly/polynomial.hpp"
#include "../poly/univariate.hpp"
#include "../poly/univariate_algorithms.hpp"
#include "../rings/fraction.hpp"
#include "../rings/integer.hpp"
#include "../rings/integer_algorithms.hpp"
#include "basis.hpp"
#include "buchberger.hpp"

namespace algebra {

template<PolynomialOverField P>
bool ideal_member(const P& f, std::span<const P> G) {
    return reduce(f, G).is_zero();
}

// Elements of G that do not contain x_0, ..., x_{k-1}.
template<PolynomialOverField P>
std::vector<P> eliminate(std::span<const P> G, std::size_t k) {
    std::vector<P> out;
    for (const P& g : G) {
        bool free = true;
        for (const auto& t : g.terms()) {
            for (std::size_t v = 0; v < k && free; ++v)
                if (t.monomial[v] != 0) free = false;
            if (!free) break;
        }
        if (free) out.push_back(g);
    }
    return out;
}

namespace detail {

// exponent of x_v in the pure power LM(g) = x_v^a, or 0 if LM(g) is not a pure power
template<typename M>
std::pair<std::size_t, exponent_t> pure_power(const M& m, std::size_t nvars) {
    std::size_t var = nvars;
    for (std::size_t v = 0; v < nvars; ++v)
        if (m[v] != 0) {
            if (var != nvars) return {nvars, 0};
            var = v;
        }
    return var == nvars ? std::pair<std::size_t, exponent_t>{nvars, 0} : std::pair{var, m[var]};
}

} // namespace detail

template<PolynomialOverField P>
bool is_zero_dimensional(std::span<const P> G, std::size_t nvars) {
    std::vector<char> has(nvars, 0);
    for (const P& g : G) {
        if (g.is_zero()) continue;
        if (g.leading_monomial().is_one()) return true;   // I = (1): no solutions at all
        auto [v, a] = detail::pure_power(g.leading_monomial(), nvars);
        if (v < nvars) has[v] = 1;
    }
    return std::ranges::all_of(has, [](char c) { return c != 0; });
}

// Standard monomials x^a (not divisible by any LM(g)) of a zero-dimensional
// ideal, given its Groebner basis; precondition: is_zero_dimensional.
template<PolynomialOverField P>
std::vector<typename P::monomial_type> standard_monomials(std::span<const P> G, std::size_t nvars) {
    using M = typename P::monomial_type;
    std::vector<exponent_t> bound(nvars, 0);
    std::vector<M> lms;
    for (const P& g : G) {
        if (g.is_zero()) continue;
        lms.push_back(g.leading_monomial());
        auto [v, a] = detail::pure_power(g.leading_monomial(), nvars);
        if (v < nvars && (bound[v] == 0 || a < bound[v])) bound[v] = a;
    }
    std::vector<M> out;
    if (std::ranges::any_of(lms, [](const M& m) { return m.is_one(); })) return out;
    std::vector<exponent_t> e(nvars, 0);
    // odometer over the box prod [0, bound_v)
    while (true) {
        M m = M::from_exponents(e);
        if (std::ranges::none_of(lms, [&](const M& l) { return l.divides(m); })) out.push_back(std::move(m));
        std::size_t v = 0;
        while (v < nvars && ++e[v] == bound[v]) e[v++] = 0;
        if (v == nvars) break;
    }
    return out;
}

template<PolynomialOverField P>
std::size_t quotient_dimension(std::span<const P> G, std::size_t nvars) {
    return standard_monomials(G, nvars).size();
}

// ---- solving zero-dimensional systems ----------------------------------------------

// Distinct roots in GF(p) of a nonzero polynomial (linear factors of the
// factorization by Cantor-Zassenhaus).
template<std::uint64_t Pm>
std::vector<GFp<Pm>> roots_mod_p(const UPoly<GFp<Pm>>& f) {
    std::vector<GFp<Pm>> out;
    if (f.degree() <= 0) return out;
    for (const auto& [g, k] : factorize<Pm>(f).factors)
        if (g.degree() == 1) out.push_back(-g.coeffs()[0] / g.coeffs()[1]);
    std::ranges::sort(out, [](const auto& a, const auto& b) { return a.value() < b.value(); });
    return out;
}

// Distinct rational roots of a nonzero polynomial over Q by the rational root
// theorem: a root p/q in lowest terms of a primitive integer polynomial has
// p | a_0 and q | a_n.
inline std::vector<Rational> rational_roots(const UPoly<Rational>& f) {
    std::vector<Rational> out;
    if (f.degree() <= 0) return out;
    // integer coefficients: multiply by the lcm of the denominators
    Integer den(1);
    for (const auto& c : f.coeffs()) den = den / gcd(den, c.denominator()) * c.denominator();
    std::vector<Integer> a;
    for (const auto& c : f.coeffs()) a.push_back(c.numerator() * (den / c.denominator()));
    std::size_t low = 0;
    while (is_zero(a[low])) ++low;
    if (low > 0) out.push_back(Rational(0));
    auto divisors = [](const Integer& n) {
        std::vector<Integer> ds{Integer(1)};
        for (const auto& [p, k] : factorize(abs(n)).factors) {
            const std::size_t cur = ds.size();
            Integer pk(1);
            for (std::size_t e = 1; e <= k; ++e) {
                pk *= p;
                for (std::size_t i = 0; i < cur; ++i) ds.push_back(ds[i] * pk);
            }
        }
        return ds;
    };
    const auto ps = divisors(a[low]);
    const auto qs = divisors(a.back());
    for (const auto& p : ps)
        for (const auto& q : qs)
            for (int sign : {1, -1}) {
                Rational r(Integer(sign) * p, q);
                if (is_zero(f(r)) && std::ranges::find(out, r) == out.end()) out.push_back(r);
            }
    std::ranges::sort(out, [](const Rational& x, const Rational& y) { return (x - y).numerator() < Integer(0); });
    return out;
}

// All solutions in K^n of the zero-dimensional ideal with lex Groebner basis
// G (x_0 > ... > x_{n-1}). For v = n-1, ..., 0 the elements of the elimination
// ideal I_v = G cap k[x_v, ..., x_{n-1}] that contain x_v are specialized at the
// partial solution; the common roots in K of the resulting univariate
// polynomials (roots of their gcd) extend it. Every solution is found, and every
// found point satisfies all of G.
template<PolynomialOverField P, typename RootFinder>
std::vector<std::vector<typename P::coefficient_type>> solve_triangular(std::span<const P> G, std::size_t nvars,
                                                                      RootFinder roots) {
    using K = typename P::coefficient_type;
    std::vector<std::vector<K>> out;
    std::vector<K> point(nvars, zero<K>());
    // level[v]: elements whose smallest-index variable is v
    std::vector<std::vector<P>> level(nvars + 1);
    for (const P& g : G) {
        std::size_t lowest = nvars;
        for (const auto& t : g.terms())
            for (std::size_t v = 0; v < nvars; ++v)
                if (t.monomial[v] != 0) {
                    lowest = std::min(lowest, v);
                    break;
                }
        level[lowest].push_back(g);
    }
    if (!level[nvars].empty()) return out;   // a nonzero constant: no solutions
    std::function<void(std::size_t)> extend = [&](std::size_t v) {
        if (v == 0) {
            out.push_back(point);
            return;
        }
        const std::size_t var = v - 1;
        UPoly<K> h;   // gcd of the specializations
        bool any = false;
        for (const P& g : level[var]) {
            P s = g;
            for (std::size_t w = var + 1; w < nvars; ++w) s = substitute(s, w, P(point[w]));
            std::vector<K> c;
            for (const auto& t : s.terms()) {
                const auto e = static_cast<std::size_t>(t.monomial[var]);
                if (c.size() <= e) c.resize(e + 1, zero<K>());
                c[e] += t.coefficient;
            }
            UPoly<K> u(std::move(c));
            h = any ? gcd(h, u) : u;
            any = true;
        }
        if (!any) return;   // not zero-dimensional in x_var
        for (const K& r : roots(h)) {
            point[var] = r;
            extend(var);
        }
        point[var] = zero<K>();
    };
    extend(nvars);
    return out;
}

// ---- operations with an auxiliary variable -------------------------------------------

namespace detail {

// p(x_0, ..., x_{n-1}) -> p(x_1, ..., x_n) in the ring with the extra variable
// x_0 first, ordered by an elimination order for x_0.
template<typename Q, typename P>
Q shift_up(const P& p, std::size_t nvars) {
    std::vector<typename Q::Term> terms;
    std::vector<exponent_t> e(nvars + 1, 0);
    for (const auto& t : p.terms()) {
        for (std::size_t v = 0; v < nvars; ++v) e[v + 1] = t.monomial[v];
        terms.push_back({Q::monomial_type::from_exponents(e), t.coefficient});
    }
    return Q::from_terms(std::move(terms));
}

template<typename P, typename Q>
P shift_down(const Q& q, std::size_t nvars) {
    std::vector<typename P::Term> terms;
    std::vector<exponent_t> e(nvars, 0);
    for (const auto& t : q.terms()) {
        for (std::size_t v = 0; v < nvars; ++v) e[v] = t.monomial[v + 1];
        terms.push_back({P::monomial_type::from_exponents(e), t.coefficient});
    }
    return P::from_terms(std::move(terms));
}

template<typename P>
std::size_t count_vars(std::span<const P> F) {
    std::size_t n = 0;
    for (const P& f : F) n = std::max(n, f.nvars());
    return n;
}

} // namespace detail

// I cap J for I = <F1>, J = <F2>: the generators t f, (1 - t) g are taken in
// the ring with an extra first variable t and an elimination order for t
// (BlockOrder<1, GRevLex, O>), and t is eliminated. Returns the reduced
// Groebner basis of I cap J in the order of P.
template<CoefficientField R, typename O, MonomialType M>
std::vector<Polynomial<R, O, M>> ideal_intersection(std::span<const Polynomial<R, O, M>> F1,
                                                    std::span<const Polynomial<R, O, M>> F2) {
    using P = Polynomial<R, O, M>;
    using Q = Polynomial<R, BlockOrder<1, GRevLex, O>, M>;
    const std::size_t n = std::max(detail::count_vars(F1), detail::count_vars(F2));
    const Q t = Q::variable(0);
    std::vector<Q> H;
    for (const P& f : F1) H.push_back(t * detail::shift_up<Q>(f, n));
    for (const P& g : F2) H.push_back((Q::one() - t) * detail::shift_up<Q>(g, n));
    const auto GQ = buchberger(std::span<const Q>(H));
    std::vector<P> out;
    for (const Q& q : eliminate(std::span<const Q>(GQ), 1)) out.push_back(detail::shift_down<P>(q, n));
    return reduced_basis(std::span<const P>(out));
}

// f in sqrt(<F>) iff 1 in <F, 1 - t f> (Rabinowitsch trick).
template<CoefficientField R, typename O, MonomialType M>
bool radical_member(const Polynomial<R, O, M>& f, std::span<const Polynomial<R, O, M>> F) {
    using P = Polynomial<R, O, M>;
    using Q = Polynomial<R, BlockOrder<1, GRevLex, O>, M>;
    std::vector<P> all(F.begin(), F.end());
    all.push_back(f);
    const std::size_t n = detail::count_vars(std::span<const P>(all));
    std::vector<Q> H;
    for (const P& g : F) H.push_back(detail::shift_up<Q>(g, n));
    H.push_back(Q::one() - Q::variable(0) * detail::shift_up<Q>(f, n));
    const auto GQ = buchberger(std::span<const Q>(H));
    return GQ.size() == 1 && GQ[0].leading_monomial().is_one();
}

} // namespace algebra
