#pragma once

// Generic operations on multivariate polynomials: evaluation, substitution,
// differentiation, homogenization and conversion to and from univariate
// polynomials with polynomial coefficients (k[x_1..x_n] = k[x_2..x_n][x_1]).

#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "../core/concepts.hpp"
#include "../rings/gcd.hpp"
#include "polynomial.hpp"
#include "univariate.hpp"
#include "univariate_algorithms.hpp"

namespace algebra {

// f(a_1, ..., a_n) with a_i in any commutative ring S that contains R
// (S = R gives the value, S = Polynomial gives substitution of polynomials).
template<CommutativeRing S, CommutativeRing R, typename O, MonomialType M>
S evaluate(const Polynomial<R, O, M>& f, std::span<const S> point) {
    S result = zero<S>();
    for (const auto& t : f.terms()) {
        S term = S(t.coefficient);
        for (std::size_t i = 0; i < t.monomial.size(); ++i) {
            if (t.monomial[i] == 0) continue;
            if (i >= point.size()) throw std::out_of_range("evaluate: not enough values");
            term *= power(point[i], t.monomial[i]);
        }
        result += term;
    }
    return result;
}

template<CommutativeRing S, CommutativeRing R, typename O, MonomialType M>
S evaluate(const Polynomial<R, O, M>& f, std::initializer_list<S> point) {
    return evaluate<S>(f, std::span<const S>(point.begin(), point.size()));
}

// f(x_1, ..., x_{var-1}, g, x_{var+1}, ...)
template<CommutativeRing R, typename O, MonomialType M>
Polynomial<R, O, M> substitute(const Polynomial<R, O, M>& f, std::size_t var, const Polynomial<R, O, M>& g) {
    using P = Polynomial<R, O, M>;
    P result;
    std::vector<exponent_t> e;
    for (const auto& t : f.terms()) {
        { const auto ex = t.monomial.exponents(); e.assign(ex.begin(), ex.end()); }
        exponent_t k = var < e.size() ? e[var] : 0;
        if (var < e.size()) e[var] = 0;
        result += P(t.coefficient, M::from_exponents(e)) * power(g, k);
    }
    return result;
}

// partial derivative d f / d x_var
template<CommutativeRing R, typename O, MonomialType M>
Polynomial<R, O, M> derivative(const Polynomial<R, O, M>& f, std::size_t var) {
    using P = Polynomial<R, O, M>;
    std::vector<typename P::Term> terms;
    std::vector<exponent_t> e;
    for (const auto& t : f.terms()) {
        exponent_t k = t.monomial[var];
        if (k == 0) continue;
        { const auto ex = t.monomial.exponents(); e.assign(ex.begin(), ex.end()); }
        e[var] -= 1;
        terms.push_back({M::from_exponents(e), t.coefficient * from_int<R>(k)});
    }
    return P::from_terms(std::move(terms));
}

template<CommutativeRing R, typename O, MonomialType M>
bool is_homogeneous(const Polynomial<R, O, M>& f) {
    if (f.is_zero()) return true;
    const auto d = f.terms().front().monomial.degree();
    for (const auto& t : f.terms())
        if (t.monomial.degree() != d) return false;
    return true;
}

// f^h(x_0, ..., x_n) = x_0^deg(f) f(x_1/x_0, ...): the new variable is put at
// index `var` (an unused index, e.g. nvars()).
template<CommutativeRing R, typename O, MonomialType M>
Polynomial<R, O, M> homogenize(const Polynomial<R, O, M>& f, std::size_t var) {
    using P = Polynomial<R, O, M>;
    const auto d = f.total_degree();
    std::vector<typename P::Term> terms;
    std::vector<exponent_t> e;
    for (const auto& t : f.terms()) {
        if (t.monomial[var] != 0) throw std::invalid_argument("homogenize: variable is in use");
        { const auto ex = t.monomial.exponents(); e.assign(ex.begin(), ex.end()); }
        if (e.size() <= var) e.resize(var + 1, 0);
        e[var] = static_cast<exponent_t>(d - t.monomial.degree());
        terms.push_back({M::from_exponents(e), t.coefficient});
    }
    return P::from_terms(std::move(terms));
}

// f in k[x_1..x_n] as a univariate polynomial in x_var with coefficients in
// k[x_1..x_n] (not involving x_var).
template<CommutativeRing R, typename O, MonomialType M>
UPoly<Polynomial<R, O, M>> to_univariate(const Polynomial<R, O, M>& f, std::size_t var) {
    using P = Polynomial<R, O, M>;
    std::vector<P> coeffs(static_cast<std::size_t>(f.degree(var)) + 1);
    std::vector<exponent_t> e;
    for (const auto& t : f.terms()) {
        { const auto ex = t.monomial.exponents(); e.assign(ex.begin(), ex.end()); }
        exponent_t k = var < e.size() ? e[var] : 0;
        if (var < e.size()) e[var] = 0;
        coeffs[k] += P(t.coefficient, M::from_exponents(e));
    }
    return UPoly<P>(std::move(coeffs));
}

template<CommutativeRing R, typename O, MonomialType M>
Polynomial<R, O, M> from_univariate(const UPoly<Polynomial<R, O, M>>& u, std::size_t var) {
    using P = Polynomial<R, O, M>;
    P result;
    for (std::size_t k = 0; k < u.size(); ++k)
        result += u.coeff(k) * P(one<R>(), M::variable(var, static_cast<exponent_t>(k)));
    return result;
}

// Resultant of f and g with respect to x_var: a polynomial in the remaining
// variables that lies in the ideal <f, g> (elimination of x_var, Cox ch. 3 par. 6).
template<IntegralDomain R, typename O, MonomialType M>
Polynomial<R, O, M> resultant(const Polynomial<R, O, M>& f, const Polynomial<R, O, M>& g, std::size_t var) {
    return resultant(to_univariate(f, var), to_univariate(g, var));
}

} // namespace algebra
