#pragma once

// Algorithms on univariate polynomials:
//   - square-free decomposition (Yun, characteristic 0);
//   - factorization over GF(p): square-free factorization, distinct-degree
//     factorization, equal-degree factorization (Cantor-Zassenhaus);
//   - Rabin's irreducibility test over GF(p);
//   - Sylvester matrix and resultant via fraction-free Bareiss elimination
//     (works over any integral domain, e.g. Z, Q[y], GF(p)[y, z]).

#include <algorithm>
#include <cstdint>
#include <random>
#include <utility>
#include <vector>

#include "../core/concepts.hpp"
#include "../core/results.hpp"
#include "../rings/gcd.hpp"
#include "../rings/integer.hpp"
#include "../rings/modular.hpp"
#include "univariate.hpp"

namespace algebra {

// ---- square-free decomposition ----------------------------------------------

// Yun's algorithm: f = c * prod a_i^i with a_i square-free and pairwise coprime.
// Requires characteristic 0 (otherwise f' may vanish).
template<Field F>
    requires (characteristic_v<F> == 0)
Factorization<UPoly<F>> square_free_decomposition(const UPoly<F>& f) {
    using P = UPoly<F>;
    Factorization<P> result{P(f.leading_coefficient()), {}};
    if (f.degree() <= 0) return result;
    P a = f.monic();
    P d = a.derivative();
    P g = gcd(a, d);
    P b = a.divmod(g).quotient;
    P c = d.divmod(g).quotient;
    P e = c - b.derivative();
    for (std::size_t i = 1; b.degree() > 0; ++i) {
        P h = gcd(b, e);
        if (h.degree() > 0) result.factors.emplace_back(h, i);
        b = b.divmod(h).quotient;
        c = e.divmod(h).quotient;
        e = c - b.derivative();
    }
    return result;
}

// ---- arithmetic modulo a polynomial over GF(p) -------------------------------

template<Field F>
UPoly<F> mulmod(const UPoly<F>& a, const UPoly<F>& b, const UPoly<F>& m) {
    return (a * b).divmod(m).remainder;
}

// base^e mod m, e an arbitrary precision exponent (e.g. (p^d - 1) / 2).
template<Field F>
UPoly<F> powmod(UPoly<F> base, Integer e, const UPoly<F>& m) {
    UPoly<F> result = UPoly<F>::one().divmod(m).remainder;
    base = base.divmod(m).remainder;
    while (e > 0) {
        if (boost::multiprecision::bit_test(e, 0)) result = mulmod(result, base, m);
        e >>= 1;
        if (e > 0) base = mulmod(base, base, m);
    }
    return result;
}

namespace detail {

// p-th root of a polynomial in x^p over GF(p): since a^p = a for a in GF(p),
// sum c_i x^(ip) = (sum c_i x^i)^p.
template<std::uint64_t P>
UPoly<GFp<P>> pth_root(const UPoly<GFp<P>>& f) {
    std::vector<GFp<P>> c;
    for (std::size_t i = 0; i < f.size(); i += P) c.push_back(f.coeff(i));
    return UPoly<GFp<P>>(std::move(c));
}

inline std::vector<std::uint64_t> prime_divisors(std::uint64_t n) {
    std::vector<std::uint64_t> result;
    for (std::uint64_t d = 2; d * d <= n; ++d)
        if (n % d == 0) {
            result.push_back(d);
            while (n % d == 0) n /= d;
        }
    if (n > 1) result.push_back(n);
    return result;
}

template<std::uint64_t P>
UPoly<GFp<P>> random_poly(std::size_t below_degree, std::mt19937_64& rng) {
    std::uniform_int_distribution<std::uint64_t> dist(0, P - 1);
    std::vector<GFp<P>> c(below_degree);
    for (auto& x : c) x = GFp<P>::from_raw(dist(rng));
    return UPoly<GFp<P>>(std::move(c));
}

} // namespace detail

// Square-free factorization over GF(p) (monic input): f = prod a_i^i.
template<std::uint64_t P>
std::vector<std::pair<UPoly<GFp<P>>, std::size_t>> square_free_factorization(const UPoly<GFp<P>>& f) {
    using Poly = UPoly<GFp<P>>;
    std::vector<std::pair<Poly, std::size_t>> result;
    if (f.degree() <= 0) return result;
    Poly d = f.derivative();
    if (d.is_zero()) {
        // f = g(x^p) = g^(1/p)(x)^p
        for (auto [g, m] : square_free_factorization<P>(detail::pth_root<P>(f)))
            result.emplace_back(std::move(g), m * P);
        return result;
    }
    Poly c = gcd(f, d);
    Poly w = f.divmod(c).quotient;
    for (std::size_t i = 1; w.degree() > 0; ++i) {
        Poly y = gcd(w, c);
        Poly fac = w.divmod(y).quotient;
        if (fac.degree() > 0) result.emplace_back(fac, i);
        w = y;
        c = c.divmod(y).quotient;
    }
    if (c.degree() > 0) {
        for (auto [g, m] : square_free_factorization<P>(detail::pth_root<P>(c)))
            result.emplace_back(std::move(g), m * P);
    }
    return result;
}

// Distinct-degree factorization of a monic square-free f:
// returns pairs (g_d, d), g_d = product of all irreducible factors of degree d.
template<std::uint64_t P>
std::vector<std::pair<UPoly<GFp<P>>, std::size_t>> distinct_degree_factorization(UPoly<GFp<P>> f) {
    using Poly = UPoly<GFp<P>>;
    std::vector<std::pair<Poly, std::size_t>> result;
    const Poly x = Poly::x();
    Poly h = x;  // h = x^(p^d) mod f
    for (std::size_t d = 1; f.degree() >= static_cast<long long>(2 * d); ++d) {
        h = powmod(h, Integer(P), f);
        Poly g = gcd(f, h - x);
        if (g.degree() > 0) {
            result.emplace_back(g, d);
            f = f.divmod(g).quotient;
            h = h.divmod(f).remainder;
        }
    }
    if (f.degree() > 0) result.emplace_back(f, static_cast<std::size_t>(f.degree()));
    return result;
}

// Equal-degree factorization (Cantor-Zassenhaus): f is monic, square-free and
// a product of irreducible factors of the same degree d.
template<std::uint64_t P>
void equal_degree_factorization(const UPoly<GFp<P>>& f, std::size_t d, std::mt19937_64& rng,
                                std::vector<UPoly<GFp<P>>>& out) {
    using Poly = UPoly<GFp<P>>;
    if (f.degree() <= static_cast<long long>(d)) {
        out.push_back(f);
        return;
    }
    const Integer q = boost::multiprecision::pow(Integer(P), static_cast<unsigned>(d));
    while (true) {
        Poly a = detail::random_poly<P>(static_cast<std::size_t>(f.degree()), rng);
        if (a.degree() <= 0) continue;
        Poly g = gcd(a, f);
        if (g.degree() <= 0) {
            if constexpr (P == 2) {
                // trace map a + a^2 + ... + a^(2^(d-1)) splits the factors
                Poly t = a, s = a;
                for (std::size_t i = 1; i < d; ++i) {
                    s = mulmod(s, s, f);
                    t += s;
                }
                g = gcd(t, f);
            } else {
                Poly b = powmod(a, (q - 1) / 2, f);
                g = gcd(b - Poly::one(), f);
            }
        }
        if (g.degree() > 0 && g.degree() < f.degree()) {
            equal_degree_factorization<P>(g, d, rng, out);
            equal_degree_factorization<P>(f.divmod(g).quotient, d, rng, out);
            return;
        }
    }
}

// Complete factorization over GF(p): f = lc * prod f_i^{k_i}, f_i monic irreducible.
template<std::uint64_t P>
Factorization<UPoly<GFp<P>>> factorize(const UPoly<GFp<P>>& f, std::uint64_t seed = 2026) {
    using Poly = UPoly<GFp<P>>;
    Factorization<Poly> result{Poly(f.leading_coefficient()), {}};
    if (f.degree() <= 0) return result;
    std::mt19937_64 rng(seed);
    for (auto& [sf, mult] : square_free_factorization<P>(f.monic())) {
        for (auto& [g, d] : distinct_degree_factorization<P>(sf)) {
            std::vector<Poly> irreducibles;
            equal_degree_factorization<P>(g, d, rng, irreducibles);
            for (auto& h : irreducibles) result.factors.emplace_back(std::move(h), mult);
        }
    }
    std::ranges::sort(result.factors, [](const auto& a, const auto& b) {
        if (a.first.degree() != b.first.degree()) return a.first.degree() < b.first.degree();
        const auto& ca = a.first.coeffs();
        const auto& cb = b.first.coeffs();
        return std::ranges::lexicographical_compare(ca, cb, [](const auto& u, const auto& v) { return u.value() < v.value(); });
    });
    return result;
}

// Rabin's test: f of degree n is irreducible over GF(p) iff x^(p^n) = x mod f
// and gcd(x^(p^(n/q)) - x, f) = 1 for every prime q | n.
template<std::uint64_t P>
bool is_irreducible(const UPoly<GFp<P>>& f) {
    using Poly = UPoly<GFp<P>>;
    const long long n = f.degree();
    if (n <= 0) return false;
    if (n == 1) return true;
    const Poly g = f.monic();
    const Poly x = Poly::x();
    for (std::uint64_t q : detail::prime_divisors(static_cast<std::uint64_t>(n))) {
        Integer e = boost::multiprecision::pow(Integer(P), static_cast<unsigned>(static_cast<std::uint64_t>(n) / q));
        Poly h = powmod(x, e, g);
        if (gcd(g, h - x).degree() > 0) return false;
    }
    Integer e = boost::multiprecision::pow(Integer(P), static_cast<unsigned>(n));
    return powmod(x, e, g) == x.divmod(g).remainder;
}

// ---- Sylvester matrix and resultant ------------------------------------------

template<CommutativeRing R>
using Matrix = std::vector<std::vector<R>>;

template<CommutativeRing R>
Matrix<R> sylvester_matrix(const UPoly<R>& f, const UPoly<R>& g) {
    const std::size_t m = static_cast<std::size_t>(f.degree());
    const std::size_t n = static_cast<std::size_t>(g.degree());
    const std::size_t size = m + n;
    Matrix<R> s(size, std::vector<R>(size, zero<R>()));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j <= m; ++j) s[i][i + j] = f.coeff(m - j);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j <= n; ++j) s[n + i][i + j] = g.coeff(n - j);
    return s;
}

// Bareiss fraction-free Gaussian elimination: every division is exact, so the
// determinant is computed inside the integral domain itself.
template<IntegralDomain R>
R determinant(Matrix<R> a) {
    const std::size_t n = a.size();
    if (n == 0) return one<R>();
    R sign = one<R>();
    R prev = one<R>();
    for (std::size_t k = 0; k + 1 < n; ++k) {
        if (is_zero(a[k][k])) {
            std::size_t p = k + 1;
            while (p < n && is_zero(a[p][k])) ++p;
            if (p == n) return zero<R>();
            std::swap(a[k], a[p]);
            sign = -sign;
        }
        for (std::size_t i = k + 1; i < n; ++i)
            for (std::size_t j = k + 1; j < n; ++j)
                a[i][j] = exact_div(a[i][j] * a[k][k] - a[i][k] * a[k][j], prev);
        prev = a[k][k];
    }
    return sign * a[n - 1][n - 1];
}

// res(f, g) = det Sylvester(f, g); vanishes iff f and g have a common root
// (in an algebraic closure) or both leading coefficients vanish.
template<IntegralDomain R>
R resultant(const UPoly<R>& f, const UPoly<R>& g) {
    if (f.is_zero() || g.is_zero()) return zero<R>();
    if (f.degree() == 0) return power(f.leading_coefficient(), static_cast<unsigned long long>(g.degree()));
    if (g.degree() == 0) return power(g.leading_coefficient(), static_cast<unsigned long long>(f.degree()));
    return determinant(sylvester_matrix(f, g));
}

} // namespace algebra
