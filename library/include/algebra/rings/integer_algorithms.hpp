#pragma once

// Primality test and factorization in Z (prime elements of the Euclidean
// domain Z). The previous project used trial division on long long; here the
// numbers are arbitrary precision, so the Miller-Rabin test and Pollard's rho
// method are used, with trial division for small factors.

#include <algorithm>
#include <cstdint>
#include <map>
#include <vector>

#include "../core/results.hpp"
#include "integer.hpp"

namespace algebra {

namespace detail {

inline Integer powmod(Integer base, Integer exp, const Integer& mod) {
    return boost::multiprecision::powm(base, exp, mod);
}

inline bool miller_rabin_round(const Integer& n, const Integer& d, unsigned s, const Integer& a) {
    Integer x = powmod(a % n, d, n);
    if (x == 1 || x == n - 1) return true;
    for (unsigned r = 1; r < s; ++r) {
        x = x * x % n;
        if (x == n - 1) return true;
    }
    return false;
}

} // namespace detail

// Miller-Rabin with the first 20 primes as bases: deterministic for n < 3.3e24,
// a strong probable-prime test beyond that.
inline bool is_prime(const Integer& n) {
    if (n < 2) return false;
    static constexpr int small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71};
    for (int p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    Integer d = n - 1;
    unsigned s = 0;
    while (boost::multiprecision::bit_test(d, 0) == false) { d >>= 1; ++s; }
    for (int a : small) {
        if (!detail::miller_rabin_round(n, d, s, Integer(a))) return false;
    }
    return true;
}

namespace detail {

// Pollard's rho with Floyd cycle detection; returns a non-trivial divisor of
// a composite n (n odd, not a prime power of a small prime).
inline Integer pollard_rho(const Integer& n) {
    for (Integer c = 1;; c += 1) {
        auto f = [&](const Integer& x) { return (x * x + c) % n; };
        Integer x = 2, y = 2, d = 1;
        while (d == 1) {
            x = f(x);
            y = f(f(y));
            d = boost::multiprecision::gcd(boost::multiprecision::abs(x - y), n);
        }
        if (d != n) return d;
    }
}

inline void factor_into(Integer n, std::map<Integer, std::size_t>& out) {
    if (n == 1) return;
    if (is_prime(n)) { ++out[n]; return; }
    Integer d = pollard_rho(n);
    factor_into(d, out);
    factor_into(n / d, out);
}

} // namespace detail

// n = unit * prod p_i^{k_i}, unit = +-1, primes in increasing order.
inline Factorization<Integer> factorize(const Integer& n) {
    Factorization<Integer> result{n.sign() < 0 ? Integer(-1) : Integer(1), {}};
    if (n.is_zero()) {
        result.unit = 0;
        return result;
    }
    Integer m = boost::multiprecision::abs(n);
    std::map<Integer, std::size_t> primes;
    for (unsigned p = 2; p < 1000 && p * p <= m; p += (p == 2 ? 1 : 2)) {
        while (m % p == 0) { ++primes[Integer(p)]; m /= p; }
    }
    detail::factor_into(m, primes);
    for (auto& [p, k] : primes) result.factors.emplace_back(p, k);
    return result;
}

} // namespace algebra
