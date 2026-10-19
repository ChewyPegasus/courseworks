#pragma once

// Multiplication of univariate polynomials over Z_n (n < 2^32) by the number
// theoretic transform (NTT), O(L log L) for L = 2^ceil(log2(n + m - 1)).
//
// The NTT needs 2^k-th roots of unity, which Z_n generally does not have, so
// the exact integer convolution of the representatives 0..n-1 is computed
// modulo three NTT-friendly primes p_i = c_i 2^{k_i} + 1 and reconstructed
// modulo n by Garner's mixed-radix algorithm, without big integers. This is
// correct as long as every coefficient of the exact convolution,
// at most min(len a, len b) * (n-1)^2, is below p_1 p_2 p_3 ~ 2^86.02;
// ntt_applicable checks this bound and the maximal transform length 2^23
// (within that length the bound in fact holds for every n < 2^32).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "../rings/modular.hpp"

namespace algebra {

namespace detail::ntt {

template<std::uint32_t P>
constexpr std::uint32_t mul(std::uint32_t a, std::uint32_t b) {
    return static_cast<std::uint32_t>(std::uint64_t(a) * b % P);
}

template<std::uint32_t P>
constexpr std::uint32_t power(std::uint32_t a, std::uint64_t e) {
    std::uint32_t r = 1;
    while (e > 0) {
        if (e & 1) r = mul<P>(r, a);
        a = mul<P>(a, a);
        e >>= 1;
    }
    return r;
}

// in-place iterative radix-2 transform; a.size() is a power of two
template<std::uint32_t P, std::uint32_t G>
void transform(std::vector<std::uint32_t>& a, bool inverse) {
    const std::size_t n = a.size();
    for (std::size_t i = 1, j = 0; i < n; ++i) {  // bit-reversal permutation
        std::size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    std::vector<std::uint32_t> w;
    for (std::size_t len = 2; len <= n; len <<= 1) {
        std::uint32_t wl = power<P>(G, (P - 1) / len);
        if (inverse) wl = power<P>(wl, P - 2);
        const std::size_t half = len / 2;
        w.resize(half);
        w[0] = 1;
        for (std::size_t k = 1; k < half; ++k) w[k] = mul<P>(w[k - 1], wl);
        for (std::size_t i = 0; i < n; i += len)
            for (std::size_t k = 0; k < half; ++k) {
                const std::uint32_t u = a[i + k];
                const std::uint32_t v = mul<P>(a[i + k + half], w[k]);
                a[i + k] = u + v >= P ? u + v - P : u + v;
                a[i + k + half] = u >= v ? u - v : u + P - v;
            }
    }
    if (inverse) {
        const std::uint32_t inv_n = power<P>(static_cast<std::uint32_t>(n % P), P - 2);
        for (auto& x : a) x = mul<P>(x, inv_n);
    }
}

template<std::uint32_t P, std::uint32_t G>
std::vector<std::uint32_t> convolve(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b,
                                    std::size_t length) {
    std::vector<std::uint32_t> fa(length, 0), fb(length, 0);
    for (std::size_t i = 0; i < a.size(); ++i) fa[i] = a[i] % P;
    for (std::size_t i = 0; i < b.size(); ++i) fb[i] = b[i] % P;
    transform<P, G>(fa, false);
    transform<P, G>(fb, false);
    for (std::size_t i = 0; i < length; ++i) fa[i] = mul<P>(fa[i], fb[i]);
    transform<P, G>(fa, true);
    return fa;
}

inline constexpr std::uint32_t p1 = 998244353;   // 119 * 2^23 + 1
inline constexpr std::uint32_t p2 = 167772161;   //   5 * 2^25 + 1
inline constexpr std::uint32_t p3 = 469762049;   //   7 * 2^26 + 1
inline constexpr std::uint32_t generator = 3;    // a primitive root of all three
inline constexpr std::size_t max_length = std::size_t(1) << 23;

} // namespace detail::ntt

template<std::uint64_t N>
bool ntt_applicable(std::size_t n, std::size_t m) {
    if (n == 0 || m == 0) return false;
    std::size_t length = 1;
    while (length < n + m - 1) length <<= 1;
    if (length > detail::ntt::max_length) return false;
    using u128 = unsigned __int128;
    const u128 bound = u128(std::min(n, m)) * u128(N - 1) * u128(N - 1);
    const u128 modulus = u128(detail::ntt::p1) * detail::ntt::p2 * detail::ntt::p3;
    return bound < modulus;
}

// precondition: ntt_applicable<N>(a.size(), b.size())
template<std::uint64_t N>
std::vector<Zmod<N>> mul_ntt(const std::vector<Zmod<N>>& a, const std::vector<Zmod<N>>& b) {
    using namespace detail::ntt;
    if (a.empty() || b.empty()) return {};
    const std::size_t result_size = a.size() + b.size() - 1;
    std::size_t length = 1;
    while (length < result_size) length <<= 1;
    std::vector<std::uint32_t> ra(a.size()), rb(b.size());
    for (std::size_t i = 0; i < a.size(); ++i) ra[i] = static_cast<std::uint32_t>(a[i].value());
    for (std::size_t i = 0; i < b.size(); ++i) rb[i] = static_cast<std::uint32_t>(b[i].value());
    const auto c1 = convolve<p1, generator>(ra, rb, length);
    const auto c2 = convolve<p2, generator>(ra, rb, length);
    const auto c3 = convolve<p3, generator>(ra, rb, length);

    // Garner: x = v1 + v2 p1 + v3 p1 p2 with 0 <= v_i < p_i
    constexpr std::uint32_t inv_p1_mod_p2 = power<p2>(p1 % p2, p2 - 2);
    constexpr std::uint32_t inv_p1p2_mod_p3 =
        power<p3>(static_cast<std::uint32_t>(std::uint64_t(p1) * p2 % p3), p3 - 2);
    constexpr std::uint64_t p1_mod_n = p1 % N;
    constexpr std::uint64_t p1p2_mod_n = std::uint64_t(p1) * p2 % N;
    constexpr std::uint64_t p1_mod_p3 = p1 % p3;

    std::vector<Zmod<N>> r(result_size);
    for (std::size_t i = 0; i < result_size; ++i) {
        const std::uint64_t v1 = c1[i];
        const std::uint64_t v2 = (c2[i] + p2 - v1 % p2) % p2 * inv_p1_mod_p2 % p2;
        std::uint64_t t = (c3[i] + p3 - v1 % p3) % p3;
        t = (t + p3 - v2 % p3 * p1_mod_p3 % p3) % p3;
        const std::uint64_t v3 = t * inv_p1p2_mod_p3 % p3;
        const std::uint64_t x = (v1 % N + v2 % N * p1_mod_n % N + v3 % N * p1p2_mod_n % N) % N;
        r[i] = Zmod<N>::from_raw(x);
    }
    return r;
}

} // namespace algebra
