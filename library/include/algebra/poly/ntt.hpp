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

// Roots of unity for all stages up to the largest length used so far, with
// Shoup's precomputed quotients: roots[h + k] = w_{2h}^k for k < h, where w_L is
// a primitive L-th root of unity; quot[i] = floor(roots[i] * 2^32 / P).
// Built once per prime and grown on demand (per thread).
template<std::uint32_t P, std::uint32_t G>
struct RootTable {
    std::vector<std::uint32_t> roots{0, 1}, quot{0, 0}, iroots{0, 1}, iquot{0, 0};

    static std::uint32_t shoup_quotient(std::uint32_t w) {
        return static_cast<std::uint32_t>((std::uint64_t(w) << 32) / P);
    }

    void ensure(std::size_t length) {
        std::size_t have = roots.size();  // stages up to `have` are present
        if (have >= length) return;
        roots.resize(length);
        quot.resize(length);
        iroots.resize(length);
        iquot.resize(length);
        for (std::size_t h = have; h < length; h <<= 1) {
            const std::uint32_t w = power<P>(G, (P - 1) / (2 * h));
            const std::uint32_t iw = power<P>(w, P - 2);
            roots[h] = 1;
            iroots[h] = 1;
            for (std::size_t k = 1; k < h; ++k) {
                roots[h + k] = mul<P>(roots[h + k - 1], w);
                iroots[h + k] = mul<P>(iroots[h + k - 1], iw);
            }
            for (std::size_t k = 0; k < h; ++k) {
                quot[h + k] = shoup_quotient(roots[h + k]);
                iquot[h + k] = shoup_quotient(iroots[h + k]);
            }
        }
    }

    static RootTable& get() {
        thread_local RootTable table;
        return table;
    }
};

// a * w mod P with Shoup's precomputed quotient wq = floor(w 2^32 / P): one
// high multiplication instead of a division; valid for a < 2^32, P < 2^31.
template<std::uint32_t P>
inline std::uint32_t mul_shoup(std::uint32_t a, std::uint32_t w, std::uint32_t wq) {
    const std::uint32_t q = static_cast<std::uint32_t>((std::uint64_t(a) * wq) >> 32);
    std::uint32_t r = a * w - q * P;  // in [0, 2P), computed modulo 2^32
    return r >= P ? r - P : r;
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
    auto& table = RootTable<P, G>::get();
    table.ensure(n);
    const std::uint32_t* w = inverse ? table.iroots.data() : table.roots.data();
    const std::uint32_t* wq = inverse ? table.iquot.data() : table.quot.data();
    for (std::size_t half = 1; half < n; half <<= 1) {
        for (std::size_t i = 0; i < n; i += 2 * half)
            for (std::size_t k = 0; k < half; ++k) {
                const std::uint32_t u = a[i + k];
                const std::uint32_t v = mul_shoup<P>(a[i + k + half], w[half + k], wq[half + k]);
                a[i + k] = u + v >= P ? u + v - P : u + v;
                a[i + k + half] = u >= v ? u - v : u + P - v;
            }
    }
    if (inverse) {
        const std::uint32_t inv_n = power<P>(static_cast<std::uint32_t>(n % P), P - 2);
        const std::uint32_t inv_q = RootTable<P, G>::shoup_quotient(inv_n);
        for (auto& x : a) x = mul_shoup<P>(x, inv_n, inv_q);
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
    // as few primes as the bound min(|a|, |b|) (N-1)^2 on the exact coefficients allows
    using u128 = unsigned __int128;
    const u128 bound = u128(std::min(a.size(), b.size())) * u128(N - 1) * u128(N - 1);
    std::vector<Zmod<N>> r(result_size);
    const auto c1 = convolve<p1, generator>(ra, rb, length);
    if (bound < p1) {
        for (std::size_t i = 0; i < result_size; ++i) r[i] = Zmod<N>::from_raw(c1[i] % N);
        return r;
    }
    const auto c2 = convolve<p2, generator>(ra, rb, length);
    // Garner: x = v1 + v2 p1 (+ v3 p1 p2) with 0 <= v_i < p_i
    constexpr std::uint32_t inv_p1_mod_p2 = power<p2>(p1 % p2, p2 - 2);
    constexpr std::uint64_t p1_mod_n = p1 % N;
    if (bound < u128(p1) * p2) {
        for (std::size_t i = 0; i < result_size; ++i) {
            const std::uint64_t v1 = c1[i];
            const std::uint64_t v2 = (c2[i] + p2 - v1 % p2) % p2 * inv_p1_mod_p2 % p2;
            r[i] = Zmod<N>::from_raw((v1 % N + v2 % N * p1_mod_n % N) % N);
        }
        return r;
    }
    const auto c3 = convolve<p3, generator>(ra, rb, length);
    constexpr std::uint32_t inv_p1p2_mod_p3 =
        power<p3>(static_cast<std::uint32_t>(std::uint64_t(p1) * p2 % p3), p3 - 2);
    constexpr std::uint64_t p1p2_mod_n = std::uint64_t(p1) * p2 % N;
    constexpr std::uint64_t p1_mod_p3 = p1 % p3;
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
