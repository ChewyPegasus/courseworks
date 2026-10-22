#pragma once

// Multiplication of univariate polynomials over Z_n (n < 2^32) by the number
// theoretic transform (NTT), O(L log L) for L = 2^ceil(log2(n + m - 1)).
//
// The NTT needs 2^k-th roots of unity, which Z_n generally does not have, so
// the exact integer convolution of the representatives 0..n-1 is computed
// modulo NTT-friendly primes p = c 2^k + 1 and reconstructed modulo n. Every
// coefficient of the exact convolution is at most min(len a, len b) (n-1)^2.
// The primes are just below 2^62, so for GF(p) with p ~ 2^20 one prime
// suffices up to length 2^22 (three transforms per product), and two primes
// (Garner's reconstruction, no big integers) cover every n < 2^32;
// ntt_applicable checks the bound and the maximal transform length.
//
// Arithmetic modulo the 62-bit primes is Montgomery's (R = 2^64): a product
// costs three machine multiplications and no division (a 128-bit division
// is not even available with the MSVC runtime). The data stay in the
// ordinary representation, only the twiddle factors are in Montgomery form:
// REDC(x * wR) = x w.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "../rings/modular.hpp"

namespace algebra {

namespace detail::ntt {

using u64 = std::uint64_t;
using u128 = unsigned __int128;

// Montgomery arithmetic modulo an odd P < 2^62 with R = 2^64. "Lazy" results
// are representatives in [0, 2P); with 4P < 2^64 sums of two of them and
// differences shifted by 2P still fit into a word.
template<u64 P>
struct Mont {
    static_assert(P % 2 == 1 && P < (u64(1) << 62));
    static consteval u64 neg_inverse() {  // -P^{-1} mod 2^64 by Newton's iteration
        u64 x = P;                          // correct to 3 bits, each step doubles
        for (int i = 0; i < 5; ++i) x *= 2 - P * x;
        return u64(0) - x;
    }
    static constexpr u64 pinv = neg_inverse();
    static constexpr u64 r1 = static_cast<u64>((u128(1) << 64) % P);   // R mod P
    static constexpr u64 r2 = static_cast<u64>(u128(r1) * r1 % P);    // R^2 mod P

    // t R^{-1} mod P in [0, 2P), for t < 2^64 P
    static constexpr u64 redc(u128 t) {
        const u64 m = static_cast<u64>(t) * pinv;
        return static_cast<u64>((t + u128(m) * P) >> 64);
    }
    static constexpr u64 mul_lazy(u64 a, u64 b) { return redc(u128(a) * b); }  // a b R^{-1}; a < 4P, b < P
    static constexpr u64 reduce(u64 a) { return a >= P ? a - P : a; }           // [0, 2P) -> [0, P)
    static constexpr u64 mul(u64 a, u64 b) { return reduce(mul_lazy(a, b)); }
    static constexpr u64 to_mont(u64 a) { return mul(a, r2); }                   // a R mod P
    static constexpr u64 pow_mont(u64 a_mont, u64 e) {                           // in Montgomery form
        u64 r = r1;
        while (e > 0) {
            if (e & 1) r = mul(r, a_mont);
            a_mont = mul(a_mont, a_mont);
            e >>= 1;
        }
        return r;
    }
};

// Roots of unity for all stages up to the largest length used so far, in
// Montgomery form: roots[h + k] = w_{2h}^k R for k < h, where w_L is a
// primitive L-th root of unity; iroots for the inverse transform. Built once
// per prime and grown on demand (per thread).
template<u64 P, u64 G>
struct RootTable {
    using M = Mont<P>;
    std::vector<u64> roots{0, M::r1}, iroots{0, M::r1};

    void ensure(std::size_t length) {
        const std::size_t have = roots.size();  // stages up to `have` are present
        if (have >= length) return;
        roots.resize(length);
        iroots.resize(length);
        for (std::size_t h = have; h < length; h <<= 1) {
            const u64 w = M::pow_mont(M::to_mont(G), (P - 1) / (2 * h));
            const u64 iw = M::pow_mont(w, P - 2);
            roots[h] = iroots[h] = M::r1;
            for (std::size_t k = 1; k < h; ++k) {
                roots[h + k] = M::mul(roots[h + k - 1], w);
                iroots[h + k] = M::mul(iroots[h + k - 1], iw);
            }
        }
    }

    static RootTable& get() {
        thread_local RootTable table;
        return table;
    }
};

// Transforms without the bit-reversal permutation (as in FLINT and in most
// fast NTT codes): the forward transform is decimation in frequency
// (Gentleman-Sande), natural order in, bit-reversed order out; the inverse is
// decimation in time (Cooley-Tukey), bit-reversed order in, natural order
// out. The pointwise product does not care about the order, so the
// permutation is never needed. Reductions are lazy (Harvey, 2014): the values
// stay in [0, 2P) or [0, 4P), and a butterfly costs one Montgomery
// multiplication and a few additions and conditional subtractions.

// in: [0, 2P), out: [0, 2P) in bit-reversed order
template<u64 P, u64 G>
void forward(u64* a, std::size_t n) {
    using M = Mont<P>;
    auto& table = RootTable<P, G>::get();
    table.ensure(n);
    constexpr u64 two_p = 2 * P;
    for (std::size_t half = n >> 1; half >= 1; half >>= 1) {
        const u64* w = table.roots.data() + half;
        for (std::size_t i = 0; i < n; i += 2 * half) {
            u64* x = a + i;
            u64* y = a + i + half;
            for (std::size_t k = 0; k < half; ++k) {
                const u64 u = x[k], v = y[k];
                const u64 s = u + v;
                x[k] = s >= two_p ? s - two_p : s;
                y[k] = M::mul_lazy(u - v + two_p, w[k]);
            }
        }
    }
}

// in: [0, 2P) in bit-reversed order; out: L * (inverse transform) in [0, 4P),
// natural order (the factor 1/L is applied by the caller)
template<u64 P, u64 G>
void inverse(u64* a, std::size_t n) {
    using M = Mont<P>;
    auto& table = RootTable<P, G>::get();
    table.ensure(n);
    constexpr u64 two_p = 2 * P;
    for (std::size_t half = 1; half < n; half <<= 1) {
        const u64* w = table.iroots.data() + half;
        for (std::size_t i = 0; i < n; i += 2 * half) {
            u64* x = a + i;
            u64* y = a + i + half;
            for (std::size_t k = 0; k < half; ++k) {
                u64 u = x[k];
                u = u >= two_p ? u - two_p : u;          // [0, 2P)
                const u64 t = M::mul_lazy(y[k], w[k]);   // [0, 2P)
                x[k] = u + t;                            // [0, 4P)
                y[k] = u - t + two_p;                    // (0, 4P)
            }
        }
    }
}

// Exact convolution modulo P of a and b (values < 2^32 < P) through a cyclic
// convolution of length `length` (a power of two), written to
// out[0..result_size); `square` means b is a, then one forward transform is
// saved. The work buffers are per thread and reused between calls.
template<u64 P, u64 G>
void convolve(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b, bool square,
              std::size_t length, std::size_t result_size, std::vector<u64>& out) {
    using M = Mont<P>;
    thread_local std::vector<u64> fa, fb;
    fa.assign(length, 0);
    std::copy(a.begin(), a.end(), fa.begin());
    forward<P, G>(fa.data(), length);
    if (!square) {
        fb.assign(length, 0);
        std::copy(b.begin(), b.end(), fb.begin());
        forward<P, G>(fb.data(), length);
    }
    const u64* sb = square ? fa.data() : fb.data();
    for (std::size_t i = 0; i < length; ++i) fa[i] = M::mul_lazy(fa[i], sb[i]);  // A B R^{-1}, [0, 2P)
    inverse<P, G>(fa.data(), length);
    // the factors R^{-1} (pointwise product) and L (inverse transform) are
    // removed by one multiplication by R^2 / L: REDC(x R^2 / L) = x R / L
    const u64 inv_len = M::pow_mont(M::to_mont(length % P), P - 2);   // L^{-1} R
    const u64 scale = M::to_mont(inv_len);                              // L^{-1} R^2
    out.resize(result_size);
    for (std::size_t i = 0; i < result_size; ++i) out[i] = M::mul(fa[i], scale);
}

inline constexpr u64 p1 = 4611615649683210241ULL;   // 65535 * 2^46 + 1, primitive root 11
inline constexpr u64 g1 = 11;
inline constexpr u64 p2 = 4601552919265804289ULL;   //  4087 * 2^50 + 1, primitive root 3
inline constexpr u64 g2 = 3;
inline constexpr std::size_t max_length = std::size_t(1) << 27;

} // namespace detail::ntt

template<std::uint64_t N>
bool ntt_applicable(std::size_t n, std::size_t m) {
    if (n == 0 || m == 0) return false;
    std::size_t length = 1;
    while (length < n + m - 1) length <<= 1;
    if (length > detail::ntt::max_length) return false;
    using u128 = unsigned __int128;
    const u128 bound = u128(std::min(n, m)) * u128(N - 1) * u128(N - 1);
    return bound < u128(detail::ntt::p1) * detail::ntt::p2;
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
    const bool square = &a == &b;
    // one prime if the bound min(|a|, |b|) (N-1)^2 on the exact coefficients allows
    const u128 bound = u128(std::min(a.size(), b.size())) * u128(N - 1) * u128(N - 1);
    std::vector<Zmod<N>> r(result_size);
    thread_local std::vector<u64> c1, c2;
    convolve<p1, g1>(ra, rb, square, length, result_size, c1);
    if (bound < p1) {
        for (std::size_t i = 0; i < result_size; ++i) r[i] = Zmod<N>::from_raw(c1[i] % N);
        return r;
    }
    convolve<p2, g2>(ra, rb, square, length, result_size, c2);
    // Garner: x = v1 + v2 p1 with v1 = x mod p1 and v2 = (x - v1) / p1 mod p2
    using M2 = Mont<p2>;
    constexpr u64 inv_p1 = M2::pow_mont(M2::to_mont(p1 % p2), p2 - 2);  // p1^{-1} R (Montgomery form)
    constexpr u64 p1_mod_n = p1 % N;
    for (std::size_t i = 0; i < result_size; ++i) {
        const u64 v1 = c1[i];
        const u64 v1_mod_p2 = v1 >= p2 ? v1 - p2 : v1;   // p1 < 2 p2
        const u64 d = c2[i] >= v1_mod_p2 ? c2[i] - v1_mod_p2 : c2[i] + p2 - v1_mod_p2;
        const u64 v2 = M2::mul(d, inv_p1);              // d p1^{-1} mod p2
        r[i] = Zmod<N>::from_raw((v1 % N + v2 % N * p1_mod_n) % N);
    }
    return r;
}

} // namespace algebra
