#pragma once

// Residue rings Z_n and finite prime fields GF(p).
//
// Zmod<N> is a field exactly when N is prime; the category is computed at
// compile time by a consteval primality test, so Field<Zmod<6>> is false and
// Field<Zmod<7>> is true. GFp<P> is an alias that additionally refuses
// composite P (as GFp<P> in the previous project).

#include <algorithm>
#include <array>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "../core/accumulator.hpp"
#include "../core/concepts.hpp"
#include "../core/traits.hpp"

namespace algebra {

consteval bool is_prime_constant(std::uint64_t n) {
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    for (std::uint64_t d = 3; d * d <= n; d += 2) {
        if (n % d == 0) return false;
    }
    return true;
}

template<std::uint64_t N>
    requires (N >= 2 && N < (1ULL << 32))
class Zmod {
public:
    using algebra_category = std::conditional_t<is_prime_constant(N), field_tag, commutative_ring_tag>;
    static constexpr std::uint64_t characteristic = N;
    static constexpr std::uint64_t modulus = N;
    static constexpr bool is_field = is_prime_constant(N);
    static constexpr std::uint64_t current_modulus() { return N; }   // as ModP (prime_field.hpp)

    constexpr Zmod() = default;
    constexpr Zmod(long long value) : value_(reduce(value)) {}

    static constexpr Zmod zero() { return Zmod(); }
    static constexpr Zmod one() { return Zmod(1); }
    static constexpr Zmod from_raw(std::uint64_t v) { Zmod r; r.value_ = static_cast<std::uint32_t>(v); return r; }

    constexpr std::uint64_t value() const { return value_; }
    constexpr bool is_zero() const { return value_ == 0; }

    constexpr Zmod operator+() const { return *this; }
    constexpr Zmod operator-() const { return from_raw(value_ == 0 ? 0 : N - value_); }

    constexpr Zmod& operator+=(const Zmod& o) {
        std::uint64_t s = std::uint64_t(value_) + o.value_;
        value_ = static_cast<std::uint32_t>(s >= N ? s - N : s);
        return *this;
    }
    constexpr Zmod& operator-=(const Zmod& o) {
        value_ = static_cast<std::uint32_t>(value_ >= o.value_ ? value_ - o.value_ : value_ + N - o.value_);
        return *this;
    }
    constexpr Zmod& operator*=(const Zmod& o) {
        value_ = static_cast<std::uint32_t>(std::uint64_t(value_) * o.value_ % N);
        return *this;
    }
    constexpr Zmod& operator/=(const Zmod& o) requires is_field { return *this *= o.inverse(); }

    friend constexpr Zmod operator+(Zmod a, const Zmod& b) { return a += b; }
    friend constexpr Zmod operator-(Zmod a, const Zmod& b) { return a -= b; }
    friend constexpr Zmod operator*(Zmod a, const Zmod& b) { return a *= b; }
    friend constexpr Zmod operator/(Zmod a, const Zmod& b) requires is_field { return a /= b; }

    constexpr bool operator==(const Zmod&) const = default;

    constexpr Zmod pow(std::uint64_t e) const {
        Zmod base = *this, result = one();
        while (e > 0) {
            if (e & 1) result *= base;
            base *= base;
            e >>= 1;
        }
        return result;
    }

    constexpr bool is_unit() const { return gcd_u64(value_, N) == 1; }

    // Inverse by the extended Euclidean algorithm (works for every unit of Z_n).
    constexpr Zmod inverse() const {
        long long r0 = static_cast<long long>(N), r1 = value_;
        long long t0 = 0, t1 = 1;
        while (r1 != 0) {
            long long q = r0 / r1;
            long long r2 = r0 - q * r1; r0 = r1; r1 = r2;
            long long t2 = t0 - q * t1; t0 = t1; t1 = t2;
        }
        if (r0 != 1) throw std::domain_error("element of Z_n is not invertible");
        return Zmod(t0);
    }

    // Field structure: every non-zero element is a unit, divmod is exact.
    constexpr DivisionResult<Zmod> divmod(const Zmod& b) const requires is_field {
        return {*this / b, zero()};
    }
    constexpr int euclidean_norm() const requires is_field { return is_zero() ? 0 : 1; }
    constexpr Zmod unit_part() const requires is_field { return is_zero() ? one() : *this; }
    constexpr Zmod exact_div(const Zmod& b) const requires is_field { return *this / b; }

    static std::vector<Zmod> elements() {
        std::vector<Zmod> all;
        all.reserve(N);
        for (std::uint64_t i = 0; i < N; ++i) all.push_back(from_raw(i));
        return all;
    }

    std::string to_string() const { return std::to_string(value_); }

private:
    std::uint32_t value_ = 0;

    static constexpr std::uint32_t reduce(long long v) {
        long long r = v % static_cast<long long>(N);
        if (r < 0) r += static_cast<long long>(N);
        return static_cast<std::uint32_t>(r);
    }

    static constexpr std::uint64_t gcd_u64(std::uint64_t a, std::uint64_t b) {
        while (b != 0) { std::uint64_t t = a % b; a = b; b = t; }
        return a;
    }
};

template<std::uint64_t P>
    requires (is_prime_constant(P))
using GFp = Zmod<P>;

namespace detail {
template<typename T>
inline constexpr bool is_zmod = false;
template<std::uint64_t N>
inline constexpr bool is_zmod<Zmod<N>> = true;
} // namespace detail

// Raw arithmetic for dense kernels: exact sums of products of representatives
// 0..N-1 (N < 2^32, products below 2^64) in uint64 or in unsigned 128 bits.
template<std::uint64_t N>
struct RawArithmetic<Zmod<N>> {
    using lift_type = std::uint32_t;
    using narrow_type = std::uint64_t;
    using wide_type = unsigned __int128;
    static constexpr unsigned narrow_bits = 64;
    static constexpr unsigned wide_bits = 128;

    static bool liftable(const Zmod<N>&) { return true; }
    static lift_type lift(const Zmod<N>& x) { return static_cast<lift_type>(x.value()); }
    static std::uint64_t magnitude(lift_type a) { return a; }
    static narrow_type mul_narrow(lift_type a, lift_type b) { return static_cast<narrow_type>(a) * b; }
    static wide_type mul_wide(lift_type a, lift_type b) { return static_cast<narrow_type>(a) * b; }
    static Zmod<N> lower(narrow_type s) { return Zmod<N>::from_raw(s % N); }
    // s = hi 2^64 + lo; (hi mod N)(2^64 mod N) < N^2 < 2^64, no 128-bit division
    static Zmod<N> lower(wide_type s) {
        constexpr std::uint64_t two64 = (~std::uint64_t(0) % N + 1) % N;
        const auto hi = static_cast<std::uint64_t>(s >> 64), lo = static_cast<std::uint64_t>(s);
        return Zmod<N>::from_raw(((hi % N) * two64 % N + lo % N) % N);
    }
};

// Delayed reduction: products of residues are below N^2 < 2^64, so the exact
// sum is kept as lo + 2^64 * carries and reduced modulo N only once.
template<std::uint64_t N>
class Accumulator<Zmod<N>> {
public:
    void reset() { lo_ = 0; carries_ = 0; }
    void add_mul(const Zmod<N>& a, const Zmod<N>& b) { add_raw(a.value() * b.value()); }
    void add(const Zmod<N>& a) { add_raw(a.value()); }
    Zmod<N> value() const {
        // no carry (always for short sums, e.g. one product per monomial in
        // sparse multiplication): a single reduction
        if (carries_ == 0) return Zmod<N>::from_raw(lo_ % N);
        // 2^64 mod N; (carries mod N) * (2^64 mod N) < N^2 < 2^64
        constexpr std::uint64_t two64 = (~std::uint64_t(0) % N + 1) % N;
        return Zmod<N>::from_raw(((carries_ % N) * two64 % N + lo_ % N) % N);
    }

private:
    std::uint64_t lo_ = 0;
    std::uint64_t carries_ = 0;

    void add_raw(std::uint64_t p) {
        lo_ += p;
        carries_ += (lo_ < p);
    }
};

static_assert(Field<GFp<7>>);
static_assert(CommutativeRing<Zmod<6>> && !IntegralDomain<Zmod<6>>);

} // namespace algebra
