#pragma once

// Algebraic traits: the single customization point of the library.
//
// Following the approach of the STL iterator categories and the Boost Graph
// Library, the mathematical properties of a type are described by a category
// tag, and the operations that are not expressible through ordinary C++
// operators (zero, one, division with remainder, ...) are reached through
// algebra_traits<T>. A class can describe itself (rings-style API: static
// zero()/one(), alias algebra_category, member divmod), while third-party
// types (built-in integers, Boost.Multiprecision numbers) get a specialization.

#include <concepts>
#include <cstdint>
#include <type_traits>

#include "results.hpp"

namespace algebra {

// ---- Category tags --------------------------------------------------------

struct ring_tag {};
struct commutative_ring_tag : ring_tag {};
struct integral_domain_tag : commutative_ring_tag {};
struct gcd_domain_tag : integral_domain_tag {};
struct euclidean_domain_tag : gcd_domain_tag {};
struct field_tag : euclidean_domain_tag {};

// Primary template: a type is not algebraic unless described otherwise.
template<typename T>
struct algebra_traits {};

namespace detail {

template<typename T>
concept self_described = requires {
    typename T::algebra_category;
    { T::zero() } -> std::convertible_to<T>;
    { T::one() } -> std::convertible_to<T>;
};

template<typename T>
consteval std::uint64_t member_characteristic() {
    if constexpr (requires { T::characteristic; }) {
        return static_cast<std::uint64_t>(T::characteristic);
    } else {
        return 0;
    }
}

} // namespace detail

// Default traits for classes of the library that describe themselves.
template<detail::self_described T>
struct algebra_traits<T> {
    using category = typename T::algebra_category;
    static constexpr std::uint64_t characteristic = detail::member_characteristic<T>();

    static constexpr T zero() { return T::zero(); }
    static constexpr T one() { return T::one(); }

    static constexpr bool is_zero(const T& a)
        requires requires { { a.is_zero() } -> std::convertible_to<bool>; }
    {
        return a.is_zero();
    }

    static constexpr DivisionResult<T> divmod(const T& a, const T& b)
        requires requires { { a.divmod(b) } -> std::convertible_to<DivisionResult<T>>; }
    {
        return a.divmod(b);
    }

    static constexpr auto norm(const T& a)
        requires requires { a.euclidean_norm(); }
    {
        return a.euclidean_norm();
    }

    static constexpr T gcd(const T& a, const T& b)
        requires requires { { T::gcd(a, b) } -> std::convertible_to<T>; }
    {
        return T::gcd(a, b);
    }

    static constexpr T unit_part(const T& a)
        requires requires { { a.unit_part() } -> std::convertible_to<T>; }
    {
        return a.unit_part();
    }

    static constexpr T exact_div(const T& a, const T& b)
        requires requires { { a.exact_div(b) } -> std::convertible_to<T>; }
    {
        return a.exact_div(b);
    }

    static constexpr bool is_negative(const T& a)
        requires requires { { a.is_negative() } -> std::convertible_to<bool>; }
    {
        return a.is_negative();
    }
};

// Built-in integers model Z (without overflow control; kept for small examples
// and for compatibility with the earlier projects).
template<std::signed_integral T>
struct algebra_traits<T> {
    using category = euclidean_domain_tag;
    static constexpr std::uint64_t characteristic = 0;

    static constexpr T zero() { return T(0); }
    static constexpr T one() { return T(1); }
    static constexpr bool is_zero(T a) { return a == 0; }

    static constexpr DivisionResult<T> divmod(T a, T b) {
        T q = a / b;
        T r = a % b;
        if (r < 0) {
            if (b > 0) { --q; r += b; } else { ++q; r -= b; }
        }
        return {q, r};
    }

    static constexpr T norm(T a) { return a < 0 ? -a : a; }
    static constexpr T unit_part(T a) { return a < 0 ? T(-1) : T(1); }
    static constexpr T exact_div(T a, T b) { return a / b; }
    static constexpr bool is_negative(T a) { return a < 0; }
};

template<typename T>
using category_t = typename algebra_traits<T>::category;

// ---- Uniform access functions -------------------------------------------

template<typename T>
constexpr T zero() { return algebra_traits<T>::zero(); }

template<typename T>
constexpr T one() { return algebra_traits<T>::one(); }

template<typename T>
inline constexpr std::uint64_t characteristic_v = algebra_traits<T>::characteristic;

template<typename T>
constexpr bool is_zero(const T& a) {
    if constexpr (requires { algebra_traits<T>::is_zero(a); }) {
        return algebra_traits<T>::is_zero(a);
    } else {
        return a == algebra_traits<T>::zero();
    }
}

template<typename T>
constexpr bool is_one(const T& a) {
    return a == algebra_traits<T>::one();
}

// Sign of an element of an ordered ring; false for unordered rings.
template<typename T>
constexpr bool is_negative(const T& a) {
    if constexpr (requires { algebra_traits<T>::is_negative(a); }) {
        return algebra_traits<T>::is_negative(a);
    } else {
        return false;
    }
}

// The image of an integer n under the canonical homomorphism Z -> T.
template<typename T>
constexpr T from_int(long long n) {
    if constexpr (std::constructible_from<T, long long>) {
        return T(n);
    } else {
        // double-and-add: works in any ring with unity
        T result = zero<T>();
        T base = one<T>();
        bool negative = n < 0;
        unsigned long long m = negative ? 0ULL - static_cast<unsigned long long>(n)
                                        : static_cast<unsigned long long>(n);
        while (m > 0) {
            if (m & 1ULL) result += base;
            base += base;
            m >>= 1;
        }
        return negative ? -result : result;
    }
}

} // namespace algebra
