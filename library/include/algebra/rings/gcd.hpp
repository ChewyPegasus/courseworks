#pragma once

// Generic Euclidean algorithm (from the previous project), generalized to the
// traits-based interface: one implementation serves Z, F[x], GF(p)[x], and any
// other Euclidean domain, including types defined outside the library.

#include <utility>

#include "../core/concepts.hpp"
#include "../core/results.hpp"
#include "../core/traits.hpp"

namespace algebra {

template<EuclideanDomain T>
DivisionResult<T> divmod(const T& a, const T& b) {
    return algebra_traits<T>::divmod(a, b);
}

// Unit u with a = u * normal(a); the normal form makes gcd unique
// (non-negative integers, monic polynomials over a field).
template<IntegralDomain T>
T unit_part(const T& a) {
    if constexpr (requires { algebra_traits<T>::unit_part(a); }) {
        return algebra_traits<T>::unit_part(a);
    } else {
        return one<T>();
    }
}

// Exact division a / b, precondition: b divides a.
template<IntegralDomain T>
T exact_div(const T& a, const T& b) {
    if constexpr (requires { algebra_traits<T>::exact_div(a, b); }) {
        return algebra_traits<T>::exact_div(a, b);
    } else if constexpr (EuclideanDomain<T>) {
        return algebra_traits<T>::divmod(a, b).quotient;
    } else {
        static_assert(EuclideanDomain<T>, "exact division is not available for this type");
    }
}

template<IntegralDomain T>
T normal_part(const T& a) {
    if (is_zero(a)) return a;
    return exact_div(a, unit_part(a));
}

template<EuclideanDomain T>
T euclid_gcd(T a, T b) {
    while (!is_zero(b)) {
        T r = algebra_traits<T>::divmod(a, b).remainder;
        a = std::move(b);
        b = std::move(r);
    }
    return normal_part(a);
}

template<GCDDomain T>
T gcd(const T& a, const T& b) {
    if constexpr (requires { algebra_traits<T>::gcd(a, b); }) {
        return algebra_traits<T>::gcd(a, b);
    } else {
        return euclid_gcd(a, b);
    }
}

template<GCDDomain T>
T lcm(const T& a, const T& b) {
    if (is_zero(a) || is_zero(b)) return zero<T>();
    return normal_part(exact_div(a, gcd(a, b)) * b);
}

// Extended Euclidean algorithm: gcd = x*a + y*b with gcd in normal form.
template<EuclideanDomain T>
ExtendedGcdResult<T> extended_gcd(T a, T b) {
    T x0 = one<T>(), y0 = zero<T>();
    T x1 = zero<T>(), y1 = one<T>();
    while (!is_zero(b)) {
        auto [q, r] = algebra_traits<T>::divmod(a, b);
        T nx = x0 - q * x1;
        T ny = y0 - q * y1;
        a = std::move(b); b = std::move(r);
        x0 = std::move(x1); x1 = std::move(nx);
        y0 = std::move(y1); y1 = std::move(ny);
    }
    if (is_zero(a)) return {a, x0, y0};
    T u = unit_part(a);
    return {exact_div(a, u), exact_div(x0, u), exact_div(y0, u)};
}

// Fast exponentiation in a monoid written multiplicatively (any ring).
template<Ring T>
T power(T base, unsigned long long e) {
    T result = one<T>();
    while (e > 0) {
        if (e & 1ULL) result *= base;
        e >>= 1;
        if (e > 0) base *= base;
    }
    return result;
}

} // namespace algebra
