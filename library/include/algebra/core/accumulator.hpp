#pragma once

// Accumulator<R>: fused computation of a sum of products  a_1 b_1 + ... + a_k b_k,
// the inner loop of polynomial multiplication (each coefficient of a product
// is such a sum). The generic version adds the products one by one. A
// coefficient ring may specialize it to delay normalization until the sum is
// complete: Zmod<N> keeps the exact sum in 64 bits plus a carry counter and
// reduces modulo N once (instead of once per product), Integer keeps small
// sums in a 128-bit machine integer.

#include <bit>
#include <cstdint>

#include "traits.hpp"

namespace algebra {

// RawArithmetic<R>: an optional customization for dense kernels (array
// multiplication). An element x with liftable(x) is represented by one
// machine word lift(x) of absolute value magnitude(lift(x)). Exact sums of
// products are accumulated without any normalization and without overflow
// checks in one of two machine types:
//   narrow_type (one word)  while every partial sum is below 2^narrow_bits,
//   wide_type   (two words) while every partial sum is below 2^wide_bits;
// mul_narrow / mul_wide form a product, lower maps an exact sum back into R.
// The kernel itself proves that the sums stay below the limit (from the
// magnitudes of the operands, see sum_bound) and picks the narrowest type,
// separately for every part of the product (as FLINT does for fmpz arrays).
template<typename R>
struct RawArithmetic;  // not defined: no raw arithmetic

template<typename R>
concept HasRawArithmetic = requires(const R& x, typename RawArithmetic<R>::lift_type a,
                                    typename RawArithmetic<R>::narrow_type s, typename RawArithmetic<R>::wide_type w) {
    { RawArithmetic<R>::liftable(x) } -> std::same_as<bool>;
    { RawArithmetic<R>::lift(x) } -> std::same_as<typename RawArithmetic<R>::lift_type>;
    { RawArithmetic<R>::magnitude(a) } -> std::same_as<std::uint64_t>;
    { RawArithmetic<R>::mul_narrow(a, a) } -> std::same_as<typename RawArithmetic<R>::narrow_type>;
    { RawArithmetic<R>::mul_wide(a, a) } -> std::same_as<typename RawArithmetic<R>::wide_type>;
    { RawArithmetic<R>::lower(s) } -> std::same_as<R>;
    { RawArithmetic<R>::lower(w) } -> std::same_as<R>;
    { RawArithmetic<R>::narrow_bits } -> std::convertible_to<unsigned>;
    { RawArithmetic<R>::wide_bits } -> std::convertible_to<unsigned>;
};

// Saturating unsigned 128-bit bounds for the sums of products (no 128-bit
// division: it is not available with the MSVC runtime).
namespace detail {

using bound_t = unsigned __int128;
inline constexpr bound_t bound_max = ~bound_t(0);

constexpr unsigned bit_width_u128(bound_t x) {
    const auto hi = static_cast<std::uint64_t>(x >> 64);
    return hi ? 64 + static_cast<unsigned>(std::bit_width(hi)) : static_cast<unsigned>(std::bit_width(static_cast<std::uint64_t>(x)));
}
constexpr bound_t sat_add(bound_t a, bound_t b) { return a + b < a ? bound_max : a + b; }
// bit_width(a) + bit_width(b) <= 128 implies a * b < 2^128
constexpr bound_t sat_mul(bound_t a, bound_t b) {
    if (a == 0 || b == 0) return 0;
    return bit_width_u128(a) + bit_width_u128(b) <= 128 ? a * b : bound_max;
}
// bound < 2^bits (a saturated bound never fits)
constexpr bool bound_fits(bound_t bound, unsigned bits) {
    return bits >= 128 ? bound != bound_max : bound < (bound_t(1) << bits);
}

} // namespace detail

template<typename R>
class Accumulator {
public:
    Accumulator() : sum_(algebra::zero<R>()) {}
    void reset() { sum_ = algebra::zero<R>(); }
    void add_mul(const R& a, const R& b) { sum_ += a * b; }
    void add(const R& a) { sum_ += a; }
    R value() const { return sum_; }

private:
    R sum_;
};

} // namespace algebra
