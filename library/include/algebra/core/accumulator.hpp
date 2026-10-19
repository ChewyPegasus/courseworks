#pragma once

// Accumulator<R>: fused computation of a sum of products  a_1 b_1 + ... + a_k b_k,
// the inner loop of polynomial multiplication (each coefficient of a product
// is such a sum). The generic version adds the products one by one. A
// coefficient ring may specialize it to delay normalization until the sum is
// complete: Zmod<N> keeps the exact sum in 64 bits plus a carry counter and
// reduces modulo N once (instead of once per product), Integer keeps small
// sums in a 128-bit machine integer.

#include "traits.hpp"

namespace algebra {

// RawArithmetic<R>: an optional customization for dense kernels (array
// multiplication). A ring declares a machine type raw_type in which exact sums
// of products of its elements can be accumulated without any normalization
// and without overflow checks, provided that fits(a, b) holds for the operand
// coefficients a, b (it bounds max|a_i| max|b_j| min(|a|, |b|)). lift maps an
// element to the operand type lift_type (one machine word), mul forms the
// widened product in raw_type, lower maps an exact sum back into R.
template<typename R>
struct RawArithmetic;  // not defined: no raw arithmetic

template<typename R>
concept HasRawArithmetic = requires { typename RawArithmetic<R>::raw_type; typename RawArithmetic<R>::lift_type; };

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
