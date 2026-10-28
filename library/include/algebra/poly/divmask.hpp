#pragma once

// Divisibility masks (divmasks, as in Singular and msolve): a 64-bit
// signature of a monomial with the property
//
//     a | b  =>  mask(a) & ~mask(b) == 0,
//
// so a single AND-NOT refutes most divisibility tests before the exponents
// are compared. The layout is fixed and independent of the ring: variable i
// owns a group of bits, and the j-th bit of the group is set when the
// exponent of x_i reaches the j-th threshold. Thresholds are monotone, hence
// a_i <= b_i implies that every bit set for a is set for b. The first eight
// variables get six bits each (thresholds 1, 2, 3, 4, 6, 10), the next eight
// get two (thresholds 1, 3); further variables are not covered by the mask,
// which only makes the test more conservative, never wrong.

#include <cstddef>
#include <cstdint>

#include "monomial.hpp"

namespace algebra {

struct DivMask {
    std::uint64_t bits = 0;

    // the mask that lets no monomial pass (used for "no divisor here")
    static constexpr DivMask none() { return {~std::uint64_t(0)}; }
};

// false => the monomial of `a` does not divide the monomial of `m`
inline bool may_divide(DivMask a, DivMask m) { return (a.bits & ~m.bits) == 0; }

template<MonomialType M>
DivMask divmask(const M& m) {
    static constexpr exponent_t wide[6] = {1, 2, 3, 4, 6, 10};
    static constexpr exponent_t narrow[2] = {1, 3};
    std::uint64_t bits = 0;
    const std::size_t n = m.size() < 16 ? m.size() : 16;
    for (std::size_t i = 0; i < n; ++i) {
        const exponent_t e = m[i];
        if (e == 0) continue;
        if (i < 8) {
            for (std::size_t j = 0; j < 6 && e >= wide[j]; ++j) bits |= std::uint64_t(1) << (6 * i + j);
        } else {
            for (std::size_t j = 0; j < 2 && e >= narrow[j]; ++j) bits |= std::uint64_t(1) << (48 + 2 * (i - 8) + j);
        }
    }
    return {bits};
}

} // namespace algebra
