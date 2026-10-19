#pragma once

#include "../concepts/euclidean_concepts.hpp"
#include "../core/division_result.hpp"

template<EuclideanRing T>
ExtendedGCDResult<T> extended_gcd(T a, T b) {
    T x0 = T::one();
    T y0 = T::zero();
    T x1 = T::zero();
    T y1 = T::one();

    while (b != T::zero()) {
        auto div = divide(a, b);
        T q = div.quotient;
        T r = div.remainder;

        T nx = x0 - q * x1;
        T ny = y0 - q * y1;

        a = b;
        b = r;
        x0 = x1;
        x1 = nx;
        y0 = y1;
        y1 = ny;
    }

    return { a, x0, y0 };
}