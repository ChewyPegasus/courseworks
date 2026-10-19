#pragma once

#include "../concepts/euclidean_concepts.hpp"

template<EuclideanRing T>
T gcd(T a, T b) {
    while (b != T::zero()) {
        auto div = divide(a, b);
        a = b;
        b = div.remainder;
    }
    return a;
}