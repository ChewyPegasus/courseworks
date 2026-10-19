#pragma once

#include "core/factorization_result.hpp"

template<typename T>
bool product_matches(const FactorizationResult<T>& f, const T& expected) {
    if (f.factors.empty()) {
        return false;
    }

    T prod = T::one();
    for (const auto& x : f.factors) {
        prod = prod * x;
    }
    return prod == expected;
}