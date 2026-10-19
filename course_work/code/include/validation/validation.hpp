#pragma once

#include <vector>

template<typename T>
bool check_reconstruction(const T& a, const T& b) {
    if (b == T::zero()) {
        return false;
    }

    auto div = divide(a, b);
    return a == b * div.quotient + div.remainder;
}

template<typename T>
bool check_remainder_norm(const T& a, const T& b) {
    if (b == T::zero()) {
        return false;
    }

    auto div = divide(a, b);
    return div.remainder == T::zero() || norm(div.remainder) < norm(b);
}

template<typename T>
bool check_division_properties(const std::vector<T>& values) {
    for (const auto& a : values) {
        for (const auto& b : values) {
            if (b == T::zero()) {
                continue;
            }
            if (!check_reconstruction(a, b)) {
                return false;
            }
            if (!check_remainder_norm(a, b)) {
                return false;
            }
        }
    }
    return true;
}