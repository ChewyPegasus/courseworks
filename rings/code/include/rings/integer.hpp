#pragma once

#include <cstddef>
#include <cstdlib>
#include <iostream>

#include "../core/division_result.hpp"

class Integer {
public:
    constexpr Integer(long long value = 0) : value_(value) {}

    static constexpr Integer zero() { return Integer(0); }
    static constexpr Integer one() { return Integer(1); }

    constexpr long long value() const { return value_; }

    constexpr Integer operator+() const { return *this; }
    constexpr Integer operator-() const { return Integer(-value_); }

    constexpr Integer operator+(const Integer& other) const {
        return Integer(value_ + other.value_);
    }

    constexpr Integer operator-(const Integer& other) const {
        return Integer(value_ - other.value_);
    }

    constexpr Integer operator*(const Integer& other) const {
        return Integer(value_ * other.value_);
    }

    constexpr Integer& operator+=(const Integer& other) {
        value_ += other.value_;
        return *this;
    }

    constexpr Integer& operator-=(const Integer& other) {
        value_ -= other.value_;
        return *this;
    }

    constexpr Integer& operator*=(const Integer& other) {
        value_ *= other.value_;
        return *this;
    }

    constexpr bool operator==(const Integer& other) const {
        return value_ == other.value_;
    }

    constexpr bool operator!=(const Integer& other) const {
        return !(*this == other);
    }

private:
    long long value_;
};

inline constexpr std::size_t norm(const Integer& a) {
    return static_cast<std::size_t>(a.value() < 0 ? -a.value() : a.value());
}

inline constexpr DivisionResult<Integer> divide(const Integer& a, const Integer& b) {
    long long av = a.value();
    long long bv = b.value();

    long long q = av / bv;
    long long r = av % bv;

    if (r < 0) {
        if (bv > 0) {
            --q;
            r += bv;
        } else {
            ++q;
            r -= bv;
        }
    }

    return { Integer(q), Integer(r) };
}

inline std::ostream& operator<<(std::ostream& os, const Integer& x) {
    os << x.value();
    return os;
}