#pragma once

#include <iostream>
#include <numeric>
#include <stdexcept>

class Rational {
public:
    constexpr Rational(long long num = 0, long long den = 1)
        : num_(num), den_(den) {
        normalize();
    }

    static constexpr Rational zero() {
        return Rational(0, 1);
    }

    static constexpr Rational one() {
        return Rational(1, 1);
    }

    constexpr long long numerator() const {
        return num_;
    }

    constexpr long long denominator() const {
        return den_;
    }

    constexpr bool is_zero() const {
        return num_ == 0;
    }

    constexpr Rational operator+() const {
        return *this;
    }

    constexpr Rational operator-() const {
        return Rational(-num_, den_);
    }

    constexpr Rational operator+(const Rational& other) const {
        return Rational(
            num_ * other.den_ + other.num_ * den_,
            den_ * other.den_
        );
    }

    constexpr Rational operator-(const Rational& other) const {
        return *this + (-other);
    }

    constexpr Rational operator*(const Rational& other) const {
        return Rational(num_ * other.num_, den_ * other.den_);
    }

    constexpr Rational operator/(const Rational& other) const {
        if (other.num_ == 0) {
            throw std::runtime_error("Division by zero in Rational");
        }
        return Rational(num_ * other.den_, den_ * other.num_);
    }

    constexpr Rational& operator+=(const Rational& other) {
        *this = *this + other;
        return *this;
    }

    constexpr Rational& operator-=(const Rational& other) {
        *this = *this - other;
        return *this;
    }

    constexpr Rational& operator*=(const Rational& other) {
        *this = *this * other;
        return *this;
    }

    constexpr Rational& operator/=(const Rational& other) {
        *this = *this / other;
        return *this;
    }

    constexpr bool operator==(const Rational& other) const {
        return num_ == other.num_ && den_ == other.den_;
    }

    constexpr bool operator!=(const Rational& other) const {
        return !(*this == other);
    }

private:
    long long num_;
    long long den_;

    constexpr void normalize() {
        if (den_ == 0) {
            throw std::runtime_error("Zero denominator in Rational");
        }

        if (num_ == 0) {
            den_ = 1;
            return;
        }

        if (den_ < 0) {
            num_ = -num_;
            den_ = -den_;
        }

        long long g = std::gcd(num_ < 0 ? -num_ : num_, den_);
        num_ /= g;
        den_ /= g;
    }
};

inline std::ostream& operator<<(std::ostream& os, const Rational& r) {
    if (r.denominator() == 1) {
        os << r.numerator();
    } else {
        os << r.numerator() << "/" << r.denominator();
    }
    return os;
}