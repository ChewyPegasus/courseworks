#pragma once

#include <cstddef>
#include <iostream>
#include <stdexcept>

template<std::size_t P>
consteval bool is_prime() {
    if (P < 2) return false;
    if (P == 2) return true;
    if (P % 2 == 0) return false;

    for (std::size_t i = 3; i * i <= P; i += 2) {
        if (P % i == 0) {
            return false;
        }
    }
    return true;
}

template<std::size_t P>
requires(is_prime<P>())
class GFp {
public:
    constexpr GFp(long long value = 0)
        : value_(normalize(value)) {}

    static constexpr GFp zero() { return GFp(0); }
    static constexpr GFp one() { return GFp(1); }

    constexpr std::size_t value() const {
        return value_;
    }

    constexpr GFp operator+() const {
        return *this;
    }

    constexpr GFp operator-() const {
        return (value_ == 0) ? GFp(0) : GFp(static_cast<long long>(P - value_));
    }

    constexpr GFp operator+(const GFp& other) const {
        return GFp(static_cast<long long>(value_) + static_cast<long long>(other.value_));
    }

    constexpr GFp operator-(const GFp& other) const {
        return *this + (-other);
    }

    constexpr GFp operator*(const GFp& other) const {
        return GFp(static_cast<long long>(value_) * static_cast<long long>(other.value_));
    }

    constexpr GFp& operator+=(const GFp& other) {
        *this = *this + other;
        return *this;
    }

    constexpr GFp& operator-=(const GFp& other) {
        *this = *this - other;
        return *this;
    }

    constexpr GFp& operator*=(const GFp& other) {
        *this = *this * other;
        return *this;
    }

    constexpr bool operator==(const GFp& other) const {
        return value_ == other.value_;
    }

    constexpr bool operator!=(const GFp& other) const {
        return !(*this == other);
    }

    constexpr GFp pow(std::size_t exp) const {
        GFp base = *this;
        GFp result = one();

        while (exp > 0) {
            if (exp & 1u) {
                result *= base;
            }
            base *= base;
            exp >>= 1u;
        }

        return result;
    }

    constexpr GFp inverse() const {
        if (*this == zero()) {
            throw std::runtime_error("Zero has no multiplicative inverse in GF(p)");
        }
        return pow(P - 2);
    }

    constexpr GFp operator/(const GFp& other) const {
        return *this * other.inverse();
    }

private:
    std::size_t value_;

    static constexpr std::size_t normalize(long long x) {
        long long r = x % static_cast<long long>(P);
        if (r < 0) {
            r += static_cast<long long>(P);
        }
        return static_cast<std::size_t>(r);
    }
};

template<std::size_t P>
inline std::ostream& operator<<(std::ostream& os, const GFp<P>& x) {
    os << x.value();
    return os;
}