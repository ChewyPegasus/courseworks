#pragma once

// Field of fractions Frac(D) of a GCD domain D, kept in canonical form:
// gcd(num, den) = 1 and den is normal (positive integer, monic polynomial).
// Fraction<Integer> is another model of Q; Fraction<UPoly<Rational>> is the
// field of rational functions Q(x) - both come from the same template.

#include <stdexcept>
#include <string>
#include <utility>

#include "../core/concepts.hpp"
#include "../core/format.hpp"
#include "gcd.hpp"

namespace algebra {

template<GCDDomain D>
class Fraction {
public:
    using algebra_category = field_tag;
    static constexpr std::uint64_t characteristic = characteristic_v<D>;

    Fraction() : num_(algebra::zero<D>()), den_(algebra::one<D>()) {}
    Fraction(D num) : num_(std::move(num)), den_(algebra::one<D>()) {}
    Fraction(D num, D den) : num_(std::move(num)), den_(std::move(den)) { canonicalize(); }
    Fraction(long long n) requires (!std::same_as<D, long long>) : Fraction(from_int<D>(n)) {}

    static Fraction zero() { return Fraction(); }
    static Fraction one() { return Fraction(algebra::one<D>()); }

    const D& numerator() const { return num_; }
    const D& denominator() const { return den_; }
    bool is_zero() const { return algebra::is_zero(num_); }

    Fraction operator-() const { Fraction r = *this; r.num_ = -r.num_; return r; }

    Fraction& operator+=(const Fraction& o) { return *this = Fraction(num_ * o.den_ + o.num_ * den_, den_ * o.den_); }
    Fraction& operator-=(const Fraction& o) { return *this = Fraction(num_ * o.den_ - o.num_ * den_, den_ * o.den_); }
    Fraction& operator*=(const Fraction& o) { return *this = Fraction(num_ * o.num_, den_ * o.den_); }
    Fraction& operator/=(const Fraction& o) {
        if (o.is_zero()) throw std::domain_error("division by zero fraction");
        return *this = Fraction(num_ * o.den_, den_ * o.num_);
    }

    friend Fraction operator+(Fraction a, const Fraction& b) { return a += b; }
    friend Fraction operator-(Fraction a, const Fraction& b) { return a -= b; }
    friend Fraction operator*(Fraction a, const Fraction& b) { return a *= b; }
    friend Fraction operator/(Fraction a, const Fraction& b) { return a /= b; }

    // canonical form makes equality structural
    bool operator==(const Fraction&) const = default;

    DivisionResult<Fraction> divmod(const Fraction& b) const { return {*this / b, zero()}; }
    int euclidean_norm() const { return is_zero() ? 0 : 1; }
    Fraction unit_part() const { return is_zero() ? one() : *this; }
    Fraction exact_div(const Fraction& b) const { return *this / b; }
    bool is_negative() const { return algebra::is_negative(num_); }

    std::string to_string() const {
        if (algebra::is_one(den_)) return algebra::to_string(num_);
        return wrap(algebra::to_string(num_)) + "/" + wrap(algebra::to_string(den_));
    }

private:
    D num_;
    D den_;

    void canonicalize() {
        if (algebra::is_zero(den_)) throw std::domain_error("zero denominator");
        if (algebra::is_zero(num_)) { den_ = algebra::one<D>(); return; }
        D g = algebra::gcd(num_, den_);
        if (!algebra::is_one(g)) {
            num_ = algebra::exact_div(num_, g);
            den_ = algebra::exact_div(den_, g);
        }
        D u = algebra::unit_part(den_);
        if (!algebra::is_one(u)) {
            num_ = algebra::exact_div(num_, u);
            den_ = algebra::exact_div(den_, u);
        }
    }

    static std::string wrap(const std::string& s) {
        bool compound = s.find_first_of("+*/^ ", 1) != std::string::npos ||
                        (s.size() > 1 && s.find('-', 1) != std::string::npos);
        return compound ? "(" + s + ")" : s;
    }
};

} // namespace algebra
