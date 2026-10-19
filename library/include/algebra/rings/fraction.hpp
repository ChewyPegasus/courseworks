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

    // Henrici's algorithms (Knuth, TAOCP vol. 2, 4.5.1): the gcds are taken of
    // smaller quantities and the result is canonical without a final full gcd.
    Fraction& operator+=(const Fraction& o) { add(o.num_, o.den_); return *this; }
    Fraction& operator-=(const Fraction& o) { add(-o.num_, o.den_); return *this; }
    Fraction& operator*=(const Fraction& o) {
        if (&o == this) { const Fraction copy = o; mul(copy.num_, copy.den_); return *this; }
        mul(o.num_, o.den_);
        return *this;
    }
    Fraction& operator/=(const Fraction& o) {
        if (o.is_zero()) throw std::domain_error("division by zero fraction");
        if (&o == this) { num_ = algebra::one<D>(); den_ = algebra::one<D>(); return *this; }
        // multiply by o^{-1} = den/num, normalized so that the denominator is normal
        D u = algebra::unit_part(o.num_);
        if (algebra::is_one(u)) mul(o.den_, o.num_);
        else mul(algebra::exact_div(o.den_, u), algebra::exact_div(o.num_, u));
        return *this;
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

    // *this += c/d, both operands canonical
    void add(const D& c, const D& d) {
        if (algebra::is_zero(c)) return;
        if (algebra::is_zero(num_)) { num_ = c; den_ = d; return; }
        D g = algebra::gcd(den_, d);
        if (algebra::is_one(g)) {
            num_ = num_ * d + c * den_;
            den_ = den_ * d;
        } else {
            D s = algebra::exact_div(den_, g);
            D t = num_ * algebra::exact_div(d, g) + c * s;
            if (algebra::is_zero(t)) { num_ = algebra::zero<D>(); den_ = algebra::one<D>(); return; }
            D g2 = algebra::gcd(t, g);
            if (algebra::is_one(g2)) {
                num_ = std::move(t);
                den_ = s * d;
            } else {
                num_ = algebra::exact_div(t, g2);
                den_ = s * algebra::exact_div(d, g2);
            }
        }
        if (algebra::is_zero(num_)) den_ = algebra::one<D>();
        normalize_unit();
    }

    // *this *= c/d, both operands canonical
    void mul(const D& c, const D& d) {
        if (algebra::is_zero(num_) || algebra::is_zero(c)) { num_ = algebra::zero<D>(); den_ = algebra::one<D>(); return; }
        D g1 = algebra::gcd(num_, d);
        D g2 = algebra::gcd(c, den_);
        D a = algebra::is_one(g1) ? std::move(num_) : algebra::exact_div(num_, g1);
        D b = algebra::is_one(g2) ? std::move(den_) : algebra::exact_div(den_, g2);
        num_ = a * (algebra::is_one(g2) ? c : algebra::exact_div(c, g2));
        den_ = b * (algebra::is_one(g1) ? d : algebra::exact_div(d, g1));
        normalize_unit();
    }

    void normalize_unit() {
        D u = algebra::unit_part(den_);
        if (!algebra::is_one(u)) {
            num_ = algebra::exact_div(num_, u);
            den_ = algebra::exact_div(den_, u);
        }
    }

    void canonicalize() {
        if (algebra::is_zero(den_)) throw std::domain_error("zero denominator");
        if (algebra::is_zero(num_)) { den_ = algebra::one<D>(); return; }
        D g = algebra::gcd(num_, den_);
        if (!algebra::is_one(g)) {
            num_ = algebra::exact_div(num_, g);
            den_ = algebra::exact_div(den_, g);
        }
        normalize_unit();
    }

    static std::string wrap(const std::string& s) {
        bool compound = s.find_first_of("+*/^ ", 1) != std::string::npos ||
                        (s.size() > 1 && s.find('-', 1) != std::string::npos);
        return compound ? "(" + s + ")" : s;
    }
};

} // namespace algebra
