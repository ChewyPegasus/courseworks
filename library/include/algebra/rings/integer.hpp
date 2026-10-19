#pragma once

// The ring of integers Z and the field of rationals Q on top of
// Boost.Multiprecision (arbitrary precision, header-only).
//
// Expression templates are switched off (et_off): every arithmetic operation
// returns a value of the same type, which is what the concepts of the library
// require and what keeps generic code with `auto` safe.

#include <format>
#include <string>

#include <boost/multiprecision/cpp_int.hpp>

#include "../core/concepts.hpp"
#include "../core/traits.hpp"

namespace algebra {

using Integer = boost::multiprecision::number<
    boost::multiprecision::cpp_int_backend<>, boost::multiprecision::et_off>;

using Rational = boost::multiprecision::number<
    boost::multiprecision::cpp_rational_backend, boost::multiprecision::et_off>;

template<>
struct algebra_traits<Integer> {
    using category = euclidean_domain_tag;
    static constexpr std::uint64_t characteristic = 0;

    static Integer zero() { return Integer(0); }
    static Integer one() { return Integer(1); }
    static bool is_zero(const Integer& a) { return a.is_zero(); }

    // Euclidean division with a non-negative remainder 0 <= r < |b|.
    static DivisionResult<Integer> divmod(const Integer& a, const Integer& b) {
        Integer q, r;
        boost::multiprecision::divide_qr(a, b, q, r);
        if (r.sign() < 0) {
            if (b.sign() > 0) { q -= 1; r += b; } else { q += 1; r -= b; }
        }
        return {std::move(q), std::move(r)};
    }

    static Integer norm(const Integer& a) { return boost::multiprecision::abs(a); }
    static Integer gcd(const Integer& a, const Integer& b) { return boost::multiprecision::gcd(a, b); }
    static Integer unit_part(const Integer& a) { return a.sign() < 0 ? Integer(-1) : Integer(1); }
    static Integer exact_div(const Integer& a, const Integer& b) { return a / b; }
    static bool is_negative(const Integer& a) { return a.sign() < 0; }
};

template<>
struct algebra_traits<Rational> {
    using category = field_tag;
    static constexpr std::uint64_t characteristic = 0;

    static Rational zero() { return Rational(0); }
    static Rational one() { return Rational(1); }
    static bool is_zero(const Rational& a) { return a.is_zero(); }

    static DivisionResult<Rational> divmod(const Rational& a, const Rational& b) {
        return {a / b, Rational(0)};
    }

    static int norm(const Rational& a) { return a.is_zero() ? 0 : 1; }
    static Rational unit_part(const Rational& a) { return a.is_zero() ? Rational(1) : a; }
    static Rational exact_div(const Rational& a, const Rational& b) { return a / b; }
    static bool is_negative(const Rational& a) { return a.sign() < 0; }
};

inline Integer numerator(const Rational& q) { return boost::multiprecision::numerator(q); }
inline Integer denominator(const Rational& q) { return boost::multiprecision::denominator(q); }

static_assert(EuclideanDomain<Integer>);
static_assert(Field<Rational>);

} // namespace algebra

// std::format / std::print support for Boost.Multiprecision numbers.
template<typename Backend, boost::multiprecision::expression_template_option ET>
struct std::formatter<boost::multiprecision::number<Backend, ET>> : std::formatter<std::string> {
    auto format(const boost::multiprecision::number<Backend, ET>& x, std::format_context& ctx) const {
        return std::formatter<std::string>::format(x.str(), ctx);
    }
};
