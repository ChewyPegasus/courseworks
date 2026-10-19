#pragma once

// The ring of integers Z and the field of rationals Q.
//
// Integer is a hybrid ("small or big") arbitrary precision integer in the
// spirit of fmpz of the FLINT library: a value that fits into 64 bits is
// stored inline and handled by machine arithmetic with overflow checks; only
// when a result overflows is it promoted to a heap-allocated Boost.Multiprecision
// cpp_int, and big results that fit into 64 bits again are demoted. The
// representation is canonical (a value is big iff it does not fit into int64),
// so equality and comparison of small values cost one machine instruction.
//
// Rational is the field of fractions Fraction<Integer> (Henrici's algorithms
// for addition and multiplication, Knuth 4.5.1).
//
// The plain Boost.Multiprecision types are kept as BigInt and BigRational
// (expression templates switched off, et_off): they model the same concepts and
// serve as the baseline in the benchmarks.
//
// Overflow checks use __builtin_*_overflow, available in clang and GCC.

#include <bit>
#include <compare>
#include <concepts>
#include <cstdint>
#include <format>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <span>
#include <string>
#include <string_view>

#include <boost/multiprecision/cpp_int.hpp>

#include "../core/accumulator.hpp"
#include "../core/concepts.hpp"
#include "../core/traits.hpp"
#include "fraction.hpp"

namespace algebra {

using BigInt = boost::multiprecision::number<
    boost::multiprecision::cpp_int_backend<>, boost::multiprecision::et_off>;

using BigRational = boost::multiprecision::number<
    boost::multiprecision::cpp_rational_backend, boost::multiprecision::et_off>;

class Integer {
public:
    using Big = BigInt;

    Integer() = default;

    template<std::integral T>
        requires (!std::same_as<T, bool>)
    Integer(T v) {
        if constexpr (std::is_signed_v<T> || sizeof(T) < sizeof(std::int64_t)) {
            small_ = static_cast<std::int64_t>(v);
        } else {
            if (v <= static_cast<T>(std::numeric_limits<std::int64_t>::max())) small_ = static_cast<std::int64_t>(v);
            else big_ = std::make_unique<Big>(v);
        }
    }

    explicit Integer(const Big& b) { assign(Big(b)); }
    explicit Integer(Big&& b) { assign(std::move(b)); }
    explicit Integer(std::string_view decimal) { assign(Big(std::string(decimal))); }
    explicit Integer(const char* decimal) : Integer(std::string_view(decimal)) {}

    Integer(const Integer& o) : small_(o.small_), big_(o.big_ ? std::make_unique<Big>(*o.big_) : nullptr) {}
    Integer(Integer&&) noexcept = default;
    Integer& operator=(const Integer& o) {
        if (this != &o) {
            small_ = o.small_;
            big_ = o.big_ ? std::make_unique<Big>(*o.big_) : nullptr;
        }
        return *this;
    }
    Integer& operator=(Integer&&) noexcept = default;

    // ---- observers --------------------------------------------------------------------
    bool is_small() const { return !big_; }
    std::int64_t small_value() const { return small_; }   // precondition: is_small()
    Big to_big() const { return big_ ? *big_ : Big(small_); }
    bool is_zero() const { return !big_ && small_ == 0; }
    int sign() const { return big_ ? big_->sign() : (small_ > 0) - (small_ < 0); }
    bool is_negative() const { return sign() < 0; }

    bool bit_test(unsigned i) const {
        if (big_) return boost::multiprecision::bit_test(*big_, i);
        return i < 63 ? ((small_ >> i) & 1) != 0 : small_ < 0;
    }

    std::string str() const { return big_ ? big_->str() : std::to_string(small_); }
    std::string to_string() const { return str(); }

    // ---- arithmetic -----------------------------------------------------------------------
    Integer operator-() const {
        if (!big_ && small_ != std::numeric_limits<std::int64_t>::min()) return Integer(-small_);
        return Integer(Big(-to_big()));
    }

    Integer& operator+=(const Integer& o) {
        std::int64_t r;
        if (!big_ && !o.big_ && !__builtin_add_overflow(small_, o.small_, &r)) { small_ = r; return *this; }
        assign(to_big() + o.to_big());
        return *this;
    }
    Integer& operator-=(const Integer& o) {
        std::int64_t r;
        if (!big_ && !o.big_ && !__builtin_sub_overflow(small_, o.small_, &r)) { small_ = r; return *this; }
        assign(to_big() - o.to_big());
        return *this;
    }
    Integer& operator*=(const Integer& o) {
        std::int64_t r;
        if (!big_ && !o.big_ && !__builtin_mul_overflow(small_, o.small_, &r)) { small_ = r; return *this; }
        assign(to_big() * o.to_big());
        return *this;
    }
    // truncated division (C++ semantics), as for built-in integers and cpp_int
    Integer& operator/=(const Integer& o) {
        if (o.is_zero()) throw std::domain_error("integer division by zero");
        if (!big_ && !o.big_ && !(small_ == std::numeric_limits<std::int64_t>::min() && o.small_ == -1)) {
            small_ /= o.small_;
            return *this;
        }
        assign(to_big() / o.to_big());
        return *this;
    }
    Integer& operator%=(const Integer& o) {
        if (o.is_zero()) throw std::domain_error("integer division by zero");
        if (!big_ && !o.big_) {
            small_ = (o.small_ == -1) ? 0 : small_ % o.small_;
            return *this;
        }
        assign(to_big() % o.to_big());
        return *this;
    }
    Integer& operator>>=(unsigned k) {
        if (!big_) { small_ = k >= 63 ? (small_ < 0 ? -1 : 0) : (small_ >> k); return *this; }
        assign(*big_ >> k);
        return *this;
    }
    Integer& operator<<=(unsigned k) { assign(to_big() << k); return *this; }

    friend Integer operator+(Integer a, const Integer& b) { return a += b; }
    friend Integer operator-(Integer a, const Integer& b) { return a -= b; }
    friend Integer operator*(Integer a, const Integer& b) { return a *= b; }
    friend Integer operator/(Integer a, const Integer& b) { return a /= b; }
    friend Integer operator%(Integer a, const Integer& b) { return a %= b; }
    friend Integer operator>>(Integer a, unsigned k) { return a >>= k; }
    friend Integer operator<<(Integer a, unsigned k) { return a <<= k; }

    friend bool operator==(const Integer& a, const Integer& b) {
        if (!a.big_ && !b.big_) return a.small_ == b.small_;
        if (a.big_ && b.big_) return *a.big_ == *b.big_;
        return false;  // canonical form: a big value never fits into int64
    }
    friend std::strong_ordering operator<=>(const Integer& a, const Integer& b) {
        if (!a.big_ && !b.big_) return a.small_ <=> b.small_;
        const int c = a.to_big().compare(b.to_big());
        return c < 0 ? std::strong_ordering::less : c > 0 ? std::strong_ordering::greater : std::strong_ordering::equal;
    }

    friend Integer abs(const Integer& a) { return a.sign() < 0 ? -a : a; }

    // conversion from a 128-bit machine integer (small if it fits into int64)
    static Integer from_i128(__int128 v) {
        if (v >= std::numeric_limits<std::int64_t>::min() && v <= std::numeric_limits<std::int64_t>::max())
            return Integer(static_cast<std::int64_t>(v));
        const bool negative = v < 0;
        unsigned __int128 m = negative ? static_cast<unsigned __int128>(0) - static_cast<unsigned __int128>(v)
                                       : static_cast<unsigned __int128>(v);
        Big b = Big(static_cast<std::uint64_t>(m >> 64));
        b <<= 64;
        b += Big(static_cast<std::uint64_t>(m));
        return Integer(negative ? Big(-b) : b);
    }

    // non-negative gcd (a static member, so that the generic algebra::gcd and the
    // traits do not resolve to each other)
    static Integer gcd_of(const Integer& a, const Integer& b) {
        if (!a.big_ && !b.big_) {
            std::uint64_t g = std::gcd(magnitude(a.small_), magnitude(b.small_));
            return g <= static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()) ? Integer(static_cast<std::int64_t>(g))
                                                                                            : Integer(Big(g));
        }
        return Integer(Big(boost::multiprecision::gcd(a.to_big(), b.to_big())));
    }

    friend Integer pow(Integer base, unsigned long long e) {
        Integer result = 1;
        while (e > 0) {
            if (e & 1ULL) result *= base;
            e >>= 1;
            if (e > 0) base *= base;
        }
        return result;
    }

    // base^e mod m for e >= 0, m > 0 (used by the Miller-Rabin test)
    friend Integer powm(const Integer& base, const Integer& e, const Integer& m) {
        return Integer(Big(boost::multiprecision::powm(base.to_big(), e.to_big(), m.to_big())));
    }

    // q, r with a = q*b + r, |r| < |b|, r of the sign of a (truncated division)
    friend void divide_qr(const Integer& a, const Integer& b, Integer& q, Integer& r) {
        if (b.is_zero()) throw std::domain_error("integer division by zero");
        if (!a.big_ && !b.big_ && !(a.small_ == std::numeric_limits<std::int64_t>::min() && b.small_ == -1)) {
            q = Integer(a.small_ / b.small_);
            r = Integer(a.small_ % b.small_);
            return;
        }
        Big bq, br;
        boost::multiprecision::divide_qr(a.to_big(), b.to_big(), bq, br);
        q = Integer(std::move(bq));
        r = Integer(std::move(br));
    }

private:
    std::int64_t small_ = 0;
    std::unique_ptr<Big> big_;   // non-null iff the value does not fit into int64

    static std::uint64_t magnitude(std::int64_t v) {
        return v < 0 ? std::uint64_t(0) - static_cast<std::uint64_t>(v) : static_cast<std::uint64_t>(v);
    }

    void assign(Big&& b) {
        static const Big lo = Big(std::numeric_limits<std::int64_t>::min());
        static const Big hi = Big(std::numeric_limits<std::int64_t>::max());
        if (b >= lo && b <= hi) {
            small_ = static_cast<std::int64_t>(b);
            big_.reset();
        } else {
            if (big_) *big_ = std::move(b);
            else big_ = std::make_unique<Big>(std::move(b));
            small_ = 0;
        }
    }
};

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
        divide_qr(a, b, q, r);
        if (r.sign() < 0) {
            if (b.sign() > 0) { q -= 1; r += b; } else { q += 1; r -= b; }
        }
        return {std::move(q), std::move(r)};
    }

    static Integer norm(const Integer& a) { return abs(a); }
    static Integer gcd(const Integer& a, const Integer& b) { return Integer::gcd_of(a, b); }
    static Integer unit_part(const Integer& a) { return a.sign() < 0 ? Integer(-1) : Integer(1); }
    static Integer exact_div(const Integer& a, const Integer& b) { return a / b; }
    static bool is_negative(const Integer& a) { return a.sign() < 0; }
};

// Sums of products of small integers are accumulated in a 128-bit machine
// integer (a product of two int64 values always fits); only big operands or a
// 128-bit overflow fall back to the arbitrary precision sum.
template<>
class Accumulator<Integer> {
public:
    void reset() { acc_ = 0; big_ = Integer(); }
    void add_mul(const Integer& a, const Integer& b) {
        if (a.is_small() && b.is_small()) {
            add_small(static_cast<__int128>(a.small_value()) * b.small_value());
            return;
        }
        big_ += a * b;
    }
    void add(const Integer& a) {
        if (a.is_small()) add_small(a.small_value());
        else big_ += a;
    }
    Integer value() const {
        Accumulator copy = *this;
        copy.spill();
        return copy.big_;
    }

private:
    __int128 acc_ = 0;
    Integer big_;

    void add_small(__int128 p) {
        __int128 s;  // the builtin stores the wrapped value on overflow, so use a temporary
        if (!__builtin_add_overflow(acc_, p, &s)) {
            acc_ = s;
            return;
        }
        spill();
        acc_ = p;
    }

    void spill() {
        if (acc_ == 0) return;
        big_ += Integer::from_i128(acc_);
        acc_ = 0;
    }
};

// Raw arithmetic for dense kernels: products of small integers summed in a
// 128-bit machine integer, valid while all coefficients are small and
// max|a| max|b| min(|a|, |b|) < 2^127.
template<>
struct RawArithmetic<Integer> {
    using raw_type = __int128;
    using lift_type = std::int64_t;   // operands stay one machine word
    // sufficient condition without 128-bit division (not available with the
    // MSVC runtime): bit_width(max|a|) + bit_width(max|b|) + bit_width(count) <= 126
    // implies max|a| max|b| count < 2^126
    static bool fits(std::span<const Integer> a, std::span<const Integer> b) {
        auto max_magnitude = [](std::span<const Integer> v, std::uint64_t& out) {
            out = 0;
            for (const auto& x : v) {
                if (!x.is_small()) return false;
                const std::int64_t s = x.small_value();
                const std::uint64_t m = s < 0 ? std::uint64_t(0) - static_cast<std::uint64_t>(s) : static_cast<std::uint64_t>(s);
                out = std::max(out, m);
            }
            return true;
        };
        std::uint64_t ma, mb;
        if (!max_magnitude(a, ma) || !max_magnitude(b, mb)) return false;
        const std::uint64_t count = std::min(a.size(), b.size());
        return std::bit_width(ma) + std::bit_width(mb) + std::bit_width(count) <= 126;
    }
    static lift_type lift(const Integer& x) { return x.small_value(); }
    // 64 x 64 -> 128 bit product: one machine multiplication
    static raw_type mul(lift_type a, lift_type b) { return static_cast<raw_type>(a) * b; }
    static Integer lower(raw_type s) { return Integer::from_i128(s); }
};

// ---- the plain Boost types (baseline for benchmarks) ---------------------------------

template<>
struct algebra_traits<BigInt> {
    using category = euclidean_domain_tag;
    static constexpr std::uint64_t characteristic = 0;

    static BigInt zero() { return BigInt(0); }
    static BigInt one() { return BigInt(1); }
    static bool is_zero(const BigInt& a) { return a.is_zero(); }

    static DivisionResult<BigInt> divmod(const BigInt& a, const BigInt& b) {
        BigInt q, r;
        boost::multiprecision::divide_qr(a, b, q, r);
        if (r.sign() < 0) {
            if (b.sign() > 0) { q -= 1; r += b; } else { q += 1; r -= b; }
        }
        return {std::move(q), std::move(r)};
    }

    static BigInt norm(const BigInt& a) { return boost::multiprecision::abs(a); }
    static BigInt gcd(const BigInt& a, const BigInt& b) { return boost::multiprecision::gcd(a, b); }
    static BigInt unit_part(const BigInt& a) { return a.sign() < 0 ? BigInt(-1) : BigInt(1); }
    static BigInt exact_div(const BigInt& a, const BigInt& b) { return a / b; }
    static bool is_negative(const BigInt& a) { return a.sign() < 0; }
};

template<>
struct algebra_traits<BigRational> {
    using category = field_tag;
    static constexpr std::uint64_t characteristic = 0;

    static BigRational zero() { return BigRational(0); }
    static BigRational one() { return BigRational(1); }
    static bool is_zero(const BigRational& a) { return a.is_zero(); }
    static DivisionResult<BigRational> divmod(const BigRational& a, const BigRational& b) { return {a / b, BigRational(0)}; }
    static int norm(const BigRational& a) { return a.is_zero() ? 0 : 1; }
    static BigRational unit_part(const BigRational& a) { return a.is_zero() ? BigRational(1) : a; }
    static BigRational exact_div(const BigRational& a, const BigRational& b) { return a / b; }
    static bool is_negative(const BigRational& a) { return a.sign() < 0; }
};

// ---- Q -------------------------------------------------------------------------------------

using Rational = Fraction<Integer>;

inline Integer numerator(const Rational& q) { return q.numerator(); }
inline Integer denominator(const Rational& q) { return q.denominator(); }

static_assert(EuclideanDomain<Integer>);
static_assert(EuclideanDomain<BigInt>);
static_assert(Field<Rational>);
static_assert(Field<BigRational>);

} // namespace algebra

// std::format / std::print support for Boost.Multiprecision numbers.
template<typename Backend, boost::multiprecision::expression_template_option ET>
struct std::formatter<boost::multiprecision::number<Backend, ET>> : std::formatter<std::string> {
    auto format(const boost::multiprecision::number<Backend, ET>& x, std::format_context& ctx) const {
        return std::formatter<std::string>::format(x.str(), ctx);
    }
};
