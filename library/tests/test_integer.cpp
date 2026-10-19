// Tests of the hybrid small/big Integer and of Rational = Fraction<Integer>,
// checked against the plain Boost.Multiprecision types.

#include <doctest/doctest.h>

#include <limits>
#include <random>

#include "algebra/algebra.hpp"

using namespace algebra;

namespace {

constexpr std::int64_t kMin = std::numeric_limits<std::int64_t>::min();
constexpr std::int64_t kMax = std::numeric_limits<std::int64_t>::max();

BigInt big(const Integer& x) { return x.to_big(); }

// random integers of mixed magnitude: small, near the int64 boundary, huge
Integer random_integer(std::mt19937_64& rng) {
    std::uniform_int_distribution<int> kind(0, 3);
    std::uniform_int_distribution<std::int64_t> any(kMin, kMax);
    std::uniform_int_distribution<std::int64_t> small(-1000, 1000);
    switch (kind(rng)) {
    case 0: return Integer(small(rng));
    case 1: return Integer(any(rng));
    case 2: return Integer(kMax - small(rng) % 3);
    default: {
        BigInt b = BigInt(any(rng)) * BigInt(any(rng)) * BigInt(any(rng) | 1);
        return Integer(b);
    }
    }
}

}  // namespace

TEST_SUITE("integer") {

TEST_CASE("promotion to big and demotion back to small") {
    Integer a = kMax;
    CHECK(a.is_small());
    a += 1;
    CHECK_FALSE(a.is_small());
    CHECK(a.str() == "9223372036854775808");
    a -= 1;
    CHECK(a.is_small());  // canonical form restored
    CHECK(a == kMax);

    Integer m = kMin;
    CHECK((-m).str() == "9223372036854775808");
    CHECK_FALSE((-m).is_small());
    CHECK((m / -1).str() == "9223372036854775808");
    CHECK((m % -1) == 0);
    CHECK(abs(m).str() == "9223372036854775808");

    Integer p = Integer(1) << 62;
    CHECK((p * 4).str() == "18446744073709551616");
    CHECK(((p * 4) / 4) == p);
    CHECK(((p * 4) / 4).is_small());

    CHECK(Integer(std::numeric_limits<std::uint64_t>::max()).str() == "18446744073709551615");
    CHECK(Integer("-123456789012345678901234567890").sign() == -1);
}

TEST_CASE("comparison and equality across representations") {
    Integer small = 5, big_pos("100000000000000000000"), big_neg("-100000000000000000000");
    CHECK(small < big_pos);
    CHECK(big_neg < small);
    CHECK(big_neg < big_pos);
    CHECK(big_pos != small);
    CHECK(Integer(kMin) < Integer(kMax));
    CHECK(big_pos - big_pos == 0);
    CHECK((big_pos - big_pos).is_small());
}

TEST_CASE("gcd, division with remainder, powers") {
    CHECK(Integer::gcd_of(Integer(kMin), Integer(0)).str() == "9223372036854775808");
    CHECK(Integer::gcd_of(Integer(-12), Integer(18)) == 6);
    CHECK(gcd(Integer("1000000000000000000000"), Integer("1000000000000000000000000")) ==
          Integer("1000000000000000000000"));
    auto [q, r] = divmod(Integer(-17), Integer(5));
    CHECK(q == -4);
    CHECK(r == 3);
    CHECK(pow(Integer(2), 100).str() == "1267650600228229401496703205376");
    CHECK(powm(Integer(3), Integer(200), Integer(1000007)) == Integer(BigInt(boost::multiprecision::powm(BigInt(3), BigInt(200), BigInt(1000007)))));
    CHECK(Integer(6).bit_test(1));
    CHECK_FALSE(Integer(6).bit_test(0));
    CHECK_THROWS_AS(Integer(1) / Integer(0), std::domain_error);
}

TEST_CASE("random arithmetic agrees with BigInt") {
    std::mt19937_64 rng(41);
    for (int it = 0; it < 3000; ++it) {
        Integer a = random_integer(rng), b = random_integer(rng);
        BigInt A = big(a), B = big(b);
        CHECK(big(a + b) == A + B);
        CHECK(big(a - b) == A - B);
        CHECK(big(a * b) == A * B);
        CHECK(big(-a) == -A);
        CHECK((a < b) == (A < B));
        CHECK((a == b) == (A == B));
        if (!b.is_zero()) {
            CHECK(big(a / b) == A / B);
            CHECK(big(a % b) == A % B);
            auto [q, r] = divmod(a, b);
            CHECK(q * b + r == a);
            CHECK(r.sign() >= 0);
        }
        CHECK(big(gcd(a, b)) == boost::multiprecision::gcd(A, B));
        // canonical form: small iff fits into int64
        Integer s = a * b;
        BigInt S = A * B;
        CHECK(s.is_small() == (S >= kMin && S <= kMax));
    }
}

TEST_CASE("accumulators agree with plain sums of products") {
    // Zmod: many products close to N^2 force carries out of 64 bits
    using F = Zmod<4294967291ULL>;  // largest prime below 2^32
    Accumulator<F> af;
    F plain = F::zero();
    for (int i = 0; i < 100000; ++i) {
        F a = F(-1 - i), b = F(-7 - 3 * i);
        af.add_mul(a, b);
        plain += a * b;
    }
    CHECK(af.value() == plain);

    // Integer: 128-bit overflow and big operands
    Accumulator<Integer> ai;
    Integer sum = 0;
    for (int i = 0; i < 1000; ++i) {
        Integer a = kMax - i, b = (i % 2 ? kMin : kMax) + i;
        ai.add_mul(a, b);
        sum += a * b;
    }
    Integer huge("123456789012345678901234567890");
    ai.add_mul(huge, huge);
    sum += huge * huge;
    ai.add(Integer(-5));
    sum += -5;
    CHECK(ai.value() == sum);
    ai.reset();
    CHECK(ai.value() == 0);
}

TEST_CASE("Rational = Fraction<Integer> agrees with BigRational") {
    std::mt19937_64 rng(42);
    std::uniform_int_distribution<long long> num(-50, 50), den(1, 30);
    auto conv = [](const Rational& q) { return BigRational(big(q.numerator()), big(q.denominator())); };
    for (int it = 0; it < 3000; ++it) {
        Rational a(Integer(num(rng)), Integer(den(rng))), b(Integer(num(rng)), Integer(den(rng)));
        BigRational A = conv(a), B = conv(b);
        CHECK(conv(a + b) == A + B);
        CHECK(conv(a - b) == A - B);
        CHECK(conv(a * b) == A * B);
        if (!b.is_zero()) CHECK(conv(a / b) == A / B);
        // canonical form: coprime, positive denominator
        Rational c = a * b + a / (b.is_zero() ? Rational(1) : b);
        CHECK(Integer::gcd_of(c.numerator(), c.denominator()) == 1);
        CHECK(c.denominator().sign() > 0);
    }
    Rational x(Integer(3), Integer(4));
    x *= x;
    CHECK(x == Rational(Integer(9), Integer(16)));
    x /= x;
    CHECK(x == Rational(1));
    // large values go through the big representation
    Rational h(Integer("12345678901234567890123"), Integer("98765432109876543210"));
    CHECK(conv(h * h - h) == conv(h) * conv(h) - conv(h));
}

}
