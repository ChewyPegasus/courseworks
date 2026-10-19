// Tests of the ring part: Z, Q, Z_n, GF(p), fraction fields, Euclid.

#include <doctest/doctest.h>

#include "algebra/algebra.hpp"

using namespace algebra;

TEST_SUITE("rings") {

TEST_CASE("division with remainder in Z has a non-negative remainder") {
    for (long long a : {17, -17, 0, 5, -5})
        for (long long b : {5, -5, 3, -3, 1}) {
            auto [q, r] = divmod(Integer(a), Integer(b));
            CHECK(q * b + r == a);
            CHECK(r >= 0);
            CHECK(r < abs(Integer(b)));
        }
    auto [q, r] = divmod(Integer(-17), Integer(5));
    CHECK(q == -4);
    CHECK(r == 3);
}

TEST_CASE("gcd and Bezout identity in Z (examples of the previous project)") {
    CHECK(gcd(Integer(252), Integer(105)) == 21);
    CHECK(gcd(Integer(-12), Integer(18)) == 6);
    CHECK(gcd(Integer(0), Integer(-7)) == 7);
    CHECK(lcm(Integer(4), Integer(6)) == 12);
    auto [d, x, y] = extended_gcd(Integer(252), Integer(105));
    CHECK(d == 21);
    CHECK(x * 252 + y * 105 == 21);
    // built-in integers model Z as well
    CHECK(gcd(252LL, 105LL) == 21);
    CHECK(euclid_gcd(-12LL, 18LL) == 6);
}

TEST_CASE("arbitrary precision arithmetic") {
    Integer f = 1;
    for (int i = 1; i <= 30; ++i) f *= i;
    CHECK(f.str() == "265252859812191058636308480000000");
    Rational q(Integer(2), Integer(6));
    CHECK(q == Rational(1, 3));
    CHECK(numerator(q) == 1);
    CHECK(denominator(q) == 3);
}

TEST_CASE("primality and factorization in Z") {
    CHECK(is_prime(Integer(97)));
    CHECK_FALSE(is_prime(Integer(84)));
    CHECK_FALSE(is_prime(Integer(1)));
    CHECK(is_prime(Integer("170141183460469231731687303715884105727")));  // 2^127 - 1
    CHECK_FALSE(is_prime(Integer("170141183460469231731687303715884105729")));

    auto f84 = factorize(Integer(84));
    REQUIRE(f84.factors.size() == 3);
    CHECK(f84.factors[0] == std::pair{Integer(2), std::size_t{2}});
    CHECK(f84.factors[1] == std::pair{Integer(3), std::size_t{1}});
    CHECK(f84.factors[2] == std::pair{Integer(7), std::size_t{1}});

    Integer n("600851475143");
    auto fn = factorize(n);
    Integer prod = fn.unit;
    for (auto& [p, k] : fn.factors) {
        CHECK(is_prime(p));
        prod *= boost::multiprecision::pow(p, static_cast<unsigned>(k));
    }
    CHECK(prod == n);
    CHECK(factorize(Integer(-12)).unit == -1);
}

TEST_CASE("residue rings and prime fields") {
    using F7 = GFp<7>;
    CHECK(F7(3) * F7(5) == F7(1));
    CHECK(F7(3).inverse() == F7(5));
    CHECK(F7(1) / F7(3) == F7(5));
    CHECK(F7(-1) == F7(6));
    CHECK(F7(3).pow(6) == F7(1));  // Fermat
    for (auto a : F7::elements())
        if (!a.is_zero()) CHECK(a * a.inverse() == F7::one());

    using Z6 = Zmod<6>;
    CHECK(Z6(2) * Z6(3) == Z6(0));   // zero divisors
    CHECK(Z6(5).inverse() == Z6(5));
    CHECK_THROWS_AS(Z6(2).inverse(), std::domain_error);
    CHECK_FALSE(Z6(4).is_unit());
}

TEST_CASE("ring axioms hold on samples") {
    CHECK(all_passed(RingAxiomValidator(Zmod<6>::elements()).validate_all()));
    CHECK(all_passed(RingAxiomValidator(GFp<5>::elements()).validate_all()));
    std::vector<Integer> ints{Integer(-7), Integer(0), Integer(1), Integer(3), Integer("123456789012345678901")};
    CHECK(all_passed(RingAxiomValidator(ints).validate_all()));
    std::vector<Rational> rats{Rational(-1, 2), Rational(0), Rational(3), Rational(5, 7)};
    CHECK(all_passed(RingAxiomValidator(rats).validate_all()));
}

TEST_CASE("fraction field of Z is Q") {
    using Q = Fraction<Integer>;
    Q a(Integer(2), Integer(-4));
    CHECK(a.numerator() == -1);
    CHECK(a.denominator() == 2);
    CHECK(a + Q(Integer(1), Integer(2)) == Q::zero());
    CHECK(a * Q(Integer(-2)) == Q::one());
    CHECK((Q(Integer(1)) / Q(Integer(3))).to_string() == "1/3");
}

TEST_CASE("fraction field of Q[x] is the field of rational functions Q(x)") {
    using P = UPoly<Rational>;
    using RF = Fraction<P>;
    P x = P::x();
    RF f(x * x - P(Rational(1)), x * x + 2 * Rational(1) * x + P(Rational(1)));  // (x^2-1)/(x+1)^2
    CHECK(f.numerator() == x - P(Rational(1)));
    CHECK(f.denominator() == x + P(Rational(1)));
    RF g = f * RF(x + P(Rational(1)));
    CHECK(g == RF(x - P(Rational(1))));
    CHECK(f.to_string() == "(x - 1)/(x + 1)");
    CHECK(all_passed(RingAxiomValidator(std::vector<RF>{f, g, RF(x), RF(P(Rational(2)))}).validate_all()));
}

}
