// Tests of the polynomial parser and printer.

#include <doctest/doctest.h>

#include <random>

#include "algebra/algebra.hpp"
#include "algebra/poly/random.hpp"

using namespace algebra;

TEST_SUITE("parser") {

TEST_CASE("grammar") {
    PolynomialRing<Rational> R{"x", "y", "z"};
    auto [x, y, z] = R.vars<3>();
    CHECK(R("x + y") == x + y);
    CHECK(R("-x^2 + 3/4*y") == -x * x + Rational(3, 4) * y);
    CHECK(R("2x(y + z)") == 2 * x * (y + z));      // implicit multiplication
    CHECK(R("(x - y)^3") == pow(x - y, 3));
    CHECK(R("x*-y") == -x * y);
    CHECK(R(" 1/2 ") == Polynomial<Rational>(Rational(1, 2)));
    CHECK(R("123456789012345678901234567890 x")[1] == Rational(Integer("123456789012345678901234567890")));
}

TEST_CASE("errors are reported with positions") {
    PolynomialRing<Rational> R{"x", "y"};
    auto e1 = R.parse("x + (y");
    REQUIRE_FALSE(e1.has_value());
    CHECK(e1.error().message == "expected ')'");
    auto e2 = R.parse("x + w");
    REQUIRE_FALSE(e2.has_value());
    CHECK(e2.error().position == 4);
    CHECK_FALSE(R.parse("x / y").has_value());
    CHECK_FALSE(R.parse("x / 0").has_value());
    CHECK_FALSE(R.parse("x ^ y").has_value());
    CHECK_FALSE(R.parse("x )").has_value());
    CHECK_THROWS_AS(R("x +"), std::invalid_argument);

    PolynomialRing<Integer> Z{"x"};
    CHECK_FALSE(Z.parse("x/2").has_value());  // no division in Z
}

TEST_CASE("coefficients are mapped into the ring") {
    PolynomialRing<GFp<7>> F{"x", "y"};
    CHECK(F("7*x + 8*y") == F("y"));
    CHECK(F("x / 3") == F("5*x"));  // 1/3 = 5 in GF(7)
    PolynomialRing<Zmod<6>> Z6{"x"};
    CHECK(Z6("2x * 3x").is_zero());   // zero divisors
}

TEST_CASE("printing and parsing are inverse") {
    std::mt19937_64 rng(21);
    PolynomialRing<Rational, GrLex> R{"a", "b", "c", "d"};
    using P = PolynomialRing<Rational, GrLex>::poly_type;
    for (int it = 0; it < 50; ++it) {
        P f = random_polynomial<P>(rng, 4, 1 + it % 12, 7);
        f *= Rational(1, 1 + it % 5);
        CHECK(R(R.to_string(f)) == f);
    }
}

TEST_CASE("std::format and operator<<") {
    PolynomialRing<Rational, Lex> R{"x", "y"};
    auto f = R("x^2 - 1/3*y");
    CHECK(std::format("{}", f) == "x1^2 - 1/3*x2");  // default names
    CHECK(R.to_string(f) == "x^2 - 1/3*y");
    std::ostringstream os;
    os << UPoly<Integer>{Integer(1), Integer(-2), Integer(1)};
    CHECK(os.str() == "x^2 - 2*x + 1");
    CHECK(std::format("{}", Integer(-5)) == "-5");
}

}
