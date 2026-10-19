#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <vector>

#include "rings/integer.hpp"
#include "rings/gfp.hpp"
#include "rings/rational.hpp"
#include "rings/polynomial.hpp"
#include "algorithms/gcd.hpp"
#include "algorithms/extended_gcd.hpp"
#include "algorithms/primality.hpp"
#include "algorithms/factorization.hpp"
#include "validation/validation.hpp"
#include "test_helpers.hpp"

TEST_CASE("Integer division reconstructs dividend") {
    Integer a(252);
    Integer b(105);

    auto div = divide(a, b);
    bool remainder_ok =
        (div.remainder == Integer::zero()) ||
        (norm(div.remainder) < norm(b));

    CHECK(a == b * div.quotient + div.remainder);
    CHECK(remainder_ok);
}

TEST_CASE("Integer division works with negative dividend") {
    Integer a(-84);
    Integer b(18);

    auto div = divide(a, b);
    bool remainder_ok =
        (div.remainder == Integer::zero()) ||
        (norm(div.remainder) < norm(b));

    CHECK(a == b * div.quotient + div.remainder);
    CHECK(remainder_ok);
}

TEST_CASE("Integer gcd returns correct value") {
    CHECK(gcd(Integer(252), Integer(105)) == Integer(21));
    CHECK(gcd(Integer(391), Integer(299)) == Integer(23));
    CHECK(gcd(Integer(30), Integer(18)) == Integer(6));
}

TEST_CASE("Extended gcd satisfies Bezout identity for integers") {
    Integer a(252);
    Integer b(105);

    auto r = extended_gcd(a, b);

    CHECK(r.gcd == Integer(21));
    CHECK(r.gcd == a * r.x + b * r.y);
}

TEST_CASE("Extended gcd works for several integer pairs") {
    std::vector<std::pair<Integer, Integer>> pairs{
        {Integer(30), Integer(18)},
        {Integer(101), Integer(23)},
        {Integer(144), Integer(89)},
        {Integer(414), Integer(662)}
    };

    for (const auto& [a, b] : pairs) {
        auto r = extended_gcd(a, b);
        CHECK(r.gcd == a * r.x + b * r.y);
    }
}

TEST_CASE("Integer primality test identifies primes and composites") {
    CHECK(is_prime_element(Integer(2)));
    CHECK(is_prime_element(Integer(3)));
    CHECK(is_prime_element(Integer(17)));
    CHECK(is_prime_element(Integer(97)));

    CHECK_FALSE(is_prime_element(Integer(-7)));
    CHECK_FALSE(is_prime_element(Integer(0)));
    CHECK_FALSE(is_prime_element(Integer(1)));
    CHECK_FALSE(is_prime_element(Integer(4)));
    CHECK_FALSE(is_prime_element(Integer(21)));
    CHECK_FALSE(is_prime_element(Integer(1001)));
}

TEST_CASE("Integer factorization preserves product") {
    auto f84 = factorize(Integer(84));
    auto f97 = factorize(Integer(97));
    auto f1001 = factorize(Integer(1001));

    CHECK(product_matches(f84, Integer(84)));
    CHECK(product_matches(f97, Integer(97)));
    CHECK(product_matches(f1001, Integer(1001)));
}

TEST_CASE("Integer factorization returns expected number of factors in simple cases") {
    auto f84 = factorize(Integer(84));
    auto f97 = factorize(Integer(97));

    CHECK(f84.factors.size() == 4);
    CHECK(f97.factors.size() == 1);
    CHECK(f97.factors[0] == Integer(97));
}

TEST_CASE("GF(5) arithmetic works correctly") {
    using F5 = GFp<5>;

    F5 a(7);
    F5 b(4);

    CHECK(a == F5(2));
    CHECK(a + b == F5(1));
    CHECK(a - b == F5(3));
    CHECK(a * b == F5(3));
    CHECK(b / b == F5(1));
    CHECK(b.inverse() * b == F5(1));
}

TEST_CASE("GF(2) arithmetic works correctly") {
    using F2 = GFp<2>;

    F2 a(1);
    F2 b(1);

    CHECK(a + b == F2(0));
    CHECK(a - b == F2(0));
    CHECK(a * b == F2(1));
    CHECK(a / b == F2(1));
}

TEST_CASE("Rational arithmetic works correctly") {
    Rational a(1, 2);
    Rational b(1, 3);

    CHECK(a + b == Rational(5, 6));
    CHECK(a - b == Rational(1, 6));
    CHECK(a * b == Rational(1, 6));
    CHECK(a / b == Rational(3, 2));
    CHECK(Rational(2, 4) == Rational(1, 2));
    CHECK(Rational(-2, -4) == Rational(1, 2));
    CHECK(Rational(2, -4) == Rational(-1, 2));
}

TEST_CASE("Polynomial division over GF(2) reconstructs dividend") {
    using F2 = GFp<2>;
    using Poly = Polynomial<F2>;

    Poly p{F2(1), F2(1), F2(0), F2(1)};
    Poly q{F2(1), F2(0), F2(1)};

    auto div = divide(p, q);
    bool remainder_ok =
        (div.remainder == Poly::zero()) ||
        (norm(div.remainder) < norm(q));

    CHECK(p == q * div.quotient + div.remainder);
    CHECK(remainder_ok);
}

TEST_CASE("Polynomial gcd over GF(2) works") {
    using F2 = GFp<2>;
    using Poly = Polynomial<F2>;

    Poly p{F2(1), F2(1), F2(0), F2(1)};
    Poly q{F2(1), F2(0), F2(1)};

    CHECK(gcd(p, q) == Poly{F2(1)});
}

TEST_CASE("Extended gcd satisfies Bezout identity for GF(2) polynomials") {
    using F2 = GFp<2>;
    using Poly = Polynomial<F2>;

    Poly p{F2(1), F2(1), F2(0), F2(1)};
    Poly q{F2(1), F2(0), F2(1)};

    auto r = extended_gcd(p, q);

    CHECK(r.gcd == p * r.x + q * r.y);
}

TEST_CASE("Polynomial irreducibility over GF(2) distinguishes simple examples") {
    using F2 = GFp<2>;
    using Poly = Polynomial<F2>;

    Poly irreducible{F2(1), F2(1), F2(1)};
    Poly reducible{F2(1), F2(0), F2(1)};

    CHECK(is_irreducible<2>(irreducible));
    CHECK_FALSE(is_irreducible<2>(reducible));
}

TEST_CASE("Polynomial factorization over GF(2) preserves product") {
    using F2 = GFp<2>;
    using Poly = Polynomial<F2>;

    Poly f1{F2(1), F2(0), F2(1)};
    Poly f2{F2(1), F2(1), F2(0), F2(1)};

    auto fac1 = factorize<2>(f1);
    auto fac2 = factorize<2>(f2);

    CHECK(product_matches(fac1, f1));
    CHECK(product_matches(fac2, f2));
}

TEST_CASE("Polynomial irreducibility over GF(5) works on simple examples") {
    using F5 = GFp<5>;
    using Poly = Polynomial<F5>;

    Poly linear{F5(1), F5(1)};
    Poly quadratic{F5(2), F5(0), F5(1)};

    CHECK(is_irreducible<5>(linear));
    CHECK(product_matches(factorize<5>(quadratic), quadratic));
}

TEST_CASE("Polynomial division over rationals matches known example") {
    using Q = Rational;
    using PolyQ = Polynomial<Q>;

    PolyQ a{Q(1), Q(1), Q(1), Q(1), Q(1), Q(1)};
    PolyQ b{Q(2), Q(0), Q(1)};

    PolyQ expected_q{Q(-1), Q(-1), Q(1), Q(1)};
    PolyQ expected_r{Q(3), Q(3)};

    auto div = divide(a, b);

    bool remainder_ok =
        (div.remainder == PolyQ::zero()) ||
        (norm(div.remainder) < norm(b));

    CHECK(div.quotient == expected_q);
    CHECK(div.remainder == expected_r);
    CHECK(a == b * div.quotient + div.remainder);
    CHECK(remainder_ok);
}

TEST_CASE("Validation helpers work for integer dataset") {
    std::vector<Integer> values{
        Integer(-10), Integer(-3), Integer(-1),
        Integer(0), Integer(1), Integer(2), Integer(7)
    };

    CHECK(check_division_properties(values));
}

TEST_CASE("Validation helpers check reconstruction and remainder norm") {
    CHECK(check_reconstruction(Integer(252), Integer(105)));
    CHECK(check_remainder_norm(Integer(252), Integer(105)));

    using F2 = GFp<2>;
    using Poly = Polynomial<F2>;

    Poly p{F2(1), F2(1), F2(0), F2(1)};
    Poly q{F2(1), F2(0), F2(1)};

    CHECK(check_reconstruction(p, q));
    CHECK(check_remainder_norm(p, q));
}