// Tests of monomials and monomial orders (examples of Cox, Little, O'Shea, ch. 2, par. 2).

#include <doctest/doctest.h>

#include <random>

#include "algebra/algebra.hpp"

using namespace algebra;

namespace {
using M = DynMonomial;
template<typename O>
bool greater(const M& a, const M& b) { return O{}(a, b) > 0; }
}  // namespace

TEST_SUITE("monomials") {

TEST_CASE("monomial arithmetic") {
    M a{1, 2, 0}, b{0, 1, 3};
    CHECK((a * b) == M{1, 3, 3});
    CHECK((a * b).degree() == 7);
    CHECK(lcm(a, b) == M{1, 2, 3});
    CHECK(gcd(a, b) == M{0, 1});
    CHECK(M{0, 1}.divides(a));
    CHECK_FALSE(b.divides(a));
    CHECK(a / M{1} == M{0, 2});
    CHECK((M{0, 0, 0} == M::one()));   // trailing zeros are not stored
    CHECK(M{2, 0}.size() == 1);

    using S = StaticMonomial<3>;
    S c{1, 2, 0}, d{0, 1, 3};
    CHECK((c * d) == S{1, 3, 3});
    CHECK(lcm(c, d) == S{1, 2, 3});
    CHECK(S::variable(2, 5).degree() == 5);
    CHECK_THROWS(S::variable(3));
    CHECK(c.to_string() == "x1*x2^2");
}

TEST_CASE("lex order (Cox, ch. 2, par. 2, Example 2)") {
    CHECK(greater<Lex>(M{1, 2, 0}, M{0, 3, 4}));
    CHECK(greater<Lex>(M{3, 2, 4}, M{3, 2, 1}));
    CHECK(greater<Lex>(M{1}, M{0, 5}));   // x > y^5
}

TEST_CASE("grlex order (Example 4)") {
    CHECK(greater<GrLex>(M{1, 2, 3}, M{3, 2, 0}));
    CHECK(greater<GrLex>(M{1, 2, 4}, M{1, 1, 5}));
    CHECK(greater<GrLex>(M{0, 5}, M{1}));
}

TEST_CASE("grevlex order (Example 6)") {
    CHECK(greater<GRevLex>(M{4, 7, 1}, M{4, 2, 3}));
    CHECK(greater<GRevLex>(M{1, 5, 2}, M{4, 1, 3}));
    CHECK(greater<GRevLex>(M{1, 1, 0}, M{1, 0, 1}));  // xy > xz
}

TEST_CASE("terms of f = 4xy^2z + 4z^2 - 5x^3 + 7x^2z^2 in the three orders") {
    std::vector<std::string> names{"x", "y", "z"};
    PolynomialRing<Rational, Lex> lex{"x", "y", "z"};
    PolynomialRing<Rational, GrLex> grlex{"x", "y", "z"};
    PolynomialRing<Rational, GRevLex> grevlex{"x", "y", "z"};
    const char* f = "4*x*y^2*z + 4*z^2 - 5*x^3 + 7*x^2*z^2";
    CHECK(lex.to_string(lex(f)) == "-5*x^3 + 7*x^2*z^2 + 4*x*y^2*z + 4*z^2");
    CHECK(grlex.to_string(grlex(f)) == "7*x^2*z^2 + 4*x*y^2*z - 5*x^3 + 4*z^2");
    CHECK(grevlex.to_string(grevlex(f)) == "4*x*y^2*z + 7*x^2*z^2 - 5*x^3 + 4*z^2");
}

TEST_CASE("block order eliminates the first block") {
    using E = EliminationOrder<1>;
    // anything with x beats anything without x
    CHECK(greater<E>(M{1}, M{0, 10, 10}));
    CHECK(greater<E>(M{1, 0, 0}, M{0, 3}));
    // inside a block: grevlex
    CHECK(greater<E>(M{0, 1, 1}, M{0, 0, 2}));
    CHECK(greater<E>(M{2, 0, 1}, M{2, 1}) == greater<GRevLex>(M{0, 0, 1}, M{0, 1}));
}

TEST_CASE_TEMPLATE("monomial orders are total, multiplicative and refine divisibility", O, Lex, GrLex, GRevLex,
                   EliminationOrder<2>, BlockOrder<1, Lex, GrLex>) {
    std::mt19937_64 rng(7);
    std::uniform_int_distribution<exponent_t> e(0, 4);
    auto rnd = [&] { return M{e(rng), e(rng), e(rng), e(rng)}; };
    for (int it = 0; it < 500; ++it) {
        M a = rnd(), b = rnd(), c = rnd();
        auto ab = O{}(a, b);
        CHECK((ab == 0) == (a == b));                        // antisymmetry/totality
        CHECK(O{}(b, a) == (0 <=> ab));                      // a < b <=> b > a
        CHECK(O{}(a * c, b * c) == ab);                      // multiplicativity
        if (a.divides(b)) CHECK((O{}(a, b) <= 0));           // well-ordering consequence: x^a | x^b => a <= b
        if (ab < 0 && O{}(b, c) < 0) CHECK((O{}(a, c) < 0)); // transitivity
        // the two monomial representations are compared identically
        using S = StaticMonomial<4>;
        CHECK(O{}(S::from_exponents(a.exponents()), S::from_exponents(b.exponents())) == ab);
    }
}

}
