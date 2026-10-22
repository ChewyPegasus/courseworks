// Tests of S-polynomials, reductions and Buchberger's criterion
// (examples of Cox, Little, O'Shea, ch. 2, par. 6-7).

#include <doctest/doctest.h>

#include <random>

#include "algebra/algebra.hpp"
#include "algebra/poly/random.hpp"

using namespace algebra;

TEST_SUITE("s-polynomials") {

TEST_CASE("S-polynomial (Cox, ch. 2, par. 6)") {
    PolynomialRing<Rational, GrLex> R{"x", "y"};
    auto f = R("x^3*y^2 - x^2*y^3 + x");
    auto g = R("3*x^4*y + y^2");
    CHECK(s_polynomial(f, g) == R("-x^3*y^3 + x^2 - 1/3*y^3"));
    CHECK(s_polynomial(f, f).is_zero());
    CHECK(s_polynomial(g, f) == -s_polynomial(f, g));
}

TEST_CASE("twisted cubic: {y - x^2, z - x^3} is a Groebner basis for lex y > z > x") {
    PolynomialRing<Rational, Lex> R{"y", "z", "x"};
    auto G = R({"y - x^2", "z - x^3"});
    CHECK(is_groebner_basis(std::span<const decltype(G)::value_type>(G)));
    // the S-polynomial is -z x^2 + y x^3 and reduces to zero
    CHECK(s_polynomial(G[0], G[1]) == R("-x^2*z + x^3*y"));
    // ideal membership: y^3 - z^2 is in I, y*z - x^5 is in I, y + z is not
    std::span<const decltype(G)::value_type> GS(G);
    CHECK(reduce(R("y^3 - z^2"), GS).is_zero());
    CHECK(reduce(R("y*z - x^5"), GS).is_zero());
    CHECK(reduce(R("y + z"), GS) == R("x^3 + x^2"));
}

TEST_CASE("{x^3 - 2xy, x^2y - 2y^2 + x} is not a Groebner basis (Cox, ch. 2, par. 7)") {
    PolynomialRing<Rational, GrLex> R{"x", "y"};
    using P = PolynomialRing<Rational, GrLex>::poly_type;
    std::vector<P> F = R({"x^3 - 2*x*y", "x^2*y - 2*y^2 + x"});
    CHECK_FALSE(is_groebner_basis(std::span<const P>(F)));
    auto bad = buchberger_counterexample(std::span<const P>(F));
    REQUIRE(bad.has_value());
    CHECK(reduce(s_polynomial(F[0], F[1]), std::span<const P>(F)) == R("-x^2"));
    // x^2 lies in the ideal but its remainder modulo F is not zero
    CHECK(R("x^2") == R("x") * F[1] - R("y") * F[0]);
    // the reduced Groebner basis of this ideal
    std::vector<P> G = R({"x^2", "x*y", "y^2 - 1/2*x"});
    CHECK(is_groebner_basis(std::span<const P>(G)));
    for (const auto& f : F) CHECK(reduce(f, std::span<const P>(G)).is_zero());
    CHECK(reduce(R("x^2"), std::span<const P>(G)).is_zero());
}

TEST_CASE("the simplest Buchberger completion from the building blocks") {
    PolynomialRing<Rational, GrLex> R{"x", "y"};
    using P = PolynomialRing<Rational, GrLex>::poly_type;
    std::vector<P> G = R({"x^3 - 2*x*y", "x^2*y - 2*y^2 + x"});
    while (auto pair = buchberger_counterexample(std::span<const P>(G))) {
        auto [i, j] = *pair;
        G.push_back(reduce(s_polynomial(G[i], G[j]), std::span<const P>(G)));
    }
    CHECK(G.size() == 5);
    CHECK(is_groebner_basis(std::span<const P>(G)));
    // the same ideal as the reduced basis {x^2, xy, y^2 - x/2}
    std::vector<P> reduced = R({"x^2", "x*y", "y^2 - 1/2*x"});
    for (const auto& g : G) CHECK(reduce(g, std::span<const P>(reduced)).is_zero());
    for (const auto& g : reduced) CHECK(reduce(g, std::span<const P>(G)).is_zero());
}

TEST_CASE("product criterion: coprime leading monomials give zero remainder") {
    using P = Polynomial<GFp<101>, GRevLex>;
    std::mt19937_64 rng(31);
    int checked = 0;
    for (int it = 0; it < 5000 && checked < 40; ++it) {
        P f = random_polynomial<P>(rng, 4, 5, 4), g = random_polynomial<P>(rng, 4, 5, 4);
        if (f.is_zero() || g.is_zero() || !leading_monomials_coprime(f, g)) continue;
        std::vector<P> fg{f, g};
        CHECK(reduce(s_polynomial(f, g), std::span<const P>(fg)).is_zero());
        ++checked;
    }
    CHECK(checked >= 20);
}

TEST_CASE("top reduction stops at an irreducible leading term") {
    PolynomialRing<Rational, Lex> R{"x", "y"};
    using P = PolynomialRing<Rational, Lex>::poly_type;
    std::vector<P> F = R({"x*y - 1", "y^2 - 1"});
    std::span<const P> FS(F);
    auto t = top_reduce(R("x^2*y + x*y^2 + y^2"), FS);
    CHECK(t == R("x + y^2 + y"));  // after x^2y -> x and xy^2 -> y, LT(t) = x is irreducible
    ReductionStats st;
    auto r = reduce(R("x^2*y + x*y^2 + y^2"), FS, &st);
    CHECK(r == R("x + y + 1"));
    CHECK(st.reduction_steps == 3);
    CHECK(st.remainder_terms == 3);
}

TEST_CASE("division examples of the coursework text (Cox, ch. 2, par. 3)") {
    PolynomialRing<Rational, Lex> R{"x", "y"};
    auto [q, r] = divide(R("x^2*y + x*y^2 + y^2"), {R("x*y - 1"), R("y^2 - 1")});
    REQUIRE(q.size() == 2);
    CHECK(q[0] == R("x + y"));
    CHECK(q[1] == R("1"));
    CHECK(r == R("x + y + 1"));
    CHECK(reduce(R("x^2*y + x*y^2 + y^2"), {R("y^2 - 1"), R("x*y - 1")}) == R("2*x + 1"));
    CHECK(top_reduce(R("x^2*y + x*y^2 + y^2"), {R("x*y - 1"), R("y^2 - 1")}) == R("x + y^2 + y"));
}

TEST_CASE("generic algorithms accept other coefficient fields") {
    // rational function coefficients: Q(t)[x, y]
    using K = Fraction<UPoly<Rational>>;
    using P = Polynomial<K, Lex>;
    P x = P::variable(0), y = P::variable(1);
    K t(UPoly<Rational>::x());
    P f = x * y - P(t), g = y * y - P(K(1));
    P s = s_polynomial(f, g);  // y*f - x*g = x - t*y
    CHECK(s == x - P(t) * y);
    CHECK(reduce(P(t) * f, {f, g}).is_zero());
}

}
