// Tests of sparse multivariate polynomials.

#include <doctest/doctest.h>

#include <random>

#include "algebra/algebra.hpp"
#include "algebra/poly/random.hpp"

using namespace algebra;

TEST_SUITE("multivariate") {

TEST_CASE("construction, leading term and access") {
    PolynomialRing<Rational, Lex> R{"x", "y", "z"};
    auto [x, y, z] = R.vars<3>();
    auto f = 4 * x * y * y * z + 4 * z * z - 5 * x * x * x + 7 * x * x * z * z;
    CHECK(f.size() == 4);
    CHECK(f.leading_monomial() == DynMonomial{3});
    CHECK(f.leading_coefficient() == -5);
    CHECK(f.multidegree() == DynMonomial{3, 0, 0});
    CHECK(f.total_degree() == 4);
    CHECK(f.degree(2) == 2);
    CHECK(f.nvars() == 3);
    CHECK(f[2, 0, 2] == 7);       // C++23 multidimensional subscript
    CHECK(f[1, 1, 1] == 0);
    CHECK_THROWS(R.parse("0").value().leading_term());
}

TEST_CASE_TEMPLATE("ring axioms on random polynomials", R, Rational, Integer, GFp<7>) {
    using P = Polynomial<R>;
    std::mt19937_64 rng(11);
    std::vector<P> sample;
    for (int i = 0; i < 6; ++i) sample.push_back(random_polynomial<P>(rng, 3, 4, 3));
    sample.push_back(P());
    sample.push_back(P::one());
    for (const auto& r : RingAxiomValidator(sample).validate_all()) {
        INFO(r.axiom_name);
        CHECK(r.passed);
    }
}

TEST_CASE_TEMPLATE("the three multiplication algorithms agree", P, Polynomial<Rational>, Polynomial<GFp<101>, Lex>,
                   Polynomial<Integer, GrLex, StaticMonomial<4>>, Polynomial<GFp<2>, GRevLex, StaticMonomial<3>>,
                   Polynomial<GFp<101>, GRevLex, PackedMonomial<3, GRevLex, 12>>,
                   Polynomial<Rational, Lex, PackedMonomial<3, Lex, 16>>) {
    std::mt19937_64 rng(12);
    for (int it = 0; it < 30; ++it) {
        P f = random_polynomial<P>(rng, 3, 1 + it, 6);
        P g = random_polynomial<P>(rng, 3, 1 + 2 * it % 17, 6);
        P h = P::multiply_heap(f, g);
        CHECK(h == P::multiply_sort(f, g));
        CHECK(h == P::multiply_merge(f, g));
        CHECK(h == P::multiply_heap(g, f));
        CHECK(h == P::multiply_chained(f, g));
        CHECK(h == P::multiply_chained(g, f));
        auto arr = P::multiply_array(f, g, std::size_t(1) << 20);
        REQUIRE(arr.has_value());
        CHECK(h == *arr);
        auto flat = P::multiply_array_flat(f, g, std::size_t(1) << 20);
        REQUIRE(flat.has_value());
        CHECK(h == *flat);
        CHECK(h == f * g);
        if constexpr (P::chunked_order) {
            auto chunked = P::multiply_array_chunked(f, g, std::size_t(1) << 20);
            if (!(f.is_constant() && g.is_constant())) {
                REQUIRE(chunked.has_value());
                CHECK(h == *chunked);
            }
        }
        if (!f.is_zero() && !g.is_zero() && !(f.is_constant() && g.is_constant()))
            CHECK_FALSE(P::multiply_array(f, g, 1).has_value());  // the array would be too large
    }
    // dense case, where chains actually form: (1 + x + y + z)^k
    P s = P::one() + P::variable(0) + P::variable(1) + P::variable(2);
    P d = s;
    for (int k = 2; k <= 6; ++k) {
        P next = P::multiply_chained(d, s);
        CHECK(next == P::multiply_sort(d, s));
        CHECK(P::multiply_chained(d, d) == P::multiply_merge(d, d));
        d = next;
    }
}

TEST_CASE("array multiplication: raw machine path and its fallback") {
    using P = Polynomial<Integer, GRevLex, PackedMonomial<3, GRevLex, 12>>;
    std::mt19937_64 rng(16);
    auto with_coefficients = [&](long long bound, Integer big) {
        P f = random_polynomial<P>(rng, 3, 60, 6, RandomCoefficient<Integer>{bound});
        P g = random_polynomial<P>(rng, 3, 60, 6, RandomCoefficient<Integer>{bound});
        if (!big.is_zero()) f += P(big, P::monomial_type::variable(0, 3));
        return std::pair{f, g};
    };
    // small coefficients: raw __int128 path; near int64 limits: still raw;
    // big coefficients: fallback to the Accumulator path
    for (auto [bound, big] : {std::pair{100LL, Integer(0)}, std::pair{4000000000000000000LL, Integer(0)},
                              std::pair{1000LL, Integer("123456789012345678901234567890")}}) {
        auto [f, g] = with_coefficients(bound, big);
        CHECK(*P::multiply_array(f, g, 1u << 20) == P::multiply_sort(f, g));
        CHECK(f * g == P::multiply_sort(f, g));
    }
    // GF(p) close to 2^32: (N-1)^2 * count overflows 2^64, accumulator path
    using F = Polynomial<Zmod<4294967291ULL>, GRevLex, PackedMonomial<3, GRevLex, 12>>;
    F a = random_polynomial<F>(rng, 3, 80, 6), b = random_polynomial<F>(rng, 3, 80, 6);
    CHECK(*F::multiply_array(a, b, 1u << 20) == F::multiply_sort(a, b));
}

TEST_CASE("Frobenius: (x + y)^p = x^p + y^p in characteristic p") {
    using P = Polynomial<GFp<7>>;
    P x = P::variable(0), y = P::variable(1);
    CHECK(pow(x + y, 7) == pow(x, 7) + pow(y, 7));
    using PQ = Polynomial<Rational>;
    CHECK(pow(PQ::variable(0) + PQ::variable(1), 7).size() == 8);
}

TEST_CASE("division algorithm: examples of Cox, Little, O'Shea (ch. 2, par. 3)") {
    PolynomialRing<Rational, Lex> R{"x", "y"};
    // Example 1
    auto d1 = divide(R("x*y^2 + 1"), {R("x*y + 1"), R("y + 1")});
    CHECK(d1.quotients[0] == R("y"));
    CHECK(d1.quotients[1] == R("-1"));
    CHECK(d1.remainder == R("2"));
    // Example 2
    auto d2 = divide(R("x^2*y + x*y^2 + y^2"), {R("x*y - 1"), R("y^2 - 1")});
    CHECK(d2.quotients[0] == R("x + y"));
    CHECK(d2.quotients[1] == R("1"));
    CHECK(d2.remainder == R("x + y + 1"));
    // Example 4: the remainder depends on the order of the divisors
    auto d3 = divide(R("x^2*y + x*y^2 + y^2"), {R("y^2 - 1"), R("x*y - 1")});
    CHECK(d3.quotients[0] == R("x + 1"));
    CHECK(d3.quotients[1] == R("x"));
    CHECK(d3.remainder == R("2*x + 1"));
    // Example 5: f is in the ideal, but the remainder is non-zero for one order of divisors
    auto d4 = divide(R("x*y^2 - x"), {R("x*y + 1"), R("y^2 - 1")});
    CHECK(d4.remainder == R("-x - y"));
    auto d5 = divide(R("x*y^2 - x"), {R("y^2 - 1"), R("x*y + 1")});
    CHECK(d5.remainder.is_zero());
}

TEST_CASE_TEMPLATE("division identity on random input", P, Polynomial<GFp<101>, Lex>, Polynomial<GFp<101>, GrLex>,
                   Polynomial<GFp<101>, GRevLex>, Polynomial<GFp<101>, GRevLex, PackedMonomial<3, GRevLex, 12>>,
                   Polynomial<GFp<101>, Lex, PackedMonomial<3, Lex, 12>>) {
    using O = typename P::order_type;
    std::mt19937_64 rng(13);
    for (int it = 0; it < 40; ++it) {
        P f = random_polynomial<P>(rng, 3, 25, 8);
        std::vector<P> F;
        for (int k = 0; k < 1 + it % 4; ++k) F.push_back(random_polynomial<P>(rng, 3, 4, 4));
        auto [qs, r] = divide(f, std::span<const P>(F));
        P sum = r;
        for (std::size_t i = 0; i < F.size(); ++i) {
            sum += qs[i] * F[i];
            // multideg(q_i f_i) <= multideg(f)
            if (!qs[i].is_zero()) CHECK((O{}((qs[i] * F[i]).leading_monomial(), f.leading_monomial()) <= 0));
        }
        CHECK(sum == f);
        for (const auto& t : r.terms())
            for (const auto& g : F)
                if (!g.is_zero()) CHECK_FALSE(g.leading_monomial().divides(t.monomial));
        CHECK(reduce(f, std::span<const P>(F)) == r);
        // geobucket and merging dividends perform exactly the same division
        auto merged = divide_merging(f, std::span<const P>(F));
        CHECK(merged.remainder == r);
        CHECK(merged.quotients == qs);
        CHECK(reduce_merging(f, std::span<const P>(F)) == r);
    }
}

TEST_CASE("geobucket equals the plain sum, with cancellations") {
    using P = Polynomial<GFp<101>, GRevLex, PackedMonomial<3, GRevLex, 12>>;
    using M = P::monomial_type;
    std::mt19937_64 rng(15);
    std::uniform_int_distribution<int> pick(0, 9);
    for (int it = 0; it < 30; ++it) {
        P start = random_polynomial<P>(rng, 3, 300, 10);
        Geobucket<P> gb(start);
        P plain = start;
        std::vector<P> pieces;
        for (int k = 0; k < 10; ++k) pieces.push_back(random_polynomial<P>(rng, 3, 2 + 40 * k, 8));
        for (int step = 0; step < 200; ++step) {
            const P& g = pieces[static_cast<std::size_t>(pick(rng))];
            GFp<101> c(pick(rng) - 5);
            M m = M::variable(static_cast<std::size_t>(pick(rng) % 3), static_cast<exponent_t>(pick(rng) % 3));
            gb.add_scaled(g, c, m);
            plain.add_scaled(g, c, m);
            if (step % 7 == 0 && !plain.is_zero()) {  // cancel the current leading term
                const auto* lt = gb.leading_term();
                REQUIRE(lt != nullptr);
                CHECK(lt->monomial == plain.leading_monomial());
                CHECK(lt->coefficient == plain.leading_coefficient());
                P t = P::term(lt->coefficient, lt->monomial);
                gb.add_scaled(t, GFp<101>(-1), M::one());
                plain -= t;
            }
        }
        CHECK(std::move(gb).to_polynomial() == plain);
    }
}

TEST_CASE("exact division, substitution, derivative, homogenization") {
    PolynomialRing<Integer> R{"x", "y", "z"};
    auto f = R("x^2 - y^2"), g = R("x + y");
    CHECK(f.exact_div(g) == R("x - y"));
    CHECK_THROWS(R("x^2 + y^2").exact_div(g));
    CHECK(substitute(R("x^2 + y"), 0, R("y + z")) == R("y^2 + 2*y*z + z^2 + y"));
    CHECK(derivative(R("x^3*y + 2*x*y^2 + 5"), 0) == R("3*x^2*y + 2*y^2"));
    CHECK(derivative(R("x^3*y + 2*x*y^2 + 5"), 1) == R("x^3 + 4*x*y"));
    auto h = homogenize(R("x^3 + x*y + 1"), 2);
    CHECK(h == R("x^3 + x*y*z + z^3"));
    CHECK(is_homogeneous(h));
    CHECK_FALSE(is_homogeneous(R("x + 1")));
}

TEST_CASE("evaluation and conversion to univariate polynomials") {
    PolynomialRing<Rational> R{"x", "y"};
    auto f = R("x^2*y + 3*x - y^3");
    CHECK(evaluate<Rational>(f, {Rational(2), Rational(1, 2)}) == Rational(2) + 6 - Rational(1, 8));
    auto u = to_univariate(f, 0);  // (y) x^2 + 3 x + (-y^3)
    CHECK(u.degree() == 2);
    CHECK(u.coeff(2) == R("y"));
    CHECK(u.coeff(0) == R("-y^3"));
    CHECK(from_univariate(u, 0) == f);
}

TEST_CASE("resultant eliminates a variable") {
    PolynomialRing<Integer> R{"x", "y"};
    // circle and parabola: res_x(x^2 + y^2 - 1, y - x^2) = (y^2 + y - 1)^2
    auto r = resultant(R("x^2 + y^2 - 1"), R("y - x^2"), 0);
    CHECK(r == pow(R("y^2 + y - 1"), 2));
}

TEST_CASE("order and representation conversions") {
    std::mt19937_64 rng(14);
    using P = Polynomial<Rational, Lex>;
    P f = random_polynomial<P>(rng, 4, 20, 6);
    auto g = f.with_order<GRevLex>();
    CHECK(g.size() == f.size());
    CHECK(g.with_order<Lex>() == f);
    auto s = f.with_monomial<StaticMonomial<4>>();
    CHECK(s.with_monomial<DynMonomial>() == f);
    CHECK(s.to_string() == f.to_string());
}

TEST_CASE("polynomials over polynomials: R[x][y]") {
    using Inner = Polynomial<Rational>;
    using Outer = Polynomial<Inner>;
    Outer y = Outer::variable(0);
    Inner x = Inner::variable(0);
    Outer f = Outer(x + Inner(Rational(1))) * y + Outer(x);
    CHECK((f * f).size() == 3);
    CHECK(f.to_string() == "(x1 + 1)*x1 + x1");
}

}

// The chunked array emits the terms directly in the monomial order: compare it
// with the sort method on dense and sparse data in every supported order and
// representation, with 1..5 variables and variables missing from one operand.
TEST_CASE_TEMPLATE("chunked array multiplication agrees with sorting", P, Polynomial<GFp<1000003>, GRevLex>,
                   Polynomial<GFp<1000003>, GrLex>, Polynomial<GFp<1000003>, Lex>,
                   Polynomial<Integer, GRevLex, StaticMonomial<5>>, Polynomial<Integer, Lex, StaticMonomial<5>>,
                   Polynomial<Rational, GrLex, StaticMonomial<5>>,
                   Polynomial<GFp<101>, GRevLex, PackedMonomial<5, GRevLex, 12>>,
                   Polynomial<Integer, GrLex, PackedMonomial<5, GrLex, 12>>,
                   Polynomial<Integer, Lex, PackedMonomial<5, Lex, 12>>) {
    std::mt19937_64 rng(31);
    for (std::size_t nv = 1; nv <= 5; ++nv) {
        // dense: (1 + x_1 + ... + x_nv)^k times a random polynomial
        P s = P::one();
        for (std::size_t i = 0; i < nv; ++i) s += P::variable(i);
        P d = pow(s, 4);
        for (int it = 0; it < 6; ++it) {
            P r = random_polynomial<P>(rng, nv, 5 + 9 * it, 5);
            P q = random_polynomial<P>(rng, nv > 1 ? nv - 1 : 1, 3 + 7 * it, 4);  // fewer variables
            for (const auto& [x, y] : {std::pair{d, r}, std::pair{r, d}, std::pair{r, q}, std::pair{q, d}, std::pair{d, d}}) {
                auto c = P::multiply_array_chunked(x, y, std::size_t(1) << 24);
                if (x.is_zero() || y.is_zero() || !(x.is_constant() && y.is_constant())) {
                    REQUIRE(c.has_value());
                    CHECK(*c == P::multiply_sort(x, y));
                }
            }
        }
        if (nv >= 2) CHECK_FALSE(P::multiply_array_chunked(d, d, 1).has_value());  // too much work
    }
}

TEST_CASE("chunked array: narrow, wide and generic cells, chosen per degree") {
    using P = Polynomial<Integer, GRevLex, PackedMonomial<3, GRevLex, 12>>;
    using M = P::monomial_type;
    std::mt19937_64 rng(17);
    P s = P::one() + P::variable(0) + P::variable(1) + P::variable(2);
    for (long long bound : {10LL, 3000000000LL, 4000000000000000000LL}) {   // narrow, wide, wide at the int64 limit
        P f = pow(s, 5) + random_polynomial<P>(rng, 3, 50, 5, RandomCoefficient<Integer>{bound});
        P g = pow(s, 4) + random_polynomial<P>(rng, 3, 50, 5, RandomCoefficient<Integer>{bound});
        CHECK(*P::multiply_array_chunked(f, g, 1u << 24) == P::multiply_sort(f, g));
        CHECK(f * g == P::multiply_sort(f, g));
        // only the degree-7 part gets large coefficients: the keys mix the kinds of cells
        P h = f + P(Integer(bound) * Integer(bound), M::variable(1, 7)) + P(Integer("123456789012345678901234567890"), M::variable(2, 9));
        CHECK(*P::multiply_array_chunked(h, g, 1u << 24) == P::multiply_sort(h, g));
        P u = f + P(Integer(-bound), M::variable(1, 7));
        CHECK(*P::multiply_array_chunked(u, -g, 1u << 24) == P::multiply_sort(u, -g));
    }
    // cancellation to zero inside a cell: (x - y)(x + y) = x^2 - y^2
    P x = P::variable(0), y = P::variable(1);
    CHECK(*P::multiply_array_chunked(x - y, x + y, 1u << 10) == x * x - y * y);
    // GF(p) close to 2^32: the sums need 128 bits
    using F = Polynomial<Zmod<4294967291ULL>, GrLex, PackedMonomial<3, GrLex, 12>>;
    F a = random_polynomial<F>(rng, 3, 80, 6), b = random_polynomial<F>(rng, 3, 80, 6);
    CHECK(*F::multiply_array_chunked(a, b, 1u << 24) == F::multiply_sort(a, b));
    using L = Polynomial<Zmod<4294967291ULL>, Lex, PackedMonomial<3, Lex, 12>>;
    L la = random_polynomial<L>(rng, 3, 80, 6), lb = random_polynomial<L>(rng, 3, 80, 6);
    CHECK(*L::multiply_array_chunked(la, lb, 1u << 24) == L::multiply_sort(la, lb));
}
