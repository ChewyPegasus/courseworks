// Tests of the Groebner basis algorithms: the classic and improved Buchberger
// algorithms with all update procedures and strategies, F4, and applications.
// Every algorithm must return the same reduced Groebner basis.

#include <doctest/doctest.h>

#include <random>
#include <vector>

#include "algebra/algebra.hpp"
#include "algebra/poly/random.hpp"

using namespace algebra;

namespace {

// every combination of the improved algorithm, the classic algorithm and F4
template<typename P>
std::vector<std::vector<P>> all_bases(const std::vector<P>& F, bool with_classic = true) {
    std::vector<std::vector<P>> out;
    if (with_classic) out.push_back(buchberger_classic(F));
    out.push_back(buchberger<UpdateAll, NormalStrategy>(F));
    out.push_back(buchberger<UpdateBuchbergerCriteria, NormalStrategy>(F));
    out.push_back(buchberger<UpdateGebauerMoller, NormalStrategy>(F));
    out.push_back(buchberger<UpdateEx, NormalStrategy>(F));
    out.push_back(buchberger<UpdateAll, SugarStrategy>(F));
    out.push_back(buchberger<UpdateBuchbergerCriteria, SugarStrategy>(F));
    out.push_back(buchberger<UpdateGebauerMoller, SugarStrategy>(F));
    out.push_back(buchberger<UpdateEx, SugarStrategy>(F));
    out.push_back(buchberger<UpdateGebauerMoller, SugarInheritedStrategy>(F));
    out.push_back(f4(F));
    return out;
}

template<typename P>
void check_all_agree(const std::vector<P>& F, bool with_classic = true) {
    const auto bases = all_bases(F, with_classic);
    const auto& G = bases.front();
    CHECK(is_reduced_groebner_basis(std::span<const P>(G)));
    for (const P& f : F) CHECK(reduce(f, std::span<const P>(G)).is_zero());
    for (std::size_t k = 1; k < bases.size(); ++k) CHECK(bases[k] == G);
}

}  // namespace

TEST_SUITE("groebner") {

TEST_CASE("reduced basis of {x^3 - 2xy, x^2y - 2y^2 + x} (Cox, ch. 2, par. 7)") {
    PolynomialRing<Rational, GrLex> R{"x", "y"};
    using P = decltype(R)::poly_type;
    const std::vector<P> F = R({"x^3 - 2*x*y", "x^2*y - 2*y^2 + x"});
    const std::vector<P> expected = R({"y^2 - 1/2*x", "x*y", "x^2"});   // ascending leading monomials
    for (const auto& G : all_bases(F)) CHECK(G == expected);
}

TEST_CASE("twisted cubic and the ideal (1)") {
    PolynomialRing<Rational, Lex> R{"y", "z", "x"};
    using P = decltype(R)::poly_type;
    const std::vector<P> F = R({"y - x^2", "z - x^3"});
    for (const auto& G : all_bases(F)) CHECK(G == R({"z - x^3", "y - x^2"}));
    const std::vector<P> unit = R({"x*y - 1", "x"});
    for (const auto& G : all_bases(unit)) CHECK(G == R({"1"}));
    CHECK(f4(std::vector<P>{}).empty());
    CHECK(buchberger(std::vector<P>{R("0")}).empty());
}

TEST_CASE_TEMPLATE("all algorithms agree on random systems", P, Polynomial<GFp<32003>, GRevLex>,
                   Polynomial<GFp<32003>, Lex>, Polynomial<Rational, GrLex>, Polynomial<GFp<2>, GRevLex>,
                   Polynomial<GFp<101>, GRevLex, StaticMonomial<3>>,
                   Polynomial<GFp<32003>, GRevLex, PackedMonomial<3, GRevLex, 16>>) {
    std::mt19937_64 rng(2027);
    for (int it = 0; it < 12; ++it) {
        std::vector<P> F;
        const std::size_t count = 2 + it % 3;
        for (std::size_t k = 0; k < count; ++k)
            F.push_back(random_polynomial<P>(rng, 3, 2 + (it + k) % 4, 3, RandomCoefficient<typename P::coefficient_type>{9}));
        check_all_agree(F);
    }
}

TEST_CASE("cyclic and Katsura systems: agreement and the number of solutions") {
    using P = Polynomial<GFp<32003>, GRevLex>;
    for (std::size_t n : {3u, 4u}) check_all_agree(cyclic<P>(n), false);
    for (std::size_t n : {2u, 3u}) check_all_agree(katsura<P>(n), false);
    // Katsura-n has 2^n solutions, cyclic-5 has 70
    for (std::size_t n : {2u, 3u, 4u}) {
        const auto G = f4(katsura<P>(n));
        CHECK(is_zero_dimensional(std::span<const P>(G), n + 1));
        CHECK(quotient_dimension(std::span<const P>(G), n + 1) == (std::size_t(1) << n));
    }
    const auto C5 = f4(cyclic<P>(5));
    CHECK(quotient_dimension(std::span<const P>(C5), 5) == 70);
    CHECK(buchberger<UpdateEx, SugarStrategy>(cyclic<P>(5)) == C5);
    CHECK(buchberger<UpdateGebauerMoller, SugarStrategy>(cyclic<P>(5)) == C5);
    // cyclic-4 has infinitely many solutions
    const auto C4 = f4(cyclic<P>(4));
    CHECK_FALSE(is_zero_dimensional(std::span<const P>(C4), 4));
}

TEST_CASE("Katsura-3 over Q agrees with GF(p)") {
    using PQ = Polynomial<Rational, GRevLex>;
    check_all_agree(katsura<PQ>(3), false);
    const auto G = f4(katsura<PQ>(3));
    CHECK(quotient_dimension(std::span<const PQ>(G), 4) == 8);
}

TEST_CASE("criteria save work") {
    using P = Polynomial<GFp<32003>, GRevLex>;
    const auto F = katsura<P>(3);
    GroebnerStats all, gm, ex, classic;
    const auto G1 = buchberger<UpdateAll>(F, &all);
    const auto G2 = buchberger<UpdateGebauerMoller>(F, &gm);
    const auto G3 = buchberger<UpdateEx>(F, &ex);
    CHECK(G1 == G2);
    CHECK(G1 == G3);
    CHECK(gm.pairs_reduced < all.pairs_reduced);
    CHECK(ex.pairs_reduced < all.pairs_reduced);
    CHECK(all.zero_reductions > gm.zero_reductions);
    // the classic algorithm treats every pair again in every round (Katsura-2 only:
    // already on Katsura-3 it takes minutes)
    const auto F2 = katsura<P>(2);
    GroebnerStats all2;
    CHECK(buchberger_classic(F2, &classic) == buchberger<UpdateAll>(F2, &all2));
    CHECK(all2.pairs_reduced < classic.pairs_reduced);
    F4Stats fs;
    CHECK(f4(F, &fs) == G1);
    CHECK(fs.matrices > 0);
    CHECK(fs.rows >= fs.reducer_rows);
}

TEST_CASE("ideal membership, elimination, implicitization") {
    // the twisted cubic (t, t^2, t^3): eliminate t
    PolynomialRing<Rational, Lex> R{"t", "x", "y", "z"};
    using P = decltype(R)::poly_type;
    const auto G = buchberger(R({"x - t", "y - t^2", "z - t^3"}));
    const auto E = eliminate(std::span<const P>(G), 1);
    CHECK(E == R({"y^3 - z^2", "x*z - y^2", "x*y - z", "x^2 - y"}));
    CHECK(ideal_member(R("x^3 - z"), std::span<const P>(G)));
    CHECK_FALSE(ideal_member(R("x^3 - y"), std::span<const P>(G)));
}

TEST_CASE("solving zero-dimensional systems over Q and GF(p)") {
    PolynomialRing<Rational, Lex> R{"x", "y"};
    using P = decltype(R)::poly_type;
    const auto G = buchberger(R({"x^2 + y^2 - 5", "x - y - 1"}));
    const auto sols = solve_triangular(std::span<const P>(G), 2, rational_roots);
    REQUIRE(sols.size() == 2);
    for (const auto& s : sols) {
        CHECK(s[0] * s[0] + s[1] * s[1] == Rational(5));
        CHECK(s[0] - s[1] == Rational(1));
    }
    // over GF(7): x^2 + y^2 = 1, x = 2y has the solutions with 5 y^2 = 1, y^2 = 3: none;
    // x^2 + y^2 = 5, x = y + 1: (2, 1) and (-1, -2) = (6, 5)
    PolynomialRing<GFp<7>, Lex> S{"x", "y"};
    using Q = decltype(S)::poly_type;
    const auto H = buchberger(S({"x^2 + y^2 - 5", "x - y - 1"}));
    const auto sm = solve_triangular(std::span<const Q>(H), 2, roots_mod_p<7>);
    CHECK(sm.size() == 2);
    const auto none = buchberger(S({"x^2 + y^2 - 1", "x - 2*y"}));
    CHECK(solve_triangular(std::span<const Q>(none), 2, roots_mod_p<7>).empty());
    // Katsura-3 over GF(32003): every found point satisfies the system
    using K = Polynomial<GFp<32003>, Lex>;
    const auto F = katsura<K>(3);
    const auto GK = f4(F);
    const auto pts = solve_triangular(std::span<const K>(GK), 4, roots_mod_p<32003>);
    CHECK(!pts.empty());
    for (const auto& pt : pts)
        for (const auto& f : F) CHECK(is_zero(evaluate(f, std::span<const GFp<32003>>(pt))));
}

TEST_CASE("intersection of ideals and radical membership") {
    PolynomialRing<Rational, GRevLex> R{"x", "y"};
    using P = decltype(R)::poly_type;
    const auto I = R({"x^2", "y"});
    const auto J = R({"x", "y^2"});
    CHECK(ideal_intersection(std::span<const P>(I), std::span<const P>(J)) == R({"y^2", "x*y", "x^2"}));
    const auto X = R({"x"});
    const auto Y = R({"y"});
    CHECK(ideal_intersection(std::span<const P>(X), std::span<const P>(Y)) == R({"x*y"}));
    const auto sq = R({"x^2"});
    CHECK(radical_member(R("x"), std::span<const P>(sq)));
    const auto circle = R({"x^2 + y^2"});
    CHECK_FALSE(radical_member(R("x"), std::span<const P>(circle)));
    const auto cusp = R({"x^3 - y^2", "x^2"});
    CHECK(radical_member(R("y"), std::span<const P>(cusp)));
}

TEST_CASE("geometric theorem proving: the diagonals of a parallelogram bisect each other") {
    PolynomialRing<Rational, GRevLex> R{"x1", "x2", "u1", "u2", "u3", "y"};
    using P = decltype(R)::poly_type;
    // A = (0,0), B = (u1,0), C = (u2,u3), D = (u1+u2,u3); N = (x1,x2) is AD cap BC
    const auto h1 = R("x1*u3 - x2*(u1 + u2)");
    const auto h2 = R("(x1 - u1)*u3 - x2*(u2 - u1)");
    const auto g = R("2*x1*(u1 + u2) + 2*x2*u3 - (u1 + u2)^2 - u3^2");   // |AN| = |ND|
    const std::vector<P> H{h1, h2};
    CHECK_FALSE(radical_member(g, std::span<const P>(H)));   // false for degenerate parallelograms
    const std::vector<P> Hn{h1, h2, R("1 - y*u1*u3")};       // u1 u3 != 0
    CHECK(radical_member(g, std::span<const P>(Hn)));
    CHECK(radical_member(R("(x1 - u1)^2 + x2^2 - (x1 - u2)^2 - (x2 - u3)^2"), std::span<const P>(Hn)));
}

TEST_CASE("graph 3-colouring: K4 is not 3-colourable, C4 is") {
    // x_i^3 = 1 and x_i^2 + x_i x_j + x_j^2 = 0 on edges; no colouring iff the basis is {1}
    auto coloring = [](std::size_t n, const std::vector<std::pair<std::size_t, std::size_t>>& edges) {
        using P = Polynomial<Rational, GRevLex>;
        std::vector<P> F;
        for (std::size_t i = 0; i < n; ++i) F.push_back(P::variable(i) * P::variable(i) * P::variable(i) - P::one());
        for (auto [i, j] : edges) {
            P a = P::variable(i), b = P::variable(j);
            F.push_back(a * a + a * b + b * b);
        }
        return f4(F);
    };
    const auto K4 = coloring(4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}});
    REQUIRE(K4.size() == 1);
    CHECK(K4[0].leading_monomial().is_one());
    const auto C4 = coloring(4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
    CHECK_FALSE(C4.front().leading_monomial().is_one());
}

TEST_CASE("ModP: a prime field with a run-time modulus") {
    ModP::Scope scope(7);
    CHECK(ModP(3) * ModP(5) == ModP(1));
    CHECK(ModP(3).inverse() == ModP(5));
    CHECK(ModP(-1) == ModP(6));
    {
        ModP::Scope inner(2147483647);
        CHECK((ModP(2147483646) + ModP(5)).value() == 4);
    }
    CHECK(ModP::current_modulus() == 7);
    using P = Polynomial<ModP, GRevLex>;
    const auto G = f4(cyclic<P>(4));
    using Q = Polynomial<GFp<7>, GRevLex>;
    const auto H = f4(cyclic<Q>(4));
    REQUIRE(G.size() == H.size());
    for (std::size_t i = 0; i < G.size(); ++i) {
        REQUIRE(G[i].size() == H[i].size());
        for (std::size_t k = 0; k < G[i].size(); ++k) {
            CHECK(G[i].terms()[k].monomial == H[i].terms()[k].monomial);
            CHECK(G[i].terms()[k].coefficient.value() == H[i].terms()[k].coefficient.value());
        }
    }
    // a system large enough for the parallel paths: the thread-local modulus
    // must reach the pool workers (the interreduction runs one job per element)
    ModP::Scope big(32003);
    const auto Gp = f4(katsura<P>(6));
    using Q2 = Polynomial<GFp<32003>, GRevLex>;
    const auto Hp = f4(katsura<Q2>(6));
    REQUIRE(Gp.size() == Hp.size());
    for (std::size_t i = 0; i < Gp.size(); ++i) {
        REQUIRE(Gp[i].size() == Hp[i].size());
        for (std::size_t k = 0; k < Gp[i].size(); ++k) {
            CHECK(Gp[i].terms()[k].monomial == Hp[i].terms()[k].monomial);
            CHECK(Gp[i].terms()[k].coefficient.value() == Hp[i].terms()[k].coefficient.value());
        }
    }
}

TEST_CASE("rational reconstruction") {
    const Integer m = Integer(1000003) * Integer(1000033);
    for (auto [a, b] : {std::pair{3LL, 7LL}, {-22LL, 9LL}, {1LL, 1LL}, {0LL, 1LL}, {-1000LL, 333LL}}) {
        const Rational x{Integer(a), Integer(b)};
        // u = a b^{-1} mod m
        Integer u = (Integer(a) % m + m) % m;
        Integer binv(1);
        {
            Integer r0 = m, r1 = Integer(b), t0(0), t1(1);
            while (!is_zero(r1)) {
                Integer q = r0 / r1;
                Integer r2 = r0 - q * r1; r0 = r1; r1 = r2;
                Integer t2 = t0 - q * t1; t0 = t1; t1 = t2;
            }
            binv = (t0 % m + m) % m;
        }
        u = u * binv % m;
        Rational y;
        REQUIRE(detail::rational_reconstruction(u, m, y));
        CHECK(y == x);
    }
}

TEST_CASE("multi-modular algorithm over Q agrees with the exact computation") {
    using P = Polynomial<Rational, GRevLex>;
    for (const auto& F : {katsura<P>(3), katsura<P>(4), cyclic<P>(5)}) {
        ModularStats ms;
        const auto G = groebner_modular(F, &ms);
        CHECK(ms.verified);
        CHECK(ms.primes >= 2);
        CHECK(G == buchberger<UpdateGebauerMoller, SugarStrategy>(F));
    }
    // rational coefficients with large numerators and denominators
    PolynomialRing<Rational, Lex> R{"x", "y", "z"};
    const auto F = R({"3/7*x^2 - 11/5*y*z + 1", "x*y - 13/17*z^2", "y^2 - 2/3*x + 5*z"});
    CHECK(groebner_modular(F) == buchberger(F));
    // the answer does not depend on the number of threads, including on a
    // system whose F4 matrices are large enough for the parallel elimination
    const auto F6 = katsura<P>(6);
    const auto parallel = groebner_modular(F6, nullptr, false);
    const auto sequential = groebner_modular(F6, nullptr, false, 1);
    CHECK(parallel.size() == 41);
    CHECK(parallel == sequential);
}

TEST_CASE("integer strategy over Q agrees with the rational computation") {
    using P = Polynomial<Rational, GRevLex>;
    for (const auto& F : {katsura<P>(3), katsura<P>(4), cyclic<P>(5)}) {
        GroebnerStats sq, sz;
        const auto Gq = buchberger<UpdateGebauerMoller, SugarStrategy>(F, &sq);
        const auto Gz = buchberger_integer(F, &sz);
        CHECK(Gz == Gq);
        // the pair bookkeeping does not depend on the coefficient strategy
        CHECK(sz.pairs_created == sq.pairs_created);
        CHECK(sz.pairs_reduced == sq.pairs_reduced);
        CHECK(sz.zero_reductions == sq.zero_reductions);
    }
    PolynomialRing<Rational, Lex> R{"x", "y", "z"};
    const auto F = R({"3/7*x^2 - 11/5*y*z + 1", "x*y - 13/17*z^2", "y^2 - 2/3*x + 5*z"});
    CHECK(buchberger_integer(F) == buchberger(F));
    // with packed monomials (the configuration of the benchmarks over Q)
    using PP = Polynomial<Rational, GRevLex, PackedMonomial<8, GRevLex, 7>>;
    const auto Fp = katsura<PP>(4);
    const auto Gp = buchberger_integer(Fp);
    const auto Hp = groebner_modular(Fp);
    CHECK(Gp == Hp);
}

TEST_CASE("FGLM: change of order agrees with the direct lex computation") {
    using PG = Polynomial<GFp<32003>, GRevLex>;
    using PL = Polynomial<GFp<32003>, Lex>;
    for (std::size_t n : {2u, 3u}) {
        const auto G1 = f4(katsura<PG>(n));
        const auto G2 = fglm<Lex>(G1);
        std::vector<PL> direct;
        for (const auto& f : katsura<PL>(n)) direct.push_back(f);
        CHECK(G2 == buchberger<UpdateGebauerMoller, SugarStrategy>(direct));
    }
    {
        // katsura-4: the direct lex computation blows up (that is what FGLM
        // is for); the result is checked to be a reduced basis of the ideal
        const auto G1 = f4(katsura<PG>(4));
        const auto G2 = fglm<Lex>(G1);
        CHECK(G2.size() == 5);
        CHECK(is_reduced_groebner_basis(std::span<const PL>(G2)));
        for (const auto& f : katsura<PL>(4)) CHECK(reduce(f, std::span<const PL>(G2)).is_zero());
    }
    {
        // the direct lex computation is too slow here: instead, the result is
        // a reduced Groebner basis generating the same ideal
        const auto G1 = f4(cyclic<PG>(5));
        const auto G2 = fglm<Lex>(G1);
        CHECK(G2.size() == 11);
        CHECK(is_reduced_groebner_basis(std::span<const PL>(G2)));
        for (const auto& f : cyclic<PL>(5)) CHECK(reduce(f, std::span<const PL>(G2)).is_zero());
        for (const auto& g : G2) {
            std::vector<typename PG::Term> t;
            for (const auto& term : g.terms()) t.push_back({term.monomial, term.coefficient});
            CHECK(reduce(PG::from_terms(std::move(t)), std::span<const PG>(G1)).is_zero());
        }
    }
    // over Q
    using PQ = Polynomial<Rational, GRevLex>;
    using QL = Polynomial<Rational, Lex>;
    const auto G1 = groebner_modular(katsura<PQ>(3));
    const auto G2 = fglm<Lex>(G1);
    std::vector<QL> direct;
    for (const auto& f : katsura<QL>(3)) direct.push_back(f);
    CHECK(G2 == buchberger<UpdateGebauerMoller, SugarStrategy>(direct));
    // a positive-dimensional ideal is rejected
    const auto C4 = f4(cyclic<PG>(4));
    CHECK_THROWS_AS((void)fglm<Lex>(C4), std::invalid_argument);
}

TEST_CASE("Agievich: UpdateEx on random systems over GF(2) with field equations") {
    using P = Polynomial<GFp<2>, GRevLex>;
    std::mt19937_64 rng(5);
    for (int it = 0; it < 4; ++it) {
        const auto F = random_quadratic_system<P>(rng, 5, 5, 0.5, 1, true);
        GroebnerStats gm, ex;
        const auto G1 = buchberger<UpdateGebauerMoller>(F, &gm);
        const auto G2 = buchberger<UpdateEx>(F, &ex);
        CHECK(G1 == G2);
        CHECK(G1 == f4(F));
    }
}

}
