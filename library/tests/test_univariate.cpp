// Tests of dense univariate polynomials and their algorithms.

#include <doctest/doctest.h>

#include <random>

#include "algebra/algebra.hpp"
#include "algebra/poly/random.hpp"

using namespace algebra;

namespace {
using Q = Rational;
using PQ = UPoly<Q>;
using PZ = UPoly<Integer>;
using F5 = GFp<5>;
using P5 = UPoly<F5>;

PQ q(std::initializer_list<long long> c) {
    std::vector<Q> v;
    for (long long x : c) v.emplace_back(x);
    return PQ(std::move(v));
}
PZ z(std::initializer_list<long long> c) {
    std::vector<Integer> v;
    for (long long x : c) v.emplace_back(x);
    return PZ(std::move(v));
}
}  // namespace

TEST_SUITE("univariate") {

TEST_CASE("basic arithmetic, degree and printing") {
    PQ a = q({-1, 0, 1});  // x^2 - 1
    PQ b = q({1, 1});      // x + 1
    CHECK(a.degree() == 2);
    CHECK(PQ().degree() == -1);
    CHECK((a * b).to_string() == "x^3 + x^2 - x - 1");
    CHECK((a - a).is_zero());
    CHECK((a + b).to_string() == "x^2 + x");
    CHECK(PQ::x().shift(2) == q({0, 0, 0, 1}));
    CHECK(q({1, 2, 1}).to_string("t") == "t^2 + 2*t + 1");
}

TEST_CASE("Karatsuba agrees with the schoolbook method") {
    std::mt19937_64 rng(1);
    for (std::size_t n : {1u, 5u, 33u, 64u, 100u, 257u}) {
        for (std::size_t m : {1u, 7u, 64u, 300u}) {
            auto a = random_upoly<F5>(rng, n);
            auto b = random_upoly<F5>(rng, m);
            for (std::size_t th : {1u, 4u, 32u})
                CHECK(mul_karatsuba(a.coeffs(), b.coeffs(), th) == mul_schoolbook(a.coeffs(), b.coeffs()));
        }
    }
    auto a = random_upoly<Integer>(rng, 200);
    auto b = random_upoly<Integer>(rng, 150);
    CHECK(mul_karatsuba(a.coeffs(), b.coeffs(), 8) == mul_schoolbook(a.coeffs(), b.coeffs()));
}

TEST_CASE_TEMPLATE("NTT multiplication agrees with the schoolbook method", F, GFp<5>, GFp<1000003>,
                   Zmod<4294967291ULL>, Zmod<1000000>, Zmod<2>) {
    std::mt19937_64 rng(5);
    for (std::size_t n : {1u, 2u, 3u, 17u, 64u, 100u, 1000u}) {
        for (std::size_t m : {1u, 5u, 64u, 333u, 2048u}) {
            auto a = random_upoly<F>(rng, n - 1), b = random_upoly<F>(rng, m - 1);
            REQUIRE(ntt_applicable<F::modulus>(a.size(), b.size()));
            CHECK(mul_ntt(a.coeffs(), b.coeffs()) == mul_schoolbook(a.coeffs(), b.coeffs()));
        }
    }
    // the dispatching operator agrees as well
    auto a = random_upoly<F>(rng, 700), b = random_upoly<F>(rng, 500);
    CHECK((a * b).coeffs() == mul_karatsuba(a.coeffs(), b.coeffs(), 16));
}

TEST_CASE("NTT applicability bound") {
    // two primes below 2^62 give p1 p2 ~ 2^124, and 2^26 (2^32 - 5)^2 < 2^90:
    // for every modulus below 2^32 only the transform length 2^27 limits the NTT
    CHECK(ntt_applicable<4294967291ULL>(std::size_t(1) << 26, std::size_t(1) << 26));
    CHECK(ntt_applicable<1000003>(std::size_t(1) << 25, std::size_t(1) << 25));
    CHECK_FALSE(ntt_applicable<1000003>((std::size_t(1) << 27) + 1, 2));  // transform too long
    CHECK_FALSE(ntt_applicable<1000003>(0, 5));
}

TEST_CASE_TEMPLATE("NTT squaring and long products (one and two primes)", F, GFp<1000003>, Zmod<4294967291ULL>) {
    std::mt19937_64 rng(8);
    auto a = random_upoly<F>(rng, 3000), b = random_upoly<F>(rng, 2500);
    const auto& ca = a.coeffs();
    CHECK(mul_ntt(ca, ca) == mul_karatsuba(ca, ca, 32));   // the same vector: one forward transform
    CHECK(mul_ntt(ca, b.coeffs()) == mul_karatsuba(ca, b.coeffs(), 32));
    // all coefficients N - 1: the exact convolution reaches its bound min(n, m) (N - 1)^2
    std::vector<F> ones(4000, F(-1));
    CHECK(mul_ntt(ones, ones) == mul_karatsuba(ones, ones, 32));
}

TEST_CASE("division with remainder over a field") {
    std::mt19937_64 rng(2);
    for (int it = 0; it < 50; ++it) {
        auto a = random_upoly<F5>(rng, 20);
        auto b = random_upoly<F5>(rng, 1 + it % 10);
        auto [qq, r] = a.divmod(b);
        CHECK(qq * b + r == a);
        CHECK(r.degree() < b.degree());
    }
    auto [qq, r] = q({-1, 0, 1}).divmod(q({1, 1}));
    CHECK(qq == q({-1, 1}));
    CHECK(r.is_zero());
    CHECK_THROWS(q({1, 1}).divmod(PQ()));
}

TEST_CASE("pseudo-division over Z") {
    PZ a = z({-2, 0, 2}), b = z({1, 3});  // 2x^2 - 2 and 3x + 1
    auto [qq, r] = a.pseudo_divmod(b);
    CHECK(qq * b + r == a * Integer(9));
    CHECK(r == z({-16}));
}

TEST_CASE("gcd and extended gcd") {
    CHECK(gcd(q({-1, 0, 1}), q({1, 2, 1})) == q({1, 1}));                 // monic gcd over Q
    CHECK(gcd(z({-2, 0, 2}), z({2, 4, 2})) == z({2, 2}));                 // gcd over Z keeps content
    CHECK(gcd(z({6, 0, -6}), z({-4, 0, 4})) == z({-2, 0, 2}));
    auto a = q({-1, 0, 0, 1}), b = q({-1, 0, 1});                        // x^3 - 1, x^2 - 1
    auto [d, x, y] = extended_gcd(a, b);
    CHECK(d == q({-1, 1}));
    CHECK(x * a + y * b == d);
    // GF(p)[x], ported example of the previous project: gcd(x^3 + x + 1, x^2 + 1) over GF(2)
    using P2 = UPoly<GFp<2>>;
    P2 p{GFp<2>(1), GFp<2>(1), GFp<2>(0), GFp<2>(1)}, r{GFp<2>(1), GFp<2>(0), GFp<2>(1)};
    CHECK(gcd(p, r) == P2::one());
}

TEST_CASE("content, primitive part, derivative, evaluation, composition") {
    PZ f = z({6, -4, 2});
    CHECK(f.content() == 2);
    CHECK(f.primitive_part() == z({3, -2, 1}));
    CHECK(f.derivative() == z({-4, 4}));
    CHECK(f(Integer(2)) == 6);
    PQ g = q({0, 1, 1});  // x^2 + x
    CHECK(g.compose(q({1, 1})) == q({2, 3, 1}));  // (x+1)^2 + (x+1)
    CHECK(g(PQ::x()) == g);
}

TEST_CASE("square-free decomposition over Q (Yun)") {
    PQ x1 = q({-1, 1}), x2 = q({2, 1}), x3 = q({1, 0, 1});
    PQ f = x1 * x2 * x2 * x3 * x3 * x3 * Q(5);
    auto sf = square_free_decomposition(f);
    CHECK(sf.unit == PQ(Q(5)));
    REQUIRE(sf.factors.size() == 3);
    CHECK(sf.factors[0] == std::pair{x1, std::size_t{1}});
    CHECK(sf.factors[1] == std::pair{x2, std::size_t{2}});
    CHECK(sf.factors[2] == std::pair{x3, std::size_t{3}});
}

TEST_CASE("factorization over GF(p)") {
    auto fx = factorize<5>(P5{F5(1), F5(0), F5(0), F5(0), F5(1)});  // x^4 + 1
    REQUIRE(fx.factors.size() == 2);
    CHECK(fx.factors[0].first == P5{F5(2), F5(0), F5(1)});
    CHECK(fx.factors[1].first == P5{F5(3), F5(0), F5(1)});

    std::mt19937_64 rng(3);
    for (int it = 0; it < 20; ++it) {
        auto f = random_upoly<F5>(rng, 3 + it % 15);
        f *= random_upoly<F5>(rng, 1 + it % 3) * random_upoly<F5>(rng, 1 + it % 3);  // force repeated factors sometimes
        auto fac = factorize<5>(f);
        P5 prod = fac.unit;
        for (auto& [g, k] : fac.factors) {
            CHECK(is_irreducible<5>(g));
            CHECK(g.leading_coefficient() == F5(1));
            prod *= power(g, k);
        }
        CHECK(prod == f);
    }
    // characteristic 2 uses the trace map in the equal-degree step
    using F2 = GFp<2>;
    UPoly<F2> h = power(UPoly<F2>{F2(1), F2(1), F2(1)}, 2) * UPoly<F2>{F2(1), F2(1), F2(0), F2(1)} *
                  UPoly<F2>{F2(1), F2(0), F2(1), F2(1)};
    auto fh = factorize<2>(h);
    UPoly<F2> prod = fh.unit;
    for (auto& [g, k] : fh.factors) prod *= power(g, k);
    CHECK(prod == h);
    CHECK(fh.factors.size() == 3);
}

TEST_CASE("number of irreducible polynomials agrees with Gauss's formula") {
    // monic irreducibles of degree n over GF(p): (1/n) sum_{d|n} mu(d) p^{n/d}
    auto count = []<std::uint64_t P>(std::size_t n) {
        std::size_t total = 1, cnt = 0;
        for (std::size_t i = 0; i < n; ++i) total *= P;
        for (std::size_t mask = 0; mask < total; ++mask) {
            std::vector<GFp<P>> c(n + 1);
            std::size_t x = mask;
            for (std::size_t i = 0; i < n; ++i) { c[i] = GFp<P>(static_cast<long long>(x % P)); x /= P; }
            c[n] = GFp<P>(1);
            if (is_irreducible<P>(UPoly<GFp<P>>(c))) ++cnt;
        }
        return cnt;
    };
    CHECK(count.operator()<2>(4) == 3);
    CHECK(count.operator()<2>(6) == 9);
    CHECK(count.operator()<3>(3) == 8);
    CHECK(count.operator()<5>(2) == 10);
}

TEST_CASE("resultant") {
    // res(x^2 - 1, x - 2) = g(1) g(-1) = 3
    CHECK(resultant(z({-1, 0, 1}), z({-2, 1})) == 3);
    // common root -> zero resultant
    CHECK(resultant(z({-1, 0, 1}), z({-1, 1})) == 0);
    std::mt19937_64 rng(4);
    auto a = random_upoly<Integer>(rng, 6), b = random_upoly<Integer>(rng, 4), c = random_upoly<Integer>(rng, 2);
    CHECK(resultant(a * c, b * c) == 0);
    // multiplicativity: res(fg, h) = res(f, h) res(g, h)
    CHECK(resultant(a * b, c) == resultant(a, c) * resultant(b, c));
}

}
