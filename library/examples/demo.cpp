// Demonstration of the unified library: groups -> rings -> polynomials.

#include <print>

#include "algebra/algebra.hpp"

using namespace algebra;

static void section(const char* title) { std::println("\n=== {} ===", title); }

int main() {
    section("Groups (first project)");
    auto s3 = Permutation<3>::elements();
    std::println("|S_3| = {}, |Z(S_3)| = {}, |[S_3, S_3]| = {}", s3.size(), center(s3).size(),
                 commutator_subgroup(s3).size());
    std::println("Z_6 = additive group of Zmod<6>, ord(2) = {}", *element_order(CyclicGroup<6>(Zmod<6>(2))));
    std::println("Z_7^* = unit group of GF(7), ord(3) = {}", *element_order(MultiplicativeGroup<7>(GFp<7>(3))));
    std::println("group axioms for S_3: {}", all_passed(GroupAxiomValidator(s3).validate_all()));

    section("Euclidean rings (second project)");
    auto [d, x, y] = extended_gcd(Integer(252), Integer(105));
    std::println("gcd(252, 105) = {} = {}*252 + {}*105", d, x, y);
    std::println("2^127 - 1 is prime: {}", is_prime(Integer("170141183460469231731687303715884105727")));
    auto fac = factorize(Integer("600851475143"));
    std::print("600851475143 =");
    for (auto& [p, k] : fac.factors) std::print(" {}^{}", p, k);
    std::println("");

    section("Univariate polynomials");
    using PQ = UPoly<Rational>;
    PQ f{Rational(-1), Rational(0), Rational(0), Rational(1)};  // x^3 - 1
    PQ g{Rational(-1), Rational(0), Rational(1)};               // x^2 - 1
    std::println("gcd({}, {}) = {}", f, g, gcd(f, g));
    Fraction<PQ> r(f, g);
    std::println("rational function f/g = {}", r);
    using P5 = UPoly<GFp<5>>;
    P5 h = power(P5::x(), 8) - P5::one();  // x^8 - 1 over GF(5)
    auto hf = factorize<5>(h);
    std::print("x^8 - 1 over GF(5) =");
    for (auto& [p, k] : hf.factors) std::print(" ({})", p);
    std::println("");

    section("Multivariate polynomials");
    PolynomialRing<Rational, Lex> R{"x", "y", "z"};
    auto [X, Y, Z] = R.vars<3>();
    auto p = R("4*x*y^2*z + 4*z^2 - 5*x^3 + 7*x^2*z^2");
    std::println("lex:     {}", R.to_string(p));
    std::println("grevlex: {}", p.with_order<GRevLex>().to_string(R.names()));
    std::vector<exponent_t> multideg(R.nvars());
    for (std::size_t i = 0; i < multideg.size(); ++i) multideg[i] = p.multidegree()[i];
    std::println("LT = {}*{}, multideg = {}", p.leading_coefficient(), p.leading_monomial().to_string(R.names()),
                 multideg);  // C++23 range formatting
    auto q = pow(X + Y + Z, 3);
    std::println("(x+y+z)^3 has {} terms, coefficient of xyz = {}", q.size(), q[1, 1, 1]);

    auto div = divide(R("x^2*y + x*y^2 + y^2"), {R("x*y - 1"), R("y^2 - 1")});
    std::println("x^2y + xy^2 + y^2 = ({})(xy - 1) + ({})(y^2 - 1) + {}", R.to_string(div.quotients[0]),
                 R.to_string(div.quotients[1]), R.to_string(div.remainder));

    PolynomialRing<Rational, GrLex> RG{"x", "y"};
    auto F = RG({"x^3 - 2*x*y", "x^2*y - 2*y^2 + x"});
    std::println("S(f1, f2) = {}, is Groebner basis: {}", RG.to_string(s_polynomial(F[0], F[1])),
                 is_groebner_basis(std::span<const decltype(F)::value_type>(F)));
    auto G = RG({"x^2", "x*y", "y^2 - 1/2*x"});
    std::println("{{x^2, xy, y^2 - x/2}} is Groebner basis: {}",
                 is_groebner_basis(std::span<const decltype(G)::value_type>(G)));

    PolynomialRing<Integer> RZ{"x", "y"};
    std::println("res_x(x^2 + y^2 - 1, y - x^2) = {}",
                 RZ.to_string(resultant(RZ("x^2 + y^2 - 1"), RZ("y - x^2"), 0)));

    auto bad = R.parse("x^2 + (y - 1");
    if (!bad) std::println("parse error at {}: {}", bad.error().position, bad.error().message);
}
