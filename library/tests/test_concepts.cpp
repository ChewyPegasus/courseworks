// Compile-time checks of the unified concept hierarchy: the category of every
// composed type is derived automatically from its components.

#include <doctest/doctest.h>

#include "algebra/algebra.hpp"

using namespace algebra;

// groups
static_assert(Group<Permutation<4>>);
static_assert(AbelianGroup<CyclicGroup<6>>);
static_assert(AbelianGroup<MultiplicativeGroup<11>>);
static_assert(AbelianGroup<AdditiveGroupOf<Integer>>);
static_assert(AbelianGroup<UnitGroup<Rational>>);
static_assert(!Group<Integer>);           // rings are not groups in multiplicative notation
static_assert(!Ring<Permutation<3>>);

// numbers
static_assert(EuclideanDomain<Integer> && !Field<Integer>);
static_assert(EuclideanDomain<long long> && !Field<long long>);
static_assert(Field<Rational>);
static_assert(Field<GFp<2>> && Field<GFp<65537>>);
static_assert(CommutativeRing<Zmod<12>> && !IntegralDomain<Zmod<12>>);

// univariate polynomials
static_assert(EuclideanDomain<UPoly<Rational>> && !Field<UPoly<Rational>>);
static_assert(EuclideanDomain<UPoly<GFp<3>>>);
static_assert(GCDDomain<UPoly<Integer>> && !EuclideanDomain<UPoly<Integer>>);
static_assert(CommutativeRing<UPoly<Zmod<6>>> && !IntegralDomain<UPoly<Zmod<6>>>);
static_assert(GCDDomain<UPoly<UPoly<Integer>>>);  // Z[x][y]

// fraction fields
static_assert(Field<Fraction<Integer>>);
static_assert(Field<Fraction<UPoly<Rational>>>);  // Q(x)
static_assert(Field<Fraction<UPoly<Integer>>>);   // Frac(Z[x]) = Q(x)
static_assert(EuclideanDomain<UPoly<Fraction<UPoly<Rational>>>>);  // Q(x)[y]

// multivariate polynomials
static_assert(IntegralDomain<Polynomial<Rational>>);
static_assert(IntegralDomain<Polynomial<Integer, Lex, StaticMonomial<3>>>);
static_assert(CommutativeRing<Polynomial<Zmod<4>>> && !IntegralDomain<Polynomial<Zmod<4>>>);
static_assert(IntegralDomain<Polynomial<Polynomial<GFp<5>>>>);
static_assert(IntegralDomain<UPoly<Polynomial<Rational>>>);
static_assert(characteristic_v<Polynomial<GFp<5>>> == 5);
static_assert(characteristic_v<Fraction<UPoly<GFp<3>>>> == 3);

// polynomial concepts
static_assert(PolynomialOverField<Polynomial<Rational>>);
static_assert(PolynomialOverField<Polynomial<GFp<32003>, Lex, StaticMonomial<6>>>);
static_assert(PolynomialType<Polynomial<Integer>> && !PolynomialOverField<Polynomial<Integer>>);
static_assert(PolynomialOverField<Polynomial<Fraction<UPoly<Rational>>>>);  // Q(t)[x_1..x_n]
static_assert(!PolynomialType<UPoly<Rational>>);   // dense univariate: a different interface
static_assert(CoefficientField<GFp<5>> && !CoefficientField<Zmod<4>>);

// orders and monomials
static_assert(MonomialOrder<Lex, DynMonomial>);
static_assert(MonomialOrder<BlockOrder<2, Lex, GRevLex>, StaticMonomial<5>>);
static_assert(!MonomialType<int>);

// constexpr arithmetic in GF(p) and S_n
static_assert(GFp<7>(3) * GFp<7>(5) == GFp<7>(1));
static_assert(GFp<13>(2).pow(12) == GFp<13>(1));
static_assert(Permutation<3>({1, 2, 0}).inverse() * Permutation<3>({1, 2, 0}) == Permutation<3>::identity());

TEST_CASE("concept hierarchy compiles") { CHECK(true); }
