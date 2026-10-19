#pragma once

// Unified hierarchy of algebraic concepts.
//
// Groups (from the first project, multiplicative notation):
//   Magma -> Semigroup -> Monoid -> Group -> AbelianGroup
// Rings (from the second project, additive and multiplicative notation):
//   AdditiveGroup -> Ring -> CommutativeRing -> IntegralDomain
//                 -> GCDDomain -> EuclideanDomain -> Field
//
// Concepts check syntax (operations exist and have proper types) and the
// declared category; semantic axioms (associativity, distributivity, ...) are
// checked at run time by the validators in algebra/validation.

#include <concepts>
#include <type_traits>

#include "results.hpp"
#include "traits.hpp"

namespace algebra {

// ---- Groups (multiplicative notation) -------------------------------------

template<typename T>
concept HasBinaryOp = requires(T a, T b) {
    { a * b } -> std::convertible_to<T>;
};

template<typename T>
concept Magma = HasBinaryOp<T> && std::regular<T>;

// Associativity is a semantic requirement checked by GroupAxiomValidator.
template<typename T>
concept Semigroup = Magma<T>;

template<typename T>
concept HasIdentity = requires {
    { T::identity() } -> std::convertible_to<T>;
};

template<typename T>
concept HasInverse = requires(T a) {
    { a.inverse() } -> std::convertible_to<T>;
};

template<typename T>
concept Monoid = Semigroup<T> && HasIdentity<T>;

template<typename T>
concept Group = Monoid<T> && HasInverse<T>;

template<typename T>
concept AbelianGroup = Group<T> && requires {
    requires T::is_abelian;
};

// ---- Rings ------------------------------------------------------------------

template<typename T>
concept AlgebraicType = requires { typename algebra_traits<T>::category; };

template<typename T, typename Tag>
concept HasCategory = AlgebraicType<T> && std::derived_from<category_t<T>, Tag>;

template<typename T>
concept AdditiveGroup = std::regular<T> && AlgebraicType<T> && requires(T a, const T b) {
    { algebra_traits<T>::zero() } -> std::same_as<T>;
    { a + b } -> std::same_as<T>;
    { a - b } -> std::same_as<T>;
    { -a } -> std::same_as<T>;
    { a += b } -> std::same_as<T&>;
    { a -= b } -> std::same_as<T&>;
};

template<typename T>
concept Ring = AdditiveGroup<T> && HasCategory<T, ring_tag> && requires(T a, const T b) {
    { algebra_traits<T>::one() } -> std::same_as<T>;
    { a * b } -> std::same_as<T>;
    { a *= b } -> std::same_as<T&>;
};

template<typename T>
concept CommutativeRing = Ring<T> && HasCategory<T, commutative_ring_tag>;

template<typename T>
concept IntegralDomain = CommutativeRing<T> && HasCategory<T, integral_domain_tag>;

template<typename T>
concept EuclideanDomain = IntegralDomain<T> && HasCategory<T, euclidean_domain_tag> &&
    requires(const T a, const T b) {
        { algebra_traits<T>::divmod(a, b) } -> std::same_as<DivisionResult<T>>;
    };

// A GCD domain either is Euclidean (gcd by the Euclidean algorithm) or
// provides its own gcd (e.g. Z[x] via primitive remainder sequences).
template<typename T>
concept GCDDomain = IntegralDomain<T> && HasCategory<T, gcd_domain_tag> &&
    (EuclideanDomain<T> || requires(const T a, const T b) {
        { algebra_traits<T>::gcd(a, b) } -> std::same_as<T>;
    });

template<typename T>
concept Field = EuclideanDomain<T> && HasCategory<T, field_tag> && requires(T a, const T b) {
    { a / b } -> std::same_as<T>;
    { a /= b } -> std::same_as<T&>;
};

// A ring that admits division with remainder plus a comparable norm
// (used by the validators of the Euclidean property).
template<typename T>
concept HasEuclideanNorm = EuclideanDomain<T> && requires(const T a) {
    algebra_traits<T>::norm(a);
};

} // namespace algebra
