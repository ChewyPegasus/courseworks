#pragma once

#include <concepts>

template<typename T>
concept Additive = requires(T a, T b) {
    { T::zero() } -> std::same_as<T>;
    { a + b } -> std::same_as<T>;
    { a - b } -> std::same_as<T>;
    { -a } -> std::same_as<T>;
};

template<typename T>
concept Multiplicative = requires(T a, T b) {
    { T::one() } -> std::same_as<T>;
    { a * b } -> std::same_as<T>;
};

template<typename T>
concept Comparable = requires(T a, T b) {
    { a == b } -> std::convertible_to<bool>;
    { a != b } -> std::convertible_to<bool>;
};

template<typename T>
concept Ring =
    Additive<T> &&
    Multiplicative<T> &&
    Comparable<T>;

template<typename T>
concept HasNorm = requires(T a) {
    { norm(a) } -> std::integral;
};

template<typename T>
concept HasDivision = requires(T a, T b) {
    divide(a, b);
};

template<typename T>
concept EuclideanRing =
    Ring<T> &&
    HasNorm<T> &&
    HasDivision<T>;