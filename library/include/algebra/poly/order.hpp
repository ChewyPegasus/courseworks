#pragma once

// Monomial orders (Cox, Little, O'Shea, ch. 2, par. 2).
//
// A monomial order is a total order on N^n compatible with multiplication
// (a > b  =>  a + c > b + c) and a well-ordering (every non-empty set has a
// least element). Orders are stateless policy types: the comparison is a
// C++23 static operator(), so an order object costs nothing at run time.
//
// Every order also compares a range of variables [lo, hi); this is what makes
// block (elimination) orders composable from ordinary ones.

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <string_view>

#include "monomial.hpp"

namespace algebra {

template<typename O, typename M>
concept MonomialOrder = MonomialType<M> && requires(const M a, const M b, std::size_t i) {
    { O::compare(a, b, i, i) } -> std::same_as<std::strong_ordering>;
    { O{}(a, b) } -> std::same_as<std::strong_ordering>;
    { O::name } -> std::convertible_to<std::string_view>;
};

// A monomial representation whose memory layout is ordered for O (packed
// monomials): comparison in O is a comparison of machine words.
template<typename M, typename O>
concept PackedFor = requires { typename M::packed_order; } && std::same_as<typename M::packed_order, O> &&
    requires(const M a, const M b) { { a.compare_packed(b) } -> std::same_as<std::strong_ordering>; };

namespace detail {

template<MonomialType M>
constexpr std::size_t common_size(const M& a, const M& b) {
    return std::max<std::size_t>(a.size(), b.size());
}

template<MonomialType M>
constexpr std::uint64_t range_degree(const M& a, std::size_t lo, std::size_t hi) {
    if (lo == 0 && hi >= a.size()) return a.degree();
    std::uint64_t d = 0;
    for (std::size_t i = lo; i < hi; ++i) d += a[i];
    return d;
}

} // namespace detail

// Lexicographic: a > b iff the leftmost non-zero entry of a - b is positive.
struct Lex {
    static constexpr std::string_view name = "lex";

    template<MonomialType M>
    static constexpr std::strong_ordering compare(const M& a, const M& b, std::size_t lo, std::size_t hi) {
        for (std::size_t i = lo; i < hi; ++i)
            if (a[i] != b[i]) return a[i] <=> b[i];
        return std::strong_ordering::equal;
    }

    template<MonomialType M>
    static constexpr std::strong_ordering operator()(const M& a, const M& b) {
        if constexpr (PackedFor<M, Lex>) return a.compare_packed(b);
        else return compare(a, b, 0, detail::common_size(a, b));
    }
};

// Graded lexicographic: total degree first, ties broken by lex.
struct GrLex {
    static constexpr std::string_view name = "grlex";

    template<MonomialType M>
    static constexpr std::strong_ordering compare(const M& a, const M& b, std::size_t lo, std::size_t hi) {
        if (auto c = detail::range_degree(a, lo, hi) <=> detail::range_degree(b, lo, hi); c != 0) return c;
        return Lex::compare(a, b, lo, hi);
    }

    template<MonomialType M>
    static constexpr std::strong_ordering operator()(const M& a, const M& b) {
        if constexpr (PackedFor<M, GrLex>) return a.compare_packed(b);
        else return compare(a, b, 0, detail::common_size(a, b));
    }
};

// Graded reverse lexicographic: total degree first, then a > b iff the
// rightmost non-zero entry of a - b is negative.
struct GRevLex {
    static constexpr std::string_view name = "grevlex";

    template<MonomialType M>
    static constexpr std::strong_ordering compare(const M& a, const M& b, std::size_t lo, std::size_t hi) {
        if (auto c = detail::range_degree(a, lo, hi) <=> detail::range_degree(b, lo, hi); c != 0) return c;
        for (std::size_t i = hi; i-- > lo;)
            if (a[i] != b[i]) return b[i] <=> a[i];
        return std::strong_ordering::equal;
    }

    template<MonomialType M>
    static constexpr std::strong_ordering operator()(const M& a, const M& b) {
        if constexpr (PackedFor<M, GRevLex>) return a.compare_packed(b);
        else return compare(a, b, 0, detail::common_size(a, b));
    }
};

// Block (product) order: the first K variables are compared by O1, ties are
// broken by O2 on the remaining variables. Every monomial containing one of
// x_1..x_K is greater than all monomials in x_{K+1}..x_n only, which makes it
// an elimination order for the first K variables (Cox, ch. 3, par. 1).
template<std::size_t K, typename O1 = GRevLex, typename O2 = GRevLex>
struct BlockOrder {
    static constexpr std::string_view name = "block";
    static constexpr std::size_t block_size = K;

    template<MonomialType M>
    static constexpr std::strong_ordering compare(const M& a, const M& b, std::size_t lo, std::size_t hi) {
        const std::size_t mid = std::clamp(K, lo, hi);
        if (auto c = O1::compare(a, b, lo, mid); c != 0) return c;
        return O2::compare(a, b, mid, hi);
    }

    template<MonomialType M>
    static constexpr std::strong_ordering operator()(const M& a, const M& b) {
        return compare(a, b, 0, std::max(detail::common_size(a, b), K));
    }
};

template<std::size_t K>
using EliminationOrder = BlockOrder<K, GRevLex, GRevLex>;

static_assert(MonomialOrder<Lex, DynMonomial>);
static_assert(MonomialOrder<GRevLex, StaticMonomial<4>>);
static_assert(MonomialOrder<EliminationOrder<2>, DynMonomial>);

} // namespace algebra
