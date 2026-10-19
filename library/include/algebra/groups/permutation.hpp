#pragma once

// Symmetric group S_n (from the first project).

#include <algorithm>
#include <array>
#include <cstddef>
#include <numeric>
#include <string>
#include <vector>

#include "../core/concepts.hpp"

namespace algebra {

template<std::size_t N>
    requires (N > 0)
class Permutation {
public:
    static constexpr std::size_t degree = N;
    static constexpr bool is_abelian = (N <= 2);

    constexpr Permutation() { std::iota(perm_.begin(), perm_.end(), std::size_t{0}); }
    constexpr explicit Permutation(std::array<std::size_t, N> images) : perm_(images) {}

    // composition (p * q)(i) = p(q(i))
    constexpr Permutation operator*(const Permutation& other) const {
        std::array<std::size_t, N> result{};
        for (std::size_t i = 0; i < N; ++i) result[i] = perm_[other.perm_[i]];
        return Permutation(result);
    }

    static constexpr Permutation identity() { return Permutation(); }

    constexpr Permutation inverse() const {
        std::array<std::size_t, N> result{};
        for (std::size_t i = 0; i < N; ++i) result[perm_[i]] = i;
        return Permutation(result);
    }

    constexpr std::size_t operator()(std::size_t i) const { return perm_[i]; }
    constexpr auto operator<=>(const Permutation&) const = default;

    constexpr int sign() const {
        int inversions = 0;
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = i + 1; j < N; ++j)
                if (perm_[i] > perm_[j]) ++inversions;
        return inversions % 2 == 0 ? 1 : -1;
    }

    static std::vector<Permutation> elements() {
        std::vector<Permutation> all;
        std::array<std::size_t, N> a{};
        std::iota(a.begin(), a.end(), std::size_t{0});
        do { all.emplace_back(a); } while (std::next_permutation(a.begin(), a.end()));
        return all;
    }

    std::string to_string() const {
        std::string s = "[";
        for (std::size_t i = 0; i < N; ++i) {
            if (i) s += ' ';
            s += std::to_string(perm_[i]);
        }
        return s + "]";
    }

private:
    std::array<std::size_t, N> perm_;
};

static_assert(Group<Permutation<3>>);
static_assert(!AbelianGroup<Permutation<3>>);

} // namespace algebra
