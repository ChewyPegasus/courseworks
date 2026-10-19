#pragma once

// Bridges between the two hierarchies: every ring gives a group.
//   AdditiveGroupOf<R> - (R, +), written multiplicatively;
//   UnitGroup<F>       - (F \ {0}, *) for a field F.
// The cyclic group Z_n and the multiplicative group Z_p^* of the first project
// are therefore no longer separate classes: they are derived from the residue
// ring Zmod<n> of the second project.

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "../core/concepts.hpp"
#include "../core/format.hpp"
#include "../rings/modular.hpp"

namespace algebra {

template<Ring R>
class AdditiveGroupOf {
public:
    static constexpr bool is_abelian = true;

    constexpr AdditiveGroupOf() : value_(algebra::zero<R>()) {}
    constexpr explicit AdditiveGroupOf(R value) : value_(std::move(value)) {}

    constexpr AdditiveGroupOf operator*(const AdditiveGroupOf& o) const { return AdditiveGroupOf(value_ + o.value_); }
    static constexpr AdditiveGroupOf identity() { return AdditiveGroupOf(); }
    constexpr AdditiveGroupOf inverse() const { return AdditiveGroupOf(-value_); }

    constexpr const R& value() const { return value_; }
    constexpr bool operator==(const AdditiveGroupOf&) const = default;

    static std::vector<AdditiveGroupOf> elements() requires requires { R::elements(); } {
        std::vector<AdditiveGroupOf> all;
        for (const auto& r : R::elements()) all.emplace_back(r);
        return all;
    }

    std::string to_string() const { return algebra::to_string(value_); }

private:
    R value_;
};

template<Field F>
class UnitGroup {
public:
    static constexpr bool is_abelian = true;

    constexpr UnitGroup() : value_(algebra::one<F>()) {}
    constexpr explicit UnitGroup(F value) : value_(std::move(value)) {
        if (algebra::is_zero(value_)) throw std::domain_error("zero is not a unit");
    }

    constexpr UnitGroup operator*(const UnitGroup& o) const { return UnitGroup(value_ * o.value_); }
    static constexpr UnitGroup identity() { return UnitGroup(); }
    constexpr UnitGroup inverse() const { return UnitGroup(algebra::one<F>() / value_); }

    constexpr const F& value() const { return value_; }
    constexpr bool operator==(const UnitGroup&) const = default;

    static std::vector<UnitGroup> elements() requires requires { F::elements(); } {
        std::vector<UnitGroup> all;
        for (const auto& x : F::elements())
            if (!algebra::is_zero(x)) all.emplace_back(x);
        return all;
    }

    std::string to_string() const { return algebra::to_string(value_); }

private:
    F value_;
};

// The groups of the first project, now derived from rings.
template<std::uint64_t N>
using CyclicGroup = AdditiveGroupOf<Zmod<N>>;

template<std::uint64_t P>
using MultiplicativeGroup = UnitGroup<GFp<P>>;

static_assert(AbelianGroup<CyclicGroup<6>>);
static_assert(AbelianGroup<MultiplicativeGroup<7>>);

} // namespace algebra
