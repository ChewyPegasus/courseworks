#pragma once

// ModP: the prime field GF(p) with the prime p chosen at run time.
//
// Zmod<N> fixes the modulus in the type, which is right for computations in
// one field but means one instantiation of every algorithm per modulus.
// Modular algorithms over Q (groebner/modular.hpp) run the same computation
// for many primes, so the modulus of ModP is a per-thread value set by a
// scope object:
//
//     ModP::Scope scope(2147483647);   // GF(2^31 - 1) until the end of the scope
//     Polynomial<ModP, GRevLex> f = ...;
//
// Precondition: the modulus is a prime below 2^31 (products of two residues
// are below 2^62, which the dense kernels rely on); the category is field_tag.
// The characteristic is positive but unknown at compile time; it is marked by
// the value runtime_characteristic, which differs from 0, so algorithms that
// require characteristic 0 are rejected at compile time.

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

#include "../core/concepts.hpp"
#include "../core/results.hpp"
#include "../core/traits.hpp"

namespace algebra {

inline constexpr std::uint64_t runtime_characteristic = std::numeric_limits<std::uint64_t>::max();

class ModP {
public:
    using algebra_category = field_tag;
    static constexpr std::uint64_t characteristic = runtime_characteristic;

    // sets the modulus of the current thread for the lifetime of the scope
    class Scope {
    public:
        explicit Scope(std::uint64_t p) : saved_(p_) {
            if (p < 2 || p >= (std::uint64_t(1) << 31)) throw std::invalid_argument("ModP: modulus must be in [2, 2^31)");
            p_ = p;
        }
        ~Scope() { p_ = saved_; }
        Scope(const Scope&) = delete;
        Scope& operator=(const Scope&) = delete;

    private:
        std::uint64_t saved_;
    };

    static std::uint64_t current_modulus() { return p_; }

    ModP() = default;
    ModP(long long v) {
        const auto p = static_cast<long long>(p_);
        long long r = v % p;
        if (r < 0) r += p;
        v_ = static_cast<std::uint32_t>(r);
    }
    static ModP from_raw(std::uint64_t v) {
        ModP r;
        r.v_ = static_cast<std::uint32_t>(v);
        return r;
    }
    static ModP zero() { return ModP(); }
    static ModP one() { return from_raw(1); }

    std::uint64_t value() const { return v_; }
    bool is_zero() const { return v_ == 0; }

    ModP operator+() const { return *this; }
    ModP operator-() const { return from_raw(v_ == 0 ? 0 : p_ - v_); }
    ModP& operator+=(const ModP& o) {
        const std::uint64_t s = std::uint64_t(v_) + o.v_;
        v_ = static_cast<std::uint32_t>(s >= p_ ? s - p_ : s);
        return *this;
    }
    ModP& operator-=(const ModP& o) {
        v_ = static_cast<std::uint32_t>(v_ >= o.v_ ? v_ - o.v_ : v_ + p_ - o.v_);
        return *this;
    }
    ModP& operator*=(const ModP& o) {
        v_ = static_cast<std::uint32_t>(std::uint64_t(v_) * o.v_ % p_);
        return *this;
    }
    ModP& operator/=(const ModP& o) { return *this *= o.inverse(); }
    friend ModP operator+(ModP a, const ModP& b) { return a += b; }
    friend ModP operator-(ModP a, const ModP& b) { return a -= b; }
    friend ModP operator*(ModP a, const ModP& b) { return a *= b; }
    friend ModP operator/(ModP a, const ModP& b) { return a /= b; }
    bool operator==(const ModP&) const = default;

    // inverse by the extended Euclidean algorithm
    ModP inverse() const {
        long long r0 = static_cast<long long>(p_), r1 = v_, t0 = 0, t1 = 1;
        while (r1 != 0) {
            const long long q = r0 / r1;
            long long r2 = r0 - q * r1;
            r0 = r1;
            r1 = r2;
            long long t2 = t0 - q * t1;
            t0 = t1;
            t1 = t2;
        }
        if (r0 != 1) throw std::domain_error("ModP: zero has no inverse");
        return ModP(t0);
    }

    // field structure for the generic algorithms
    DivisionResult<ModP> divmod(const ModP& b) const { return {*this / b, zero()}; }
    int euclidean_norm() const { return is_zero() ? 0 : 1; }
    ModP unit_part() const { return is_zero() ? one() : *this; }
    ModP exact_div(const ModP& b) const { return *this / b; }

    std::string to_string() const { return std::to_string(v_); }

private:
    static inline thread_local std::uint64_t p_ = 2147483647;   // 2^31 - 1
    std::uint32_t v_ = 0;
};

static_assert(Field<ModP>);

// Elements of a prime field with a word-sized representation: Zmod<p> and ModP.
template<typename K>
concept WordPrimeField = Field<K> && requires(const K a, std::uint64_t v) {
    { K::current_modulus() } -> std::convertible_to<std::uint64_t>;
    { K::from_raw(v) } -> std::same_as<K>;
    { a.value() } -> std::convertible_to<std::uint64_t>;
};

} // namespace algebra
