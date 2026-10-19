#pragma once

// Monomials x^a = x_1^{a_1} ... x_n^{a_n}, identified with exponent vectors
// a in N^n (Cox, Little, O'Shea, ch. 2). Two interchangeable representations:
//
//   DynMonomial       - number of variables is not fixed (std::vector, trailing
//                       zero exponents are not stored, so x_1 in k[x_1] and in
//                       k[x_1, x_2] is the same object);
//   StaticMonomial<N> - exactly N variables known at compile time
//                       (std::array, no heap allocation).
//
// Both cache the total degree |a| = a_1 + ... + a_n used by graded orders.

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace algebra {

using exponent_t = std::uint32_t;

template<typename M>
concept MonomialType = std::regular<M> && requires(const M a, const M b, std::size_t i,
                                                     std::span<const exponent_t> e) {
    { M::one() } -> std::same_as<M>;
    { M::variable(i) } -> std::same_as<M>;
    { M::from_exponents(e) } -> std::same_as<M>;
    { a.size() } -> std::convertible_to<std::size_t>;
    { a[i] } -> std::convertible_to<exponent_t>;
    { a.degree() } -> std::convertible_to<std::uint64_t>;
    { a.is_one() } -> std::convertible_to<bool>;
    { a * b } -> std::same_as<M>;
    { a / b } -> std::same_as<M>;
    { a.divides(b) } -> std::convertible_to<bool>;
    { lcm(a, b) } -> std::same_as<M>;
    { gcd(a, b) } -> std::same_as<M>;
};

namespace detail {

inline std::string monomial_to_string(std::span<const exponent_t> e, std::span<const std::string> names) {
    std::string s;
    for (std::size_t i = 0; i < e.size(); ++i) {
        if (e[i] == 0) continue;
        if (!s.empty()) s += '*';
        s += i < names.size() ? names[i] : "x" + std::to_string(i + 1);
        if (e[i] > 1) s += '^' + std::to_string(e[i]);
    }
    return s;
}

} // namespace detail

class DynMonomial {
public:
    DynMonomial() = default;
    DynMonomial(std::initializer_list<exponent_t> e) : e_(e) { normalize(); }
    explicit DynMonomial(std::vector<exponent_t> e) : e_(std::move(e)) { normalize(); }

    static DynMonomial one() { return {}; }
    static DynMonomial variable(std::size_t i, exponent_t k = 1) {
        std::vector<exponent_t> e(i + 1, 0);
        e[i] = k;
        return DynMonomial(std::move(e));
    }
    static DynMonomial from_exponents(std::span<const exponent_t> e) {
        return DynMonomial(std::vector<exponent_t>(e.begin(), e.end()));
    }

    std::size_t size() const { return e_.size(); }
    exponent_t operator[](std::size_t i) const { return i < e_.size() ? e_[i] : 0; }
    std::uint64_t degree() const { return deg_; }
    bool is_one() const { return e_.empty(); }
    std::span<const exponent_t> exponents() const { return e_; }

    friend DynMonomial operator*(const DynMonomial& a, const DynMonomial& b) {
        const DynMonomial& lo = a.e_.size() < b.e_.size() ? a : b;
        DynMonomial r = a.e_.size() < b.e_.size() ? b : a;
        for (std::size_t i = 0; i < lo.e_.size(); ++i) r.e_[i] += lo.e_[i];
        r.deg_ = a.deg_ + b.deg_;
        return r;
    }

    // this | m  <=>  a_i <= b_i for all i
    bool divides(const DynMonomial& m) const {
        if (e_.size() > m.e_.size() || deg_ > m.deg_) return false;
        for (std::size_t i = 0; i < e_.size(); ++i)
            if (e_[i] > m.e_[i]) return false;
        return true;
    }

    // exact quotient, precondition: b | a
    friend DynMonomial operator/(const DynMonomial& a, const DynMonomial& b) {
        DynMonomial r = a;
        for (std::size_t i = 0; i < b.e_.size(); ++i) r.e_[i] -= b.e_[i];
        r.deg_ = a.deg_ - b.deg_;
        r.trim();
        return r;
    }

    friend DynMonomial lcm(const DynMonomial& a, const DynMonomial& b) {
        std::vector<exponent_t> e(std::max(a.e_.size(), b.e_.size()));
        for (std::size_t i = 0; i < e.size(); ++i) e[i] = std::max(a[i], b[i]);
        return DynMonomial(std::move(e));
    }

    friend DynMonomial gcd(const DynMonomial& a, const DynMonomial& b) {
        std::vector<exponent_t> e(std::min(a.e_.size(), b.e_.size()));
        for (std::size_t i = 0; i < e.size(); ++i) e[i] = std::min(a.e_[i], b.e_[i]);
        return DynMonomial(std::move(e));
    }

    bool operator==(const DynMonomial&) const = default;

    std::size_t hash() const {
        std::size_t h = 0;
        for (exponent_t x : e_) h = h * 1000003u ^ std::hash<exponent_t>{}(x);
        return h;
    }

    std::string to_string(std::span<const std::string> names = {}) const {
        return detail::monomial_to_string(e_, names);
    }

private:
    std::vector<exponent_t> e_;
    std::uint64_t deg_ = 0;

    void trim() {
        while (!e_.empty() && e_.back() == 0) e_.pop_back();
    }
    void normalize() {
        trim();
        deg_ = 0;
        for (exponent_t x : e_) deg_ += x;
    }
};

template<std::size_t N>
class StaticMonomial {
public:
    static constexpr std::size_t nvars = N;

    constexpr StaticMonomial() = default;
    constexpr StaticMonomial(std::initializer_list<exponent_t> e) {
        if (e.size() > N) throw std::out_of_range("too many exponents for StaticMonomial");
        std::copy(e.begin(), e.end(), e_.begin());
        recompute();
    }

    static constexpr StaticMonomial one() { return {}; }
    static constexpr StaticMonomial variable(std::size_t i, exponent_t k = 1) {
        if (i >= N) throw std::out_of_range("variable index out of range");
        StaticMonomial m;
        m.e_[i] = k;
        m.deg_ = k;
        return m;
    }
    static constexpr StaticMonomial from_exponents(std::span<const exponent_t> e) {
        StaticMonomial m;
        for (std::size_t i = 0; i < e.size(); ++i) {
            if (i >= N) {
                if (e[i] != 0) throw std::out_of_range("too many exponents for StaticMonomial");
                continue;
            }
            m.e_[i] = e[i];
        }
        m.recompute();
        return m;
    }

    constexpr std::size_t size() const { return N; }
    constexpr exponent_t operator[](std::size_t i) const { return i < N ? e_[i] : 0; }
    constexpr std::uint64_t degree() const { return deg_; }
    constexpr bool is_one() const { return deg_ == 0; }
    constexpr std::span<const exponent_t> exponents() const { return e_; }

    friend constexpr StaticMonomial operator*(const StaticMonomial& a, const StaticMonomial& b) {
        StaticMonomial r;
        for (std::size_t i = 0; i < N; ++i) r.e_[i] = a.e_[i] + b.e_[i];
        r.deg_ = a.deg_ + b.deg_;
        return r;
    }

    constexpr bool divides(const StaticMonomial& m) const {
        if (deg_ > m.deg_) return false;
        for (std::size_t i = 0; i < N; ++i)
            if (e_[i] > m.e_[i]) return false;
        return true;
    }

    friend constexpr StaticMonomial operator/(const StaticMonomial& a, const StaticMonomial& b) {
        StaticMonomial r;
        for (std::size_t i = 0; i < N; ++i) r.e_[i] = a.e_[i] - b.e_[i];
        r.deg_ = a.deg_ - b.deg_;
        return r;
    }

    friend constexpr StaticMonomial lcm(const StaticMonomial& a, const StaticMonomial& b) {
        StaticMonomial r;
        for (std::size_t i = 0; i < N; ++i) r.e_[i] = std::max(a.e_[i], b.e_[i]);
        r.recompute();
        return r;
    }

    friend constexpr StaticMonomial gcd(const StaticMonomial& a, const StaticMonomial& b) {
        StaticMonomial r;
        for (std::size_t i = 0; i < N; ++i) r.e_[i] = std::min(a.e_[i], b.e_[i]);
        r.recompute();
        return r;
    }

    constexpr bool operator==(const StaticMonomial&) const = default;

    std::size_t hash() const {
        std::size_t h = 0;
        for (exponent_t x : e_) h = h * 1000003u ^ std::hash<exponent_t>{}(x);
        return h;
    }

    std::string to_string(std::span<const std::string> names = {}) const {
        return detail::monomial_to_string(e_, names);
    }

private:
    std::array<exponent_t, N> e_{};
    std::uint64_t deg_ = 0;

    constexpr void recompute() {
        deg_ = 0;
        for (exponent_t x : e_) deg_ += x;
    }
};

static_assert(MonomialType<DynMonomial>);
static_assert(MonomialType<StaticMonomial<3>>);

} // namespace algebra

template<algebra::MonomialType M>
    requires requires(const M m) { { m.hash() } -> std::convertible_to<std::size_t>; }
struct std::hash<M> {
    std::size_t operator()(const M& m) const { return m.hash(); }
};
