#pragma once

// Packed monomials (Monagan, Pearce, 2007): N exponents and the total degree
// are stored in B-bit fields of 64-bit words, in a layout chosen for the
// monomial order O, so that
//   - comparison in O is a comparison of machine words (after an XOR mask);
//   - multiplication is one addition per word;
//   - divisibility is a SWAR test with guard bits, one subtraction per word.
//
// Layouts (fields from the most significant bits of word 0):
//   Lex      [x_1, ..., x_N, deg]
//   GrLex    [deg, x_1, ..., x_N]
//   GRevLex  [deg, x_N, ..., x_1] with the exponent fields complemented by
//            the comparison mask (a smaller exponent of the last variable
//            means a greater monomial);
//   other orders use the Lex layout and the generic comparison through
//   operator[] - correct, only slower.
//
// The top bit of every field is a guard bit and is always zero in a valid
// monomial; exponents and the total degree are therefore limited by
// 2^(B-1) - 1, and an overflow in a product is detected (std::overflow_error)
// instead of silently corrupting the neighbouring field.

#include <algorithm>
#include <array>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <stdexcept>
#include <string>

#include "monomial.hpp"
#include "order.hpp"

namespace algebra {

namespace detail {

// Field layout of a packed monomial (a separate complete type, so that the
// masks can be computed by constexpr functions).
template<std::size_t N, typename O, unsigned B>
struct PackedLayout {
    static constexpr std::size_t fields = N + 1;               // exponents and the degree
    static constexpr std::size_t per_word = 64 / B;
    static constexpr std::size_t words = (fields + per_word - 1) / per_word;
    static constexpr std::uint64_t field_mask = (1ULL << B) - 1;

    enum class Kind { lex, grlex, grevlex };
    static constexpr Kind kind = std::same_as<O, GrLex> ? Kind::grlex
                               : std::same_as<O, GRevLex> ? Kind::grevlex
                               : Kind::lex;

    // slot (position from the most significant field) of variable i and of the degree
    static constexpr std::size_t var_slot(std::size_t i) {
        return kind == Kind::lex ? i : kind == Kind::grlex ? i + 1 : N - i;
    }
    static constexpr std::size_t deg_slot = kind == Kind::lex ? N : 0;

    static constexpr std::size_t word_of(std::size_t slot) { return slot / per_word; }
    static constexpr unsigned shift_of(std::size_t slot) {
        return static_cast<unsigned>(64 - B * (slot % per_word + 1));
    }

    static constexpr std::array<std::uint64_t, words> make_guard() {
        std::array<std::uint64_t, words> g{};
        for (std::size_t s = 0; s < fields; ++s) g[word_of(s)] |= (1ULL << (B - 1)) << shift_of(s);
        return g;
    }
    static constexpr std::array<std::uint64_t, words> make_flip() {
        std::array<std::uint64_t, words> f{};
        if (kind == Kind::grevlex)
            for (std::size_t s = 0; s < fields; ++s)
                if (s != deg_slot) f[word_of(s)] |= field_mask << shift_of(s);
        return f;
    }
    static constexpr std::array<std::uint64_t, words> guard = make_guard();  // top bit of every used field
    static constexpr std::array<std::uint64_t, words> flip = make_flip();    // fields complemented for comparison
};

} // namespace detail

template<std::size_t N, typename O = GRevLex, unsigned B = 16>
    requires (N >= 1 && B >= 4 && B <= 32)
class PackedMonomial {
    using L = detail::PackedLayout<N, O, B>;
    static constexpr std::size_t words = L::words;
    static constexpr std::uint64_t field_mask = L::field_mask;
    static constexpr std::size_t deg_slot = L::deg_slot;
    static constexpr std::size_t var_slot(std::size_t i) { return L::var_slot(i); }
    static constexpr std::size_t word_of(std::size_t s) { return L::word_of(s); }
    static constexpr unsigned shift_of(std::size_t s) { return L::shift_of(s); }

public:
    using packed_order = O;
    static constexpr std::size_t nvars = N;
    static constexpr unsigned bits = B;
    static constexpr exponent_t max_exponent = (exponent_t(1) << (B - 1)) - 1;

public:
    constexpr PackedMonomial() = default;

    static constexpr PackedMonomial one() { return {}; }

    static constexpr PackedMonomial variable(std::size_t i, exponent_t k = 1) {
        if (i >= N) throw std::out_of_range("variable index out of range");
        PackedMonomial m;
        m.set(var_slot(i), k);
        m.set(deg_slot, k);
        return m;
    }

    static constexpr PackedMonomial from_exponents(std::span<const exponent_t> e) {
        PackedMonomial m;
        std::uint64_t deg = 0;
        for (std::size_t i = 0; i < e.size(); ++i) {
            if (e[i] == 0) continue;
            if (i >= N) throw std::out_of_range("too many exponents for PackedMonomial");
            m.set(var_slot(i), e[i]);
            deg += e[i];
        }
        if (deg > max_exponent) throw std::overflow_error("total degree does not fit into PackedMonomial");
        m.set(deg_slot, static_cast<exponent_t>(deg));
        return m;
    }

    constexpr std::size_t size() const { return N; }
    constexpr exponent_t operator[](std::size_t i) const { return i < N ? get(var_slot(i)) : 0; }
    constexpr std::uint64_t degree() const { return get(deg_slot); }
    constexpr bool is_one() const {
        for (std::uint64_t x : w_)
            if (x != 0) return false;
        return true;
    }

    std::array<exponent_t, N> exponents() const {
        std::array<exponent_t, N> e{};
        for (std::size_t i = 0; i < N; ++i) e[i] = (*this)[i];
        return e;
    }

    // one addition per word; the guard bits catch an overflow of any field
    friend constexpr PackedMonomial operator*(const PackedMonomial& a, const PackedMonomial& b) {
        PackedMonomial r;
        std::uint64_t overflow = 0;
        for (std::size_t k = 0; k < words; ++k) {
            r.w_[k] = a.w_[k] + b.w_[k];
            overflow |= r.w_[k] & L::guard[k];
        }
        if (overflow) throw std::overflow_error("exponent overflow in PackedMonomial");
        return r;
    }

    // this | m: in every field m - this does not borrow from the guard bit
    constexpr bool divides(const PackedMonomial& m) const {
        for (std::size_t k = 0; k < words; ++k)
            if ((((m.w_[k] | L::guard[k]) - w_[k]) & L::guard[k]) != L::guard[k]) return false;
        return true;
    }

    // exact quotient, precondition: b | a (then no field borrows)
    friend constexpr PackedMonomial operator/(const PackedMonomial& a, const PackedMonomial& b) {
        PackedMonomial r;
        for (std::size_t k = 0; k < words; ++k) r.w_[k] = a.w_[k] - b.w_[k];
        return r;
    }

    friend constexpr PackedMonomial lcm(const PackedMonomial& a, const PackedMonomial& b) {
        return combine(a, b, [](exponent_t x, exponent_t y) { return std::max(x, y); });
    }
    friend constexpr PackedMonomial gcd(const PackedMonomial& a, const PackedMonomial& b) {
        return combine(a, b, [](exponent_t x, exponent_t y) { return std::min(x, y); });
    }

    constexpr bool operator==(const PackedMonomial&) const = default;

    // comparison in the native order O: lexicographic comparison of the words
    // with the complemented fields
    constexpr std::strong_ordering compare_packed(const PackedMonomial& b) const {
        for (std::size_t k = 0; k < words; ++k) {
            const std::uint64_t x = w_[k] ^ L::flip[k], y = b.w_[k] ^ L::flip[k];
            if (x != y) return x <=> y;
        }
        return std::strong_ordering::equal;
    }

    std::size_t hash() const {
        std::size_t h = 0;
        for (std::uint64_t x : w_) h = h * 1000003u ^ std::hash<std::uint64_t>{}(x);
        return h;
    }

    std::string to_string(std::span<const std::string> names = {}) const {
        const auto e = exponents();
        return detail::monomial_to_string(e, names);
    }

private:
    std::array<std::uint64_t, words> w_{};

    constexpr exponent_t get(std::size_t slot) const {
        return static_cast<exponent_t>((w_[word_of(slot)] >> shift_of(slot)) & field_mask);
    }
    constexpr void set(std::size_t slot, exponent_t v) {
        if (v > max_exponent) throw std::overflow_error("exponent does not fit into PackedMonomial");
        std::uint64_t& x = w_[word_of(slot)];
        x = (x & ~(field_mask << shift_of(slot))) | (std::uint64_t(v) << shift_of(slot));
    }

    template<typename F>
    static constexpr PackedMonomial combine(const PackedMonomial& a, const PackedMonomial& b, F f) {
        PackedMonomial r;
        std::uint64_t deg = 0;
        for (std::size_t i = 0; i < N; ++i) {
            exponent_t e = f(a[i], b[i]);
            r.set(var_slot(i), e);
            deg += e;
        }
        if (deg > max_exponent) throw std::overflow_error("total degree does not fit into PackedMonomial");
        r.set(deg_slot, static_cast<exponent_t>(deg));
        return r;
    }
};

static_assert(MonomialType<PackedMonomial<4>>);
static_assert(MonomialOrder<GRevLex, PackedMonomial<4, GRevLex>>);
static_assert(MonomialOrder<Lex, PackedMonomial<7, Lex, 8>>);

} // namespace algebra
