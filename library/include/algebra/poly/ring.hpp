#pragma once

// Polynomial ring R[x_1, ..., x_n] as an object: names of variables,
// construction of variables, parsing and printing.
//
//   PolynomialRing<Rational, Lex> ring{"x", "y", "z"};
//   auto [x, y, z] = ring.vars<3>();
//   auto f = ring("x^2*y - 3/4*z + 1");          // throws on error
//   auto g = ring.parse("x^2 + (y");             // std::expected<P, ParseError>
//   std::println("{}", ring.to_string(f * g.value()));
//
// The parser is a recursive-descent parser for the grammar
//   expr    := ['+'|'-'] term (('+'|'-') term)*
//   term    := power (('*'|'/') power | power)*      (juxtaposition = product)
//   power   := primary ['^' integer]
//   primary := integer | identifier | '(' expr ')' | '-' power
// Integers are converted into R by Horner's rule (value = 10*value + digit), so
// the same parser works for Q, Z, GF(p) and polynomial coefficient rings;
// division is allowed only by non-zero constants and only over a field.

#include <array>
#include <cctype>
#include <cstddef>
#include <expected>
#include <initializer_list>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "../core/concepts.hpp"
#include "polynomial.hpp"

namespace algebra {

struct ParseError {
    std::size_t position;
    std::string message;
};

template<CommutativeRing R, typename O = GRevLex, MonomialType M = DynMonomial>
    requires MonomialOrder<O, M>
class PolynomialRing {
public:
    using poly_type = Polynomial<R, O, M>;
    using coefficient_type = R;
    using order_type = O;
    using monomial_type = M;

    explicit PolynomialRing(std::vector<std::string> names) : names_(std::move(names)) {
        if constexpr (requires { M::nvars; }) {
            if (names_.size() > M::nvars) throw std::invalid_argument("more variables than the monomial type supports");
        }
    }
    PolynomialRing(std::initializer_list<std::string_view> names)
        : PolynomialRing(std::vector<std::string>(names.begin(), names.end())) {}

    std::size_t nvars() const { return names_.size(); }
    const std::vector<std::string>& names() const { return names_; }

    std::optional<std::size_t> index_of(std::string_view name) const {
        for (std::size_t i = 0; i < names_.size(); ++i)
            if (names_[i] == name) return i;
        return std::nullopt;
    }

    poly_type var(std::size_t i) const {
        if (i >= names_.size()) throw std::out_of_range("variable index out of range");
        return poly_type::variable(i);
    }
    poly_type var(std::string_view name) const {
        auto i = index_of(name);
        if (!i) throw std::invalid_argument("unknown variable " + std::string(name));
        return poly_type::variable(*i);
    }

    // auto [x, y, z] = ring.vars<3>();
    template<std::size_t K>
    std::array<poly_type, K> vars() const {
        std::array<poly_type, K> v;
        for (std::size_t i = 0; i < K; ++i) v[i] = var(i);
        return v;
    }

    std::expected<poly_type, ParseError> parse(std::string_view text) const {
        Parser p{*this, text};
        auto result = p.expression();
        if (!result) return result;
        p.skip_ws();
        if (p.pos != text.size()) return std::unexpected(p.error("unexpected character"));
        return result;
    }

    poly_type operator()(std::string_view text) const {
        auto result = parse(text);
        if (!result)
            throw std::invalid_argument("parse error at " + std::to_string(result.error().position) + ": " +
                                        result.error().message);
        return std::move(*result);
    }

    std::vector<poly_type> operator()(std::initializer_list<std::string_view> texts) const {
        std::vector<poly_type> v;
        for (auto t : texts) v.push_back((*this)(t));
        return v;
    }

    std::string to_string(const poly_type& p) const { return p.to_string(names_); }

private:
    std::vector<std::string> names_;

    struct Parser {
        const PolynomialRing& ring;
        std::string_view s;
        std::size_t pos = 0;
        using Result = std::expected<poly_type, ParseError>;

        void skip_ws() {
            while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
        }
        bool eat(char c) {
            skip_ws();
            if (pos < s.size() && s[pos] == c) { ++pos; return true; }
            return false;
        }
        bool starts_primary() {
            skip_ws();
            if (pos >= s.size()) return false;
            unsigned char c = static_cast<unsigned char>(s[pos]);
            return std::isalnum(c) || c == '_' || c == '(';
        }
        ParseError error(std::string msg) const { return {pos, std::move(msg)}; }

        Result expression() {
            bool negate = eat('-');
            if (!negate) eat('+');
            Result acc = term();
            if (!acc) return acc;
            if (negate) *acc = -*acc;
            while (true) {
                if (eat('+')) {
                    Result t = term();
                    if (!t) return t;
                    *acc += *t;
                } else if (eat('-')) {
                    Result t = term();
                    if (!t) return t;
                    *acc -= *t;
                } else {
                    return acc;
                }
            }
        }

        Result term() {
            Result acc = power();
            if (!acc) return acc;
            while (true) {
                if (eat('*')) {
                    Result f = power();
                    if (!f) return f;
                    *acc *= *f;
                } else if (eat('/')) {
                    std::size_t at = pos;
                    Result f = power();
                    if (!f) return f;
                    if constexpr (Field<R>) {
                        if (!f->is_constant() || f->is_zero())
                            return std::unexpected(ParseError{at, "division only by a non-zero constant"});
                        *acc *= algebra::one<R>() / f->leading_coefficient();
                    } else {
                        return std::unexpected(ParseError{at, "division requires a coefficient field"});
                    }
                } else if (starts_primary()) {
                    Result f = power();  // implicit multiplication: 2x, 3(x+y)
                    if (!f) return f;
                    *acc *= *f;
                } else {
                    return acc;
                }
            }
        }

        Result power() {
            Result base = primary();
            if (!base) return base;
            if (eat('^')) {
                skip_ws();
                if (pos >= s.size() || !std::isdigit(static_cast<unsigned char>(s[pos])))
                    return std::unexpected(error("exponent must be a non-negative integer"));
                unsigned long long e = 0;
                while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos])))
                    e = e * 10 + static_cast<unsigned long long>(s[pos++] - '0');
                return algebra::power(*base, e);
            }
            return base;
        }

        Result primary() {
            skip_ws();
            if (pos >= s.size()) return std::unexpected(error("unexpected end of input"));
            unsigned char c = static_cast<unsigned char>(s[pos]);
            if (c == '(') {
                ++pos;
                Result e = expression();
                if (!e) return e;
                if (!eat(')')) return std::unexpected(error("expected ')'"));
                return e;
            }
            if (c == '-') {
                ++pos;
                Result p = power();
                if (!p) return p;
                return -*p;
            }
            if (std::isdigit(c)) {
                const R ten = from_int<R>(10);
                R value = algebra::zero<R>();
                while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos])))
                    value = value * ten + from_int<R>(s[pos++] - '0');
                return poly_type(std::move(value));
            }
            if (std::isalpha(c) || c == '_') {
                std::size_t start = pos;
                while (pos < s.size() && (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_')) ++pos;
                std::string_view name = s.substr(start, pos - start);
                auto i = ring.index_of(name);
                if (!i) return std::unexpected(ParseError{start, "unknown variable '" + std::string(name) + "'"});
                return poly_type::variable(*i);
            }
            return std::unexpected(error("unexpected character"));
        }
    };
};

} // namespace algebra
