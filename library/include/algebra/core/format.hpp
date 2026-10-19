#pragma once

// Text output: algebra::to_string for every type of the library, plus
// std::formatter (std::format / std::print, C++20/23) and operator<<.

#include <concepts>
#include <format>
#include <ostream>
#include <sstream>
#include <string>
#include <type_traits>

namespace algebra {

template<typename T>
std::string to_string(const T& x) {
    if constexpr (requires { { x.to_string() } -> std::convertible_to<std::string>; }) {
        return x.to_string();
    } else if constexpr (std::is_arithmetic_v<T>) {
        return std::to_string(x);
    } else if constexpr (requires { { x.str() } -> std::convertible_to<std::string>; }) {
        return x.str();  // Boost.Multiprecision numbers
    } else {
        std::ostringstream os;
        os << x;
        return os.str();
    }
}

// Marker for library classes that print themselves through to_string().
template<typename T>
concept SelfPrintable = requires(const T& x) {
    { x.to_string() } -> std::convertible_to<std::string>;
};

template<SelfPrintable T>
std::ostream& operator<<(std::ostream& os, const T& x) {
    return os << x.to_string();
}

namespace detail {

// Appends "c*mono" to out with proper signs; used by both polynomial classes.
// A coefficient whose text contains a space is a sum (e.g. a polynomial
// coefficient of R[x][y]) and is put in parentheses; a single term with a
// leading minus contributes the sign.
template<typename R>
void append_term(std::string& out, const R& c, const std::string& mono) {
    std::string cs = algebra::to_string(c);
    const bool compound = cs.find(' ') != std::string::npos;
    const bool negative = !compound && !cs.empty() && cs[0] == '-';
    if (negative) cs.erase(0, 1);
    if (compound) cs = "(" + cs + ")";
    if (out.empty()) {
        if (negative) out += "-";
    } else {
        out += negative ? " - " : " + ";
    }
    if (mono.empty()) out += cs;
    else if (cs == "1") out += mono;
    else out += cs + "*" + mono;
}

} // namespace detail

} // namespace algebra

template<algebra::SelfPrintable T>
struct std::formatter<T> : std::formatter<std::string> {
    auto format(const T& x, std::format_context& ctx) const {
        return std::formatter<std::string>::format(x.to_string(), ctx);
    }
};
