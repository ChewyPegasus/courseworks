#pragma once

#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "../core/division_result.hpp"

template<typename Field>
class Polynomial {
public:
    Polynomial() = default;

    Polynomial(std::initializer_list<Field> coeffs) : coeffs_(coeffs) {
        normalize();
    }

    explicit Polynomial(const std::vector<Field>& coeffs) : coeffs_(coeffs) {
        normalize();
    }

    static Polynomial zero() {
        return Polynomial{};
    }

    static Polynomial one() {
        return Polynomial{Field::one()};
    }

    static Polynomial monomial(const Field& coeff, std::size_t degree) {
        std::vector<Field> coeffs(degree + 1, Field::zero());
        coeffs[degree] = coeff;
        return Polynomial(coeffs);
    }

    bool is_zero() const {
        return coeffs_.empty();
    }

    std::size_t degree() const {
        return is_zero() ? 0 : coeffs_.size() - 1;
    }

    Field leading() const {
        return is_zero() ? Field::zero() : coeffs_.back();
    }

    const std::vector<Field>& coeffs() const {
        return coeffs_;
    }

    Field coefficient(std::size_t i) const {
        return i < coeffs_.size() ? coeffs_[i] : Field::zero();
    }

    Polynomial operator+() const {
        return *this;
    }

    Polynomial operator-() const {
        std::vector<Field> result = coeffs_;
        for (auto& c : result) {
            c = -c;
        }
        return Polynomial(result);
    }

    Polynomial operator+(const Polynomial& other) const {
        std::size_t n = coeffs_.size() > other.coeffs_.size() ? coeffs_.size() : other.coeffs_.size();
        std::vector<Field> result(n, Field::zero());

        for (std::size_t i = 0; i < n; ++i) {
            result[i] = coefficient(i) + other.coefficient(i);
        }

        return Polynomial(result);
    }

    Polynomial operator-(const Polynomial& other) const {
        std::size_t n = coeffs_.size() > other.coeffs_.size() ? coeffs_.size() : other.coeffs_.size();
        std::vector<Field> result(n, Field::zero());

        for (std::size_t i = 0; i < n; ++i) {
            result[i] = coefficient(i) - other.coefficient(i);
        }

        return Polynomial(result);
    }

    Polynomial operator*(const Polynomial& other) const {
        if (is_zero() || other.is_zero()) {
            return zero();
        }

        std::vector<Field> result(degree() + other.degree() + 1, Field::zero());

        for (std::size_t i = 0; i < coeffs_.size(); ++i) {
            for (std::size_t j = 0; j < other.coeffs_.size(); ++j) {
                result[i + j] = result[i + j] + coeffs_[i] * other.coeffs_[j];
            }
        }

        return Polynomial(result);
    }

    Polynomial& operator+=(const Polynomial& other) {
        *this = *this + other;
        return *this;
    }

    Polynomial& operator-=(const Polynomial& other) {
        *this = *this - other;
        return *this;
    }

    Polynomial& operator*=(const Polynomial& other) {
        *this = *this * other;
        return *this;
    }

    bool operator==(const Polynomial& other) const {
        return coeffs_ == other.coeffs_;
    }

    bool operator!=(const Polynomial& other) const {
        return !(*this == other);
    }

private:
    std::vector<Field> coeffs_;

    void normalize() {
        while (!coeffs_.empty() && coeffs_.back() == Field::zero()) {
            coeffs_.pop_back();
        }
    }
};

template<typename Field>
inline std::size_t norm(const Polynomial<Field>& p) {
    return p.is_zero() ? 0 : p.degree();
}

template<typename Field>
inline DivisionResult<Polynomial<Field>> divide(const Polynomial<Field>& a, const Polynomial<Field>& b) {
    if (b.is_zero()) {
        throw std::runtime_error("Division by zero polynomial");
    }

    Polynomial<Field> q = Polynomial<Field>::zero();
    Polynomial<Field> r = a;

    while (!r.is_zero() && r.degree() >= b.degree()) {
        Field coeff = r.leading() / b.leading();
        std::size_t shift = r.degree() - b.degree();

        Polynomial<Field> term = Polynomial<Field>::monomial(coeff, shift);
        q += term;
        r -= term * b;
    }

    return { q, r };
}

template<typename Field>
inline std::ostream& operator<<(std::ostream& os, const Polynomial<Field>& p) {
    if (p.is_zero()) {
        os << "0";
        return os;
    }

    bool first = true;
    for (std::size_t i = p.coeffs().size(); i-- > 0;) {
        Field c = p.coefficient(i);
        if (c == Field::zero()) {
            continue;
        }

        if (!first) {
            os << " + ";
        }

        os << c;
        if (i >= 1) {
            os << "*x";
        }
        if (i >= 2) {
            os << "^" << i;
        }

        first = false;
    }

    return os;
}