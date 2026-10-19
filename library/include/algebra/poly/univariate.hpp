#pragma once

// Dense univariate polynomials R[x] over a commutative ring R.
//
// Storage: coefficient vector c[0..n], c[i] is the coefficient of x^i, the
// leading coefficient c[n] is non-zero (the zero polynomial is the empty
// vector, its degree is -1, playing the role of -infinity).
//
// The algebraic category of R[x] is derived from that of R:
//   R field             -> R[x] Euclidean domain (division with remainder);
//   R GCD domain        -> R[x] GCD domain (primitive remainder sequences);
//   R integral domain   -> R[x] integral domain;
//   otherwise           -> commutative ring.

#include <algorithm>
#include <cstddef>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "../core/accumulator.hpp"
#include "../core/concepts.hpp"
#include "../core/format.hpp"
#include "../rings/gcd.hpp"
#include "ntt.hpp"

namespace algebra {

template<CommutativeRing R>
using upoly_category_t =
    std::conditional_t<Field<R>, euclidean_domain_tag,
    std::conditional_t<GCDDomain<R>, gcd_domain_tag,
    std::conditional_t<IntegralDomain<R>, integral_domain_tag, commutative_ring_tag>>>;

template<CommutativeRing R>
class UPoly;

template<CommutativeRing R>
std::vector<R> mul_schoolbook(const std::vector<R>& a, const std::vector<R>& b);

template<CommutativeRing R>
std::vector<R> mul_karatsuba(const std::vector<R>& a, const std::vector<R>& b, std::size_t threshold);

inline constexpr std::size_t default_karatsuba_threshold = 16;  // chosen experimentally (coursework, ch. 4)
inline constexpr std::size_t default_ntt_threshold = 64;        // shorter operand length from which NTT is used

namespace detail {
template<typename T>
inline constexpr bool is_zmod = false;
template<std::uint64_t N>
inline constexpr bool is_zmod<Zmod<N>> = true;
} // namespace detail

// Multiplication of coefficient vectors with the algorithm chosen by the
// coefficient ring and the length: NTT over Z_n for long operands, otherwise
// Karatsuba (which itself falls back to the schoolbook method).
template<CommutativeRing R>
std::vector<R> multiply_coefficients(const std::vector<R>& a, const std::vector<R>& b) {
    if constexpr (detail::is_zmod<R>) {
        if (std::min(a.size(), b.size()) >= default_ntt_threshold && ntt_applicable<R::modulus>(a.size(), b.size()))
            return mul_ntt(a, b);
    }
    return mul_karatsuba(a, b, default_karatsuba_threshold);
}

template<CommutativeRing R>
class UPoly {
public:
    using coefficient_type = R;
    using algebra_category = upoly_category_t<R>;
    static constexpr std::uint64_t characteristic = characteristic_v<R>;

    UPoly() = default;
    UPoly(R c) { if (!algebra::is_zero(c)) c_.push_back(std::move(c)); }
    UPoly(std::initializer_list<R> coeffs) : c_(coeffs) { trim(); }
    explicit UPoly(std::vector<R> coeffs) : c_(std::move(coeffs)) { trim(); }

    static UPoly zero() { return UPoly(); }
    static UPoly one() { return UPoly(algebra::one<R>()); }
    static UPoly x() { return monomial(algebra::one<R>(), 1); }
    static UPoly monomial(R c, std::size_t k) {
        if (algebra::is_zero(c)) return UPoly();
        std::vector<R> v(k + 1, algebra::zero<R>());
        v[k] = std::move(c);
        UPoly p;
        p.c_ = std::move(v);
        return p;
    }

    // ---- access -----------------------------------------------------------
    bool is_zero() const { return c_.empty(); }
    long long degree() const { return static_cast<long long>(c_.size()) - 1; }
    std::size_t size() const { return c_.size(); }
    const std::vector<R>& coeffs() const { return c_; }
    R coeff(std::size_t i) const { return i < c_.size() ? c_[i] : algebra::zero<R>(); }
    R leading_coefficient() const { return c_.empty() ? algebra::zero<R>() : c_.back(); }
    bool is_constant() const { return c_.size() <= 1; }

    // ---- ring operations ----------------------------------------------------
    UPoly operator-() const {
        UPoly r = *this;
        for (auto& c : r.c_) c = -c;
        return r;
    }

    UPoly& operator+=(const UPoly& o) {
        if (o.c_.size() > c_.size()) c_.resize(o.c_.size(), algebra::zero<R>());
        for (std::size_t i = 0; i < o.c_.size(); ++i) c_[i] += o.c_[i];
        trim();
        return *this;
    }
    UPoly& operator-=(const UPoly& o) {
        if (o.c_.size() > c_.size()) c_.resize(o.c_.size(), algebra::zero<R>());
        for (std::size_t i = 0; i < o.c_.size(); ++i) c_[i] -= o.c_[i];
        trim();
        return *this;
    }
    UPoly& operator*=(const UPoly& o) {
        c_ = multiply_coefficients(c_, o.c_);
        trim();
        return *this;
    }
    UPoly& operator*=(const R& s) {
        if (algebra::is_zero(s)) { c_.clear(); return *this; }
        for (auto& c : c_) c *= s;
        trim();
        return *this;
    }

    friend UPoly operator+(UPoly a, const UPoly& b) { return a += b; }
    friend UPoly operator-(UPoly a, const UPoly& b) { return a -= b; }
    friend UPoly operator*(const UPoly& a, const UPoly& b) { UPoly r = a; return r *= b; }
    friend UPoly operator*(UPoly a, const R& s) { return a *= s; }
    friend UPoly operator*(const R& s, UPoly a) { return a *= s; }

    bool operator==(const UPoly&) const = default;

    // multiplication by x^k
    UPoly shift(std::size_t k) const {
        if (is_zero()) return *this;
        UPoly r;
        r.c_.assign(k, algebra::zero<R>());
        r.c_.insert(r.c_.end(), c_.begin(), c_.end());
        return r;
    }

    // ---- division -----------------------------------------------------------

    // Division with remainder over a field: a = q*b + r, deg r < deg b.
    DivisionResult<UPoly> divmod(const UPoly& b) const requires Field<R> {
        if (b.is_zero()) throw std::domain_error("polynomial division by zero");
        if (degree() < b.degree()) return {UPoly(), *this};
        const R inv_lc = algebra::one<R>() / b.c_.back();
        std::vector<R> r = c_;
        std::vector<R> q(c_.size() - b.c_.size() + 1, algebra::zero<R>());
        const std::size_t db = b.c_.size() - 1;
        for (std::size_t k = q.size(); k-- > 0;) {
            R t = r[k + db] * inv_lc;
            if (algebra::is_zero(t)) continue;
            for (std::size_t j = 0; j <= db; ++j) r[k + j] -= t * b.c_[j];
            q[k] = std::move(t);
        }
        r.resize(db);
        return {UPoly(std::move(q)), UPoly(std::move(r))};
    }

    // Pseudo-division over any commutative ring:
    // lc(b)^(deg a - deg b + 1) * a = q*b + r, deg r < deg b.
    // No division in R is needed (Knuth, TAOCP vol. 2, Algorithm 4.6.1R).
    DivisionResult<UPoly> pseudo_divmod(const UPoly& b) const {
        if (b.is_zero()) throw std::domain_error("polynomial division by zero");
        if (degree() < b.degree()) {
            // lc(b)^0 * a = 0*b + a is the convention for deg a < deg b
            return {UPoly(), *this};
        }
        const R& l = b.c_.back();
        const long long n = b.degree();
        std::vector<R> r = c_;
        std::vector<R> q(static_cast<std::size_t>(degree() - n + 1), algebra::zero<R>());
        long long e = degree() - n + 1;
        long long dr = degree();
        while (dr >= n) {
            const R t = r[static_cast<std::size_t>(dr)];
            const std::size_t k = static_cast<std::size_t>(dr - n);
            for (auto& x : q) x *= l;
            q[k] += t;
            for (long long j = 0; j <= dr; ++j) r[static_cast<std::size_t>(j)] *= l;
            for (long long j = 0; j <= n; ++j) r[k + static_cast<std::size_t>(j)] -= t * b.c_[static_cast<std::size_t>(j)];
            --e;
            while (dr >= 0 && algebra::is_zero(r[static_cast<std::size_t>(dr)])) --dr;
        }
        r.resize(static_cast<std::size_t>(std::max<long long>(dr + 1, 0)));
        UPoly qq(std::move(q)), rr(std::move(r));
        if (e > 0) {
            R f = algebra::power(l, static_cast<unsigned long long>(e));
            qq *= f;
            rr *= f;
        }
        return {std::move(qq), std::move(rr)};
    }

    // Exact division (precondition: b divides *this) over an integral domain
    // whose coefficients support exact division (Z, fields, Z[x], ...).
    UPoly exact_div(const UPoly& b) const requires IntegralDomain<R> {
        if (b.is_zero()) throw std::domain_error("polynomial division by zero");
        if (is_zero()) return UPoly();
        if (degree() < b.degree()) throw std::domain_error("exact_div: not divisible");
        const std::size_t db = b.c_.size() - 1;
        std::vector<R> r = c_;
        std::vector<R> q(c_.size() - db, algebra::zero<R>());
        for (std::size_t k = q.size(); k-- > 0;) {
            if (algebra::is_zero(r[k + db])) continue;
            R t = algebra::exact_div(r[k + db], b.c_.back());
            for (std::size_t j = 0; j <= db; ++j) r[k + j] -= t * b.c_[j];
            q[k] = std::move(t);
        }
        return UPoly(std::move(q));
    }

    long long euclidean_norm() const requires Field<R> { return degree(); }

    // a = unit_part(a) * normal(a): monic over a field, positive leading
    // coefficient over Z.
    UPoly unit_part() const requires IntegralDomain<R> {
        if (is_zero()) return one();
        if constexpr (Field<R>) return UPoly(c_.back());
        else return UPoly(algebra::unit_part(c_.back()));
    }

    // ---- content and gcd over a GCD domain -----------------------------------

    R content() const requires GCDDomain<R> {
        R g = algebra::zero<R>();
        for (const auto& c : c_) {
            g = algebra::gcd(g, c);
            if (algebra::is_one(g)) break;
        }
        return g;
    }

    UPoly primitive_part() const requires GCDDomain<R> {
        if (is_zero()) return *this;
        R g = content();
        UPoly r = *this;
        for (auto& c : r.c_) c = algebra::exact_div(c, g);
        return algebra::normal_part(r);
    }

    // gcd in R[x] for a non-field GCD domain R by the primitive PRS:
    // gcd(a, b) = gcd(cont a, cont b) * gcd(pp a, pp b).
    static UPoly gcd(const UPoly& a, const UPoly& b) requires (GCDDomain<R> && !Field<R>) {
        if (a.is_zero()) return algebra::normal_part(b);
        if (b.is_zero()) return algebra::normal_part(a);
        R c = algebra::gcd(a.content(), b.content());
        UPoly f = a.primitive_part(), g = b.primitive_part();
        if (f.degree() < g.degree()) std::swap(f, g);
        while (!g.is_zero()) {
            UPoly r = f.pseudo_divmod(g).remainder;
            f = std::move(g);
            g = r.is_zero() ? r : r.primitive_part();
        }
        return algebra::normal_part(f.primitive_part() * c);
    }

    // ---- calculus and evaluation --------------------------------------------

    UPoly derivative() const {
        if (c_.size() <= 1) return UPoly();
        std::vector<R> d(c_.size() - 1);
        for (std::size_t i = 1; i < c_.size(); ++i) d[i - 1] = c_[i] * from_int<R>(static_cast<long long>(i));
        return UPoly(std::move(d));
    }

    // Horner's scheme; S is any ring containing R (R itself, a matrix ring, R[y]...).
    template<typename S = R>
    S operator()(const S& point) const {
        S result = algebra::zero<S>();
        for (std::size_t i = c_.size(); i-- > 0;) {
            result = result * point + S(c_[i]);
        }
        return result;
    }

    UPoly compose(const UPoly& g) const { return (*this)(g); }

    UPoly monic() const requires Field<R> {
        if (is_zero()) return *this;
        return *this * (algebra::one<R>() / c_.back());
    }

    std::string to_string(const std::string& var = "x") const;

private:
    std::vector<R> c_;

    void trim() {
        while (!c_.empty() && algebra::is_zero(c_.back())) c_.pop_back();
    }
};

// ---- multiplication algorithms ------------------------------------------------

namespace detail {

// Convolution r[k] = sum_{i+j=k} a[i] b[j] computed coefficient by coefficient,
// so that every r[k] is one sum of products formed by an Accumulator (delayed
// modular reduction for Zmod, 128-bit sums for small Integers).
template<CommutativeRing R>
std::vector<R> convolution(const R* a, std::size_t n, const R* b, std::size_t m) {
    std::vector<R> r;
    r.reserve(n + m - 1);
    Accumulator<R> acc;
    for (std::size_t k = 0; k + 1 < n + m; ++k) {
        acc.reset();
        const std::size_t lo = k + 1 > m ? k + 1 - m : 0;
        const std::size_t hi = k < n - 1 ? k : n - 1;
        for (std::size_t i = lo; i <= hi; ++i) acc.add_mul(a[i], b[k - i]);
        r.push_back(acc.value());
    }
    return r;
}

} // namespace detail

// Classical O(n*m) multiplication.
template<CommutativeRing R>
std::vector<R> mul_schoolbook(const std::vector<R>& a, const std::vector<R>& b) {
    if (a.empty() || b.empty()) return {};
    return detail::convolution(a.data(), a.size(), b.data(), b.size());
}

namespace detail {

// Karatsuba for operands of equal length n: 3 recursive products instead of 4,
// T(n) = 3T(n/2) + O(n) = O(n^log2(3)) = O(n^1.585).
template<CommutativeRing R>
std::vector<R> karatsuba_equal(const R* a, const R* b, std::size_t n, std::size_t threshold) {
    if (n <= threshold) return convolution(a, n, b, n);
    const std::size_t k = n / 2, h = n - k;  // low part k, high part h >= k
    std::vector<R> z0 = karatsuba_equal(a, b, k, threshold);
    std::vector<R> z2 = karatsuba_equal(a + k, b + k, h, threshold);
    std::vector<R> sa(a + k, a + n), sb(b + k, b + n);
    for (std::size_t i = 0; i < k; ++i) { sa[i] += a[i]; sb[i] += b[i]; }
    std::vector<R> z1 = karatsuba_equal(sa.data(), sb.data(), h, threshold);
    for (std::size_t i = 0; i < z0.size(); ++i) z1[i] -= z0[i];
    for (std::size_t i = 0; i < z2.size(); ++i) z1[i] -= z2[i];

    std::vector<R> r(2 * n - 1, zero<R>());
    for (std::size_t i = 0; i < z0.size(); ++i) r[i] += z0[i];
    for (std::size_t i = 0; i < z1.size(); ++i) r[i + k] += z1[i];
    for (std::size_t i = 0; i < z2.size(); ++i) r[i + 2 * k] += z2[i];
    return r;
}

} // namespace detail

// Karatsuba multiplication; unbalanced operands are cut into blocks of the
// shorter length, short operands fall back to the schoolbook method.
template<CommutativeRing R>
std::vector<R> mul_karatsuba(const std::vector<R>& a, const std::vector<R>& b, std::size_t threshold) {
    if (a.empty() || b.empty()) return {};
    const std::vector<R>& lo = a.size() <= b.size() ? a : b;
    const std::vector<R>& hi = a.size() <= b.size() ? b : a;
    const std::size_t m = lo.size();
    if (m <= threshold) return mul_schoolbook(a, b);

    std::vector<R> r(a.size() + b.size() - 1, zero<R>());
    std::vector<R> block(m);
    for (std::size_t start = 0; start < hi.size(); start += m) {
        const std::size_t len = std::min(m, hi.size() - start);
        std::fill(block.begin(), block.end(), zero<R>());
        std::copy(hi.begin() + static_cast<std::ptrdiff_t>(start),
                  hi.begin() + static_cast<std::ptrdiff_t>(start + len), block.begin());
        std::vector<R> part = detail::karatsuba_equal(lo.data(), block.data(), m, threshold);
        for (std::size_t i = 0; i < part.size() && start + i < r.size(); ++i) r[start + i] += part[i];
    }
    return r;
}

// ---- printing ------------------------------------------------------------------

template<CommutativeRing R>
std::string UPoly<R>::to_string(const std::string& var) const {
    if (c_.empty()) return "0";
    std::string out;
    for (std::size_t i = c_.size(); i-- > 0;) {
        if (algebra::is_zero(c_[i])) continue;
        std::string mono = i == 0 ? "" : (i == 1 ? var : var + "^" + std::to_string(i));
        detail::append_term(out, c_[i], mono);
    }
    return out;
}

} // namespace algebra
