#pragma once

// Sparse multivariate polynomials k[x_1, ..., x_n].
//
//   Polynomial<R, Order, Monomial>
//     R        - coefficient ring (any commutative ring of the library:
//                Integer, Rational, GFp<p>, UPoly<...>, Polynomial<...>);
//     Order    - monomial order (Lex, GrLex, GRevLex, BlockOrder<...>);
//     Monomial - monomial representation (DynMonomial, StaticMonomial<N>).
//
// A polynomial is a list of terms c * x^a with non-zero coefficients and
// distinct monomials, sorted in ASCENDING order w.r.t. Order. The leading term
// LT(f) (Cox: LT, LM, LC, multideg) is therefore the last element: reading it
// is O(1) and removing it is an O(1) pop_back, which is exactly what the
// division algorithm and, later, Buchberger's algorithm do in their inner loop.
// Since monomial orders are compatible with multiplication, multiplying all
// terms by one term keeps the list sorted, so f * (c x^a) is a linear pass.

#include <algorithm>
#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <queue>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "../core/accumulator.hpp"
#include "../core/concepts.hpp"
#include "../core/format.hpp"
#include "../rings/gcd.hpp"
#include "monomial.hpp"
#include "order.hpp"

namespace algebra {

template<CommutativeRing R, typename O = GRevLex, MonomialType M = DynMonomial>
    requires MonomialOrder<O, M>
class Polynomial {
public:
    using coefficient_type = R;
    using order_type = O;
    using monomial_type = M;
    using algebra_category = std::conditional_t<IntegralDomain<R>, integral_domain_tag, commutative_ring_tag>;
    static constexpr std::uint64_t characteristic = characteristic_v<R>;

    struct Term {
        M monomial;
        R coefficient;
        bool operator==(const Term&) const = default;
    };

    // ---- construction -----------------------------------------------------------

    Polynomial() = default;
    Polynomial(R c) { if (!algebra::is_zero(c)) terms_.push_back({M::one(), std::move(c)}); }
    Polynomial(R c, M m) { if (!algebra::is_zero(c)) terms_.push_back({std::move(m), std::move(c)}); }
    Polynomial(long long n) requires (!std::same_as<R, long long>) : Polynomial(from_int<R>(n)) {}

    static Polynomial zero() { return Polynomial(); }
    static Polynomial one() { return Polynomial(algebra::one<R>()); }
    static Polynomial variable(std::size_t i) { return Polynomial(algebra::one<R>(), M::variable(i)); }
    static Polynomial term(R c, M m) { return Polynomial(std::move(c), std::move(m)); }

    // Terms in any order, possibly repeated monomials and zero coefficients.
    static Polynomial from_terms(std::vector<Term> terms) {
        std::ranges::sort(terms, [](const Term& a, const Term& b) { return O{}(a.monomial, b.monomial) < 0; });
        Polynomial p;
        for (auto& t : terms) {
            if (!p.terms_.empty() && p.terms_.back().monomial == t.monomial) {
                p.terms_.back().coefficient += t.coefficient;
                if (algebra::is_zero(p.terms_.back().coefficient)) p.terms_.pop_back();
            } else if (!algebra::is_zero(t.coefficient)) {
                p.terms_.push_back(std::move(t));
            }
        }
        return p;
    }

    // Trusted constructor: terms already ascending, distinct, non-zero.
    static Polynomial from_sorted_terms(std::vector<Term> ascending) {
        Polynomial p;
        p.terms_ = std::move(ascending);
        return p;
    }

    // ---- access (Cox's notation) ---------------------------------------------------

    bool is_zero() const { return terms_.empty(); }
    bool is_constant() const { return terms_.empty() || (terms_.size() == 1 && terms_[0].monomial.is_one()); }
    std::size_t size() const { return terms_.size(); }
    const std::vector<Term>& terms() const { return terms_; }      // ascending
    auto terms_desc() const { return terms_ | std::views::reverse; }  // descending

    const Term& leading_term() const { require_nonzero(); return terms_.back(); }
    const M& leading_monomial() const { require_nonzero(); return terms_.back().monomial; }
    const R& leading_coefficient() const { require_nonzero(); return terms_.back().coefficient; }
    const M& multidegree() const { return leading_monomial(); }

    std::uint64_t total_degree() const {
        std::uint64_t d = 0;
        for (const auto& t : terms_) d = std::max<std::uint64_t>(d, t.monomial.degree());
        return d;
    }

    exponent_t degree(std::size_t var) const {
        exponent_t d = 0;
        for (const auto& t : terms_) d = std::max(d, t.monomial[var]);
        return d;
    }

    // number of variables that actually occur (1 + index of the last one)
    std::size_t nvars() const {
        std::size_t n = 0;
        for (const auto& t : terms_)
            for (std::size_t i = t.monomial.size(); i-- > n;)
                if (t.monomial[i] != 0) { n = i + 1; break; }
        return n;
    }

    R coefficient(const M& m) const {
        auto it = std::ranges::lower_bound(terms_, m, [](const M& a, const M& b) { return O{}(a, b) < 0; }, &Term::monomial);
        return (it != terms_.end() && it->monomial == m) ? it->coefficient : algebra::zero<R>();
    }

    // C++23 multidimensional subscript: p[2, 0, 1] is the coefficient of x^2 z.
    template<std::convertible_to<exponent_t>... E>
    R operator[](E... exponents) const {
        const exponent_t e[] = {static_cast<exponent_t>(exponents)...};
        return coefficient(M::from_exponents(e));
    }

    // ---- ring operations ----------------------------------------------------------------

    Polynomial operator-() const {
        Polynomial r = *this;
        for (auto& t : r.terms_) t.coefficient = -t.coefficient;
        return r;
    }

    Polynomial& operator+=(const Polynomial& g) { return add_scaled(g, algebra::one<R>(), M::one()); }
    Polynomial& operator-=(const Polynomial& g) { return add_scaled(g, -algebra::one<R>(), M::one()); }
    Polynomial& operator*=(const Polynomial& g) { return *this = multiply(*this, g); }
    Polynomial& operator*=(const R& c) {
        if (algebra::is_zero(c)) { terms_.clear(); return *this; }
        for (auto& t : terms_) t.coefficient *= c;
        std::erase_if(terms_, [](const Term& t) { return algebra::is_zero(t.coefficient); });  // zero divisors in Z_n
        return *this;
    }

    friend Polynomial operator+(Polynomial a, const Polynomial& b) { return a += b; }
    friend Polynomial operator-(Polynomial a, const Polynomial& b) { return a -= b; }
    friend Polynomial operator*(const Polynomial& a, const Polynomial& b) { return multiply(a, b); }
    friend Polynomial operator*(Polynomial a, const R& c) { return a *= c; }
    friend Polynomial operator*(const R& c, Polynomial a) { return a *= c; }

    bool operator==(const Polynomial&) const = default;

    // f * c * x^m: one linear pass, the order of terms is preserved.
    Polynomial mul_term(const R& c, const M& m) const {
        Polynomial r;
        if (algebra::is_zero(c)) return r;
        r.terms_.reserve(terms_.size());
        for (const auto& t : terms_) {
            R coef = t.coefficient * c;
            if (!algebra::is_zero(coef)) r.terms_.push_back({t.monomial * m, std::move(coef)});
        }
        return r;
    }

    // *this += c * x^m * g in a single merge pass (the elementary step of the
    // division algorithm: p := p - (LT(p)/LT(f_i)) * f_i).
    Polynomial& add_scaled(const Polynomial& g, const R& c, const M& m) {
        if (g.is_zero() || algebra::is_zero(c)) return *this;
        if (&g == this) {
            const Polynomial copy = g;
            return add_scaled(copy, c, m);
        }
        // The output buffer is taken from a per-thread scratch vector and the old
        // term storage becomes the next scratch buffer: in the division loop the
        // same two allocations are reused instead of allocating on every step.
        static thread_local std::vector<Term> scratch;
        std::vector<Term> out = std::move(scratch);
        out.clear();
        out.reserve(terms_.size() + g.terms_.size());
        auto i = terms_.begin();
        auto j = g.terms_.begin();
        const bool trivial_m = m.is_one();
        auto shifted = [&](const Term& t) { return trivial_m ? t.monomial : t.monomial * m; };
        while (j != g.terms_.end()) {
            M mj = shifted(*j);
            while (i != terms_.end() && O{}(i->monomial, mj) < 0) out.push_back(std::move(*i++));
            R cj = j->coefficient * c;
            if (i != terms_.end() && i->monomial == mj) {
                i->coefficient += cj;
                if (!algebra::is_zero(i->coefficient)) out.push_back(std::move(*i));
                ++i;
            } else if (!algebra::is_zero(cj)) {
                out.push_back({std::move(mj), std::move(cj)});
            }
            ++j;
        }
        while (i != terms_.end()) out.push_back(std::move(*i++));
        terms_.swap(out);
        out.clear();
        scratch = std::move(out);
        return *this;
    }

    // Removes and returns the leading term.
    Term pop_leading_term() {
        require_nonzero();
        Term t = std::move(terms_.back());
        terms_.pop_back();
        return t;
    }

    // Appends a new leading term; precondition: t.monomial is greater than all
    // monomials of *this and t.coefficient != 0.
    void push_leading_term(Term t) { terms_.push_back(std::move(t)); }

    // ---- division helpers ------------------------------------------------------------------

    // f / LC(f), over a field
    Polynomial monic() const requires Field<R> {
        if (is_zero()) return *this;
        return *this * (algebra::one<R>() / leading_coefficient());
    }

    // Exact division by g (precondition: g divides *this), by repeatedly
    // cancelling leading terms. Coefficients need exact division (field, Z,...).
    Polynomial exact_div(const Polynomial& g) const requires IntegralDomain<R> {
        if (g.is_zero()) throw std::domain_error("polynomial division by zero");
        Polynomial q, r = *this;
        const Term& lt = g.leading_term();
        std::vector<Term> qt;  // produced in descending order
        while (!r.is_zero()) {
            const Term& t = r.leading_term();
            if (!lt.monomial.divides(t.monomial)) throw std::domain_error("exact_div: not divisible");
            R c = algebra::exact_div(t.coefficient, lt.coefficient);
            M m = t.monomial / lt.monomial;
            r.add_scaled(g, -c, m);
            qt.push_back({std::move(m), std::move(c)});
        }
        std::ranges::reverse(qt);
        return from_sorted_terms(std::move(qt));
    }

    // ---- conversion ------------------------------------------------------------------------

    template<typename O2>
        requires MonomialOrder<O2, M>
    Polynomial<R, O2, M> with_order() const {
        std::vector<typename Polynomial<R, O2, M>::Term> t;
        t.reserve(terms_.size());
        for (const auto& x : terms_) t.push_back({x.monomial, x.coefficient});
        return Polynomial<R, O2, M>::from_terms(std::move(t));
    }

    template<MonomialType M2>
        requires MonomialOrder<O, M2>
    Polynomial<R, O, M2> with_monomial() const {
        std::vector<typename Polynomial<R, O, M2>::Term> t;
        t.reserve(terms_.size());
        for (const auto& x : terms_) t.push_back({M2::from_exponents(x.monomial.exponents()), x.coefficient});
        return Polynomial<R, O, M2>::from_terms(std::move(t));
    }

    // ---- output ------------------------------------------------------------------------------

    std::string to_string(std::span<const std::string> names = {}) const {
        if (terms_.empty()) return "0";
        std::string out;
        for (const auto& t : terms_desc()) detail::append_term(out, t.coefficient, t.monomial.to_string(names));
        return out;
    }

    // ---- multiplication algorithms -------------------------------------------------------------

    // (1) "Merge": f*g = sum_i t_i * g, each addition is a linear merge.
    //     O(n * |f*g|) monomial comparisons in the worst case.
    static Polynomial multiply_merge(const Polynomial& f, const Polynomial& g) {
        Polynomial r;
        for (const auto& t : f.terms_desc()) r.add_scaled(g, t.coefficient, t.monomial);
        return r;
    }

    // (2) "Sort": generate all n*m products, sort, combine equal monomials.
    //     O(nm log(nm)) comparisons, O(nm) memory.
    static Polynomial multiply_sort(const Polynomial& f, const Polynomial& g) {
        std::vector<Term> prod;
        prod.reserve(f.size() * g.size());
        for (const auto& a : f.terms_)
            for (const auto& b : g.terms_) prod.push_back({a.monomial * b.monomial, a.coefficient * b.coefficient});
        return from_terms(std::move(prod));
    }

    // (3) "Heap" (Johnson, 1974): the n sorted streams t_i * g are merged with a
    //     max-heap of size <= n = min(|f|, |g|); terms leave the heap already in
    //     descending order. O(nm log n) comparisons, O(n) extra memory.
    //     Stream i+1 enters the heap only when the head of stream i has been
    //     extracted (t_{i+1} g_1 < t_i g_1), so the heap grows only as needed.
    static Polynomial multiply_heap(const Polynomial& f, const Polynomial& g) {
        if (f.is_zero() || g.is_zero()) return Polynomial();
        const Polynomial& a = f.size() <= g.size() ? f : g;  // fewer streams
        const Polynomial& b = f.size() <= g.size() ? g : f;
        struct Entry {
            M monomial;
            std::size_t i, j;  // stream i (term of a), position j in b (descending)
        };
        auto less = [](const Entry& x, const Entry& y) { return O{}(x.monomial, y.monomial) < 0; };
        const std::size_t na = a.terms_.size(), nb = b.terms_.size();
        // index k in descending order -> terms_[n - 1 - k]
        auto ta = [&](std::size_t k) -> const Term& { return a.terms_[na - 1 - k]; };
        auto tb = [&](std::size_t k) -> const Term& { return b.terms_[nb - 1 - k]; };

        std::vector<Entry> heap;
        heap.reserve(na);
        auto push = [&](std::size_t i, std::size_t j) {
            heap.push_back({ta(i).monomial * tb(j).monomial, i, j});
            std::ranges::push_heap(heap, less);
        };
        auto pop = [&] {
            std::ranges::pop_heap(heap, less);
            Entry e = std::move(heap.back());
            heap.pop_back();
            return e;
        };
        // successors of an extracted entry: next term of its stream, and the
        // next stream when the head of the current one was extracted
        auto advance = [&](const Entry& e) {
            if (e.j + 1 < nb) push(e.i, e.j + 1);
            if (e.j == 0 && e.i + 1 < na) push(e.i + 1, 0);
        };
        push(0, 0);

        std::vector<Term> out;  // descending
        out.reserve(na + nb);
        Accumulator<R> acc;
        while (!heap.empty()) {
            Entry e = pop();
            acc.reset();
            acc.add_mul(ta(e.i).coefficient, tb(e.j).coefficient);
            advance(e);
            while (!heap.empty() && heap.front().monomial == e.monomial) {
                Entry s = pop();
                acc.add_mul(ta(s.i).coefficient, tb(s.j).coefficient);
                advance(s);
            }
            R c = acc.value();
            if (!algebra::is_zero(c)) out.push_back({std::move(e.monomial), std::move(c)});
        }
        std::ranges::reverse(out);
        return from_sorted_terms(std::move(out));
    }

    // (5) "Dense array" (as the array multiplication of FLINT): with the bounds
    //     b_i = deg_{x_i} f + deg_{x_i} g + 1 every monomial of the product has a
    //     unique index sum e_i * s_i in a dense array (mixed radix s_i), and
    //     index(x^a x^b) = index(x^a) + index(x^b). The product is n*m
    //     multiply-adds into the array, without any monomial comparison.
    //     Blocked: the terms of f and g are sorted by index and the array is
    //     processed in windows of `block` cells that fit into the cache; for
    //     every term of f a monotone pointer marks the first term of g whose
    //     product falls into the current window. Only one window of
    //     Accumulators exists at a time. The non-zero cells are decoded and the
    //     result is sorted in the monomial order. Returns nullopt if the array
    //     would have more than max_cells cells.
    static std::optional<Polynomial> multiply_array(const Polynomial& f, const Polynomial& g,
                                                    std::size_t max_cells) {
        if (f.is_zero() || g.is_zero()) return Polynomial();
        const std::size_t nv = std::max(f.nvars(), g.nvars());
        std::vector<std::size_t> stride(nv + 1, 1);
        std::vector<std::size_t> bound(nv);
        for (std::size_t i = 0; i < nv; ++i) {
            bound[i] = std::size_t(f.degree(i)) + g.degree(i) + 1;
            if (stride[i] > max_cells / bound[i]) return std::nullopt;
            stride[i + 1] = stride[i] * bound[i];
        }
        const std::size_t cells = stride[nv];
        if (cells > max_cells) return std::nullopt;

        // structure of arrays: indices and coefficients in contiguous storage,
        // both sorted by index
        struct Operand {
            std::vector<std::size_t> index;
            std::vector<R> coefficient;
        };
        auto operand = [&](const Polynomial& p) {
            std::vector<std::pair<std::size_t, std::size_t>> order;  // (index, term position)
            order.reserve(p.size());
            for (std::size_t t = 0; t < p.terms_.size(); ++t) {
                std::size_t k = 0;
                for (std::size_t i = 0; i < nv; ++i) k += std::size_t(p.terms_[t].monomial[i]) * stride[i];
                order.emplace_back(k, t);
            }
            std::ranges::sort(order);
            Operand op;
            op.index.reserve(order.size());
            op.coefficient.reserve(order.size());
            for (auto [k, t] : order) {
                op.index.push_back(k);
                op.coefficient.push_back(p.terms_[t].coefficient);
            }
            return op;
        };
        const Operand A = operand(f), B = operand(g);
        const std::size_t na = A.index.size(), nb = B.index.size();
        const std::size_t* bi = B.index.data();
        const R* bc = B.coefficient.data();

        constexpr std::size_t block = std::size_t(1) << 16;
        const std::size_t window = std::min(block, cells);

        // Raw path (RawArithmetic): when the exact sums of products provably fit
        // into a machine type (|sum| <= max|a| max|b| min(|f|, |g|)), the window
        // holds plain machine numbers - no carry tracking, no normalization, no
        // objects; a zero raw sum means an untouched or a cancelled cell, which
        // is skipped either way.
        if constexpr (HasRawArithmetic<R>) {
            using Raw = RawArithmetic<R>;
            using lift_t = typename Raw::lift_type;
            auto raw_kernel = [&]<typename raw_t>(std::type_identity<raw_t>, auto mul) {
                std::vector<lift_t> ra, rb;
                ra.reserve(na);
                rb.reserve(nb);
                for (const auto& c : A.coefficient) ra.push_back(Raw::lift(c));
                for (const auto& c : B.coefficient) rb.push_back(Raw::lift(c));
                std::vector<raw_t> raw(window, raw_t(0));
                std::vector<std::size_t> jpos(na, 0);
                std::vector<Term> out;
                std::vector<exponent_t> e(nv);
                std::size_t i_start = 0;
                for (std::size_t lo = 0; lo < cells; lo += window) {
                    const std::size_t hi = std::min(lo + window, cells);
                    while (i_start < na && A.index[i_start] + bi[nb - 1] < lo) ++i_start;
                    for (std::size_t i = i_start; i < na && A.index[i] + bi[0] < hi; ++i) {
                        const std::size_t base = A.index[i];
                        const lift_t c = ra[i];
                        std::size_t j = jpos[i];
                        while (j < nb && base + bi[j] < lo) ++j;
                        raw_t* cell = raw.data() + (base - lo);
                        for (; j < nb && base + bi[j] < hi; ++j) cell[bi[j]] += mul(c, rb[j]);
                        jpos[i] = j;
                    }
                    for (std::size_t k = 0; k < hi - lo; ++k) {
                        if (raw[k] == raw_t(0)) continue;
                        R v = Raw::lower(raw[k]);
                        raw[k] = raw_t(0);
                        if (algebra::is_zero(v)) continue;
                        std::size_t rest = lo + k;
                        for (std::size_t i = 0; i < nv; ++i) {
                            e[i] = static_cast<exponent_t>(rest % bound[i]);
                            rest /= bound[i];
                        }
                        out.push_back({M::from_exponents(e), std::move(v)});
                    }
                }
                std::ranges::sort(out, [](const Term& a, const Term& b) { return O{}(a.monomial, b.monomial) < 0; });
                return from_sorted_terms(std::move(out));
            };
            if (std::ranges::all_of(A.coefficient, Raw::liftable) && std::ranges::all_of(B.coefficient, Raw::liftable)) {
                auto max_magnitude = [](const std::vector<R>& v) {
                    std::uint64_t m = 0;
                    for (const auto& c : v) m = std::max(m, Raw::magnitude(Raw::lift(c)));
                    return m;
                };
                const detail::bound_t sum_bound =
                    detail::sat_mul(detail::sat_mul(max_magnitude(A.coefficient), max_magnitude(B.coefficient)), std::min(na, nb));
                if (detail::bound_fits(sum_bound, Raw::narrow_bits))
                    return raw_kernel(std::type_identity<typename Raw::narrow_type>{}, Raw::mul_narrow);
                if (detail::bound_fits(sum_bound, Raw::wide_bits))
                    return raw_kernel(std::type_identity<typename Raw::wide_type>{}, Raw::mul_wide);
            }
        }

        std::vector<Accumulator<R>> buf(window);
        std::vector<unsigned char> touched(window, 0);
        std::vector<std::size_t> jpos(na, 0);
        std::vector<Term> out;
        std::vector<exponent_t> e(nv);
        std::size_t i_start = 0;
        for (std::size_t lo = 0; lo < cells; lo += window) {
            const std::size_t hi = std::min(lo + window, cells);
            while (i_start < na && A.index[i_start] + bi[nb - 1] < lo) ++i_start;
            for (std::size_t i = i_start; i < na && A.index[i] + bi[0] < hi; ++i) {
                const std::size_t base = A.index[i];
                const R& c = A.coefficient[i];
                std::size_t j = jpos[i];
                while (j < nb && base + bi[j] < lo) ++j;
                for (; j < nb && base + bi[j] < hi; ++j) {
                    const std::size_t k = base + bi[j] - lo;
                    buf[k].add_mul(c, bc[j]);
                    touched[k] = 1;
                }
                jpos[i] = j;
            }
            for (std::size_t k = 0; k < hi - lo; ++k) {
                if (!touched[k]) continue;
                touched[k] = 0;
                R c = buf[k].value();
                buf[k].reset();
                if (algebra::is_zero(c)) continue;
                std::size_t rest = lo + k;
                for (std::size_t i = 0; i < nv; ++i) {
                    e[i] = static_cast<exponent_t>(rest % bound[i]);
                    rest /= bound[i];
                }
                out.push_back({M::from_exponents(e), std::move(c)});
            }
        }
        std::ranges::sort(out, [](const Term& a, const Term& b) { return O{}(a.monomial, b.monomial) < 0; });
        return from_sorted_terms(std::move(out));
    }

    // (6) "Chunked dense array" (the idea of the array multiplication of FLINT
    //     for lex / deglex / degrevlex, reimplemented): the terms of f and g
    //     are split into chunks by a key - the total degree for GrLex and
    //     GRevLex, the exponent of x_1 for Lex. Since the terms are sorted, the
    //     key does not decrease along them, so the chunks are contiguous ranges
    //     found in one linear pass. For every key D of the product the pairs of
    //     chunks (A_i, B_{D-i}) are multiplied into one dense array over the
    //     remaining variables (for graded orders one variable is implied by the
    //     degree). The cells of the array are then visited by an odometer
    //     exactly in the monomial order, so the result is produced already
    //     sorted, the exponents come from the odometer (no division), and for
    //     graded orders only the cells of degree D are visited. Each cell is
    //     read and zeroed at once, so the array is cleared once per product.
    //     With RawArithmetic every key D gets its own bound of the sums of
    //     products, and the narrowest machine type that holds them is used.
    //     Returns nullopt if the work (array size plus visited cells) would
    //     exceed max_cost.
    static constexpr bool chunked_order = std::same_as<O, Lex> || std::same_as<O, GrLex> || std::same_as<O, GRevLex>;
    static constexpr std::size_t chunk_max_cells = std::size_t(1) << 22;

    static std::optional<Polynomial> multiply_array_chunked(const Polynomial& f, const Polynomial& g, std::size_t max_cost)
        requires chunked_order
    {
        if (f.is_zero() || g.is_zero()) return Polynomial();
        constexpr bool graded = !std::same_as<O, Lex>;
        constexpr bool descending = std::same_as<O, GRevLex>;  // ascending monomials = descending index

        // c_i = deg_{x_i} f + deg_{x_i} g bounds the exponents of the product
        std::vector<std::uint64_t> c;
        auto add_degrees = [&](const Polynomial& p) {
            std::vector<std::uint64_t> d;
            for (const auto& t : p.terms_) {
                if (d.size() < t.monomial.size()) d.resize(t.monomial.size(), 0);
                for (std::size_t i = 0; i < t.monomial.size(); ++i) d[i] = std::max<std::uint64_t>(d[i], t.monomial[i]);
            }
            if (c.size() < d.size()) c.resize(d.size(), 0);
            for (std::size_t i = 0; i < d.size(); ++i) c[i] += d[i];
        };
        add_degrees(f);
        add_degrees(g);
        while (!c.empty() && c.back() == 0) c.pop_back();
        const std::size_t nv = c.size();
        if (nv == 0) return std::nullopt;  // constants

        // the variables of the array, the most significant one first, and the
        // key / implied variable
        std::vector<std::size_t> inner;
        std::size_t lead = 0;
        if constexpr (std::same_as<O, Lex>) {
            for (std::size_t i = 1; i < nv; ++i) inner.push_back(i);
        } else if constexpr (std::same_as<O, GrLex>) {
            lead = nv - 1;
            for (std::size_t i = 0; i + 1 < nv; ++i) inner.push_back(i);
        } else {
            for (std::size_t i = nv; i-- > 1;) inner.push_back(i);
        }
        const std::size_t m = inner.size();
        std::vector<std::size_t> stride(nv, 0);
        std::size_t box = 1;
        for (std::size_t k = m; k-- > 0;) {
            stride[inner[k]] = box;
            if (box > chunk_max_cells / (c[inner[k]] + 1)) return std::nullopt;
            box *= c[inner[k]] + 1;
        }

        struct Chunk {
            std::uint64_t key;
            std::size_t begin, end;  // range of term positions
        };
        struct Operand {
            std::vector<std::uint32_t> index;  // array index of every term
            std::vector<Chunk> chunks;         // keys strictly increasing
        };
        auto operand = [&](const Polynomial& p) {
            Operand op;
            op.index.resize(p.terms_.size());
            for (std::size_t t = 0; t < p.terms_.size(); ++t) {
                const M& mono = p.terms_[t].monomial;
                std::size_t k = 0;
                for (std::size_t v : inner) k += stride[v] * mono[v];
                op.index[t] = static_cast<std::uint32_t>(k);
                const std::uint64_t key = graded ? mono.degree() : mono[0];
                if (op.chunks.empty() || op.chunks.back().key != key) op.chunks.push_back({key, t, t + 1});
                else op.chunks.back().end = t + 1;
            }
            return op;
        };
        const Operand A = operand(f), B = operand(g);

        // pairs of chunks grouped by the key of the product (counting sort)
        const std::uint64_t key_lo = A.chunks.front().key + B.chunks.front().key;
        const std::uint64_t key_hi = A.chunks.back().key + B.chunks.back().key;
        if (key_hi - key_lo >= max_cost) return std::nullopt;
        const std::size_t keys = key_hi - key_lo + 1;
        std::vector<std::size_t> first(keys + 1, 0);
        for (const auto& a : A.chunks)
            for (const auto& b : B.chunks) ++first[a.key + b.key - key_lo + 1];
        for (std::size_t k = 0; k < keys; ++k) first[k + 1] += first[k];
        std::vector<std::pair<std::uint32_t, std::uint32_t>> pairs(first[keys]);
        {
            std::vector<std::size_t> fill(first.begin(), first.end() - 1);
            for (std::uint32_t i = 0; i < A.chunks.size(); ++i)
                for (std::uint32_t j = 0; j < B.chunks.size(); ++j) pairs[fill[A.chunks[i].key + B.chunks[j].key - key_lo]++] = {i, j};
        }

        // number of cells visited for the key D: for graded orders the inner
        // exponent vectors e with e_v <= c_v and D - c_lead <= sum e <= D
        // (ways[s] counts the vectors with sum s), for Lex the whole array
        std::vector<std::size_t> ways_prefix;
        if constexpr (graded) {
            std::vector<std::size_t> ways{1};
            for (std::size_t v : inner) {
                std::vector<std::size_t> next(ways.size() + c[v], 0), prefix(ways.size() + 1, 0);
                for (std::size_t s = 0; s < ways.size(); ++s) prefix[s + 1] = prefix[s] + ways[s];
                for (std::size_t s = 0; s < next.size(); ++s)
                    next[s] = prefix[std::min(s + 1, ways.size())] - prefix[s > c[v] ? s - c[v] : 0];
                ways = std::move(next);
            }
            ways_prefix.assign(ways.size() + 1, 0);
            for (std::size_t s = 0; s < ways.size(); ++s) ways_prefix[s + 1] = ways_prefix[s] + ways[s];
        }
        auto cells_of = [&](std::uint64_t D) -> std::size_t {
            if constexpr (graded) {
                const std::size_t smax = ways_prefix.size() - 2;
                const std::uint64_t lo = D > c[lead] ? D - c[lead] : 0, hi = std::min<std::uint64_t>(D, smax);
                return lo > hi ? 0 : ways_prefix[hi + 1] - ways_prefix[lo];
            } else {
                return box;
            }
        };
        std::size_t cost = box, visited = 0;
        for (std::size_t k = 0; k < keys; ++k)
            if (first[k + 1] > first[k]) visited += cells_of(key_lo + k);
        cost += visited;
        if (cost > max_cost) return std::nullopt;

        // the odometer: visits the cells of key D in the monomial order and
        // passes (index, exponents) to the emitter
        std::vector<Term> out;
        out.reserve(std::min(visited, f.size() * g.size()));
        std::vector<exponent_t> e(nv, 0);
        std::vector<std::uint64_t> rest_max(m + 1, 0);  // sum of c_v over the levels below k
        for (std::size_t k = m; k-- > 0;) rest_max[k] = rest_max[k + 1] + c[inner[k]];
        auto emit_key = [&](std::uint64_t D, auto&& take) {
            const std::uint64_t s_lo = graded ? (D > c[lead] ? D - c[lead] : 0) : 0;
            const std::uint64_t s_hi = graded ? D : ~std::uint64_t(0);
            if (!graded) e[0] = static_cast<exponent_t>(D);
            auto cell = [&](std::size_t index, std::uint64_t s) {
                if (std::optional<R> v = take(index)) {
                    if constexpr (graded) e[lead] = static_cast<exponent_t>(D - s);
                    out.push_back({M::from_exponents(e), std::move(*v)});
                }
            };
            if (m == 0) {
                cell(0, 0);
                return;
            }
            auto level = [&](auto& self, std::size_t k, std::uint64_t s, std::size_t index) -> void {
                const std::size_t v = inner[k];
                const std::uint64_t need = s + rest_max[k + 1];  // the lower levels add at most rest_max
                const std::uint64_t lo = s_lo > need ? s_lo - need : 0;
                const std::uint64_t hi = std::min<std::uint64_t>(c[v], s_hi - s);
                if (lo > hi) return;
                auto visit = [&](std::uint64_t x) {
                    e[v] = static_cast<exponent_t>(x);
                    if (k + 1 == m) cell(index + x * stride[v], s + x);
                    else self(self, k + 1, s + x, index + x * stride[v]);
                };
                if constexpr (descending) {
                    for (std::uint64_t x = hi + 1; x-- > lo;) visit(x);
                } else {
                    for (std::uint64_t x = lo; x <= hi; ++x) visit(x);
                }
                e[v] = 0;
            };
            level(level, 0, 0, 0);
        };

        // generic kernel: an Accumulator per cell and a touched flag
        std::vector<Accumulator<R>> acc;
        std::vector<unsigned char> touched;
        auto generic_key = [&](std::uint64_t D, std::size_t p_begin, std::size_t p_end) {
            if (acc.empty()) {
                acc.resize(box);
                touched.assign(box, 0);
            }
            for (std::size_t p = p_begin; p < p_end; ++p) {
                const Chunk& ca = A.chunks[pairs[p].first];
                const Chunk& cb = B.chunks[pairs[p].second];
                for (std::size_t a = ca.begin; a < ca.end; ++a) {
                    const std::size_t base = A.index[a];
                    const R& x = f.terms_[a].coefficient;
                    for (std::size_t b = cb.begin; b < cb.end; ++b) {
                        const std::size_t k = base + B.index[b];
                        acc[k].add_mul(x, g.terms_[b].coefficient);
                        touched[k] = 1;
                    }
                }
            }
            emit_key(D, [&](std::size_t k) -> std::optional<R> {
                if (!touched[k]) return std::nullopt;
                touched[k] = 0;
                R v = acc[k].value();
                acc[k].reset();
                if (algebra::is_zero(v)) return std::nullopt;
                return v;
            });
        };

        bool raw = false;
        if constexpr (HasRawArithmetic<R>) {
            using Raw = RawArithmetic<R>;
            using lift_t = typename Raw::lift_type;
            raw = std::ranges::all_of(f.terms_, [](const Term& t) { return Raw::liftable(t.coefficient); }) &&
                  std::ranges::all_of(g.terms_, [](const Term& t) { return Raw::liftable(t.coefficient); });
            if (raw) {
                struct Lifted {
                    std::vector<lift_t> value;
                    std::vector<detail::bound_t> sum;  // per chunk: sum of |c|
                    std::vector<std::uint64_t> max;    // per chunk: max |c|
                };
                auto lift = [](const Polynomial& p, const Operand& op) {
                    Lifted l;
                    l.value.reserve(p.terms_.size());
                    for (const auto& t : p.terms_) l.value.push_back(Raw::lift(t.coefficient));
                    for (const auto& ch : op.chunks) {
                        detail::bound_t s = 0;
                        std::uint64_t mx = 0;
                        for (std::size_t t = ch.begin; t < ch.end; ++t) {
                            const std::uint64_t a = Raw::magnitude(l.value[t]);
                            s = detail::sat_add(s, a);
                            mx = std::max(mx, a);
                        }
                        l.sum.push_back(s);
                        l.max.push_back(mx);
                    }
                    return l;
                };
                const Lifted LA = lift(f, A), LB = lift(g, B);
                using narrow_t = typename Raw::narrow_type;
                using wide_t = typename Raw::wide_type;
                static thread_local std::vector<narrow_t> narrow_cells;
                static thread_local std::vector<wide_t> wide_cells;
                bool narrow_ready = false, wide_ready = false;

                auto raw_key = [&]<typename Cell>(std::vector<Cell>& cells, auto mul, std::uint64_t D,
                                                  std::size_t p_begin, std::size_t p_end) {
                    Cell* arr = cells.data();
                    for (std::size_t p = p_begin; p < p_end; ++p) {
                        const Chunk& ca = A.chunks[pairs[p].first];
                        const Chunk& cb = B.chunks[pairs[p].second];
                        const std::uint32_t* bi = B.index.data() + cb.begin;
                        const lift_t* bv = LB.value.data() + cb.begin;
                        const std::size_t len = cb.end - cb.begin;
                        for (std::size_t a = ca.begin; a < ca.end; ++a) {
                            Cell* row = arr + A.index[a];
                            const lift_t x = LA.value[a];
                            for (std::size_t j = 0; j < len; ++j) row[bi[j]] += mul(x, bv[j]);
                        }
                    }
                    emit_key(D, [&](std::size_t k) -> std::optional<R> {
                        if (arr[k] == Cell(0)) return std::nullopt;
                        R v = Raw::lower(arr[k]);
                        arr[k] = Cell(0);
                        if (algebra::is_zero(v)) return std::nullopt;
                        return v;
                    });
                };

                for (std::size_t k = 0; k < keys; ++k) {
                    const std::size_t p_begin = first[k], p_end = first[k + 1];
                    if (p_begin == p_end) continue;
                    // a cell receives at most one product per term of A_i (and of
                    // B_j), so its sum is bounded by min(S(A_i) M(B_j), S(B_j) M(A_i))
                    detail::bound_t bound = 0;
                    for (std::size_t p = p_begin; p < p_end; ++p) {
                        const auto [i, j] = pairs[p];
                        bound = detail::sat_add(bound, std::min(detail::sat_mul(LA.sum[i], LB.max[j]),
                                                                detail::sat_mul(LB.sum[j], LA.max[i])));
                    }
                    const std::uint64_t D = key_lo + k;
                    if (detail::bound_fits(bound, Raw::narrow_bits)) {
                        if (!narrow_ready) narrow_cells.assign(box, narrow_t(0)), narrow_ready = true;
                        raw_key(narrow_cells, Raw::mul_narrow, D, p_begin, p_end);
                    } else if (detail::bound_fits(bound, Raw::wide_bits)) {
                        if (!wide_ready) wide_cells.assign(box, wide_t(0)), wide_ready = true;
                        raw_key(wide_cells, Raw::mul_wide, D, p_begin, p_end);
                    } else {
                        generic_key(D, p_begin, p_end);
                    }
                }
            }
        }
        if (!raw)
            for (std::size_t k = 0; k < keys; ++k)
                if (first[k + 1] > first[k]) generic_key(key_lo + k, first[k], first[k + 1]);
        return from_sorted_terms(std::move(out));
    }

    // (5a) "Dense array", flat version: the whole array at once (kept for
    //      comparison with the blocked version below). With the bounds
    //     b_i = deg_{x_i} f + deg_{x_i} g + 1 every monomial of the product has a
    //     unique index sum e_i * s_i in a dense array (mixed radix s_i), and
    //     index(x^a x^b) = index(x^a) + index(x^b). The product is n*m
    //     multiply-adds into the array, without any monomial comparison; then
    //     the non-zero cells are decoded and sorted. Each cell is an Accumulator
    //     (delayed reduction). Returns nullopt if the array would have more than
    //     max_cells cells.
    static std::optional<Polynomial> multiply_array_flat(const Polynomial& f, const Polynomial& g,
                                                    std::size_t max_cells) {
        if (f.is_zero() || g.is_zero()) return Polynomial();
        const std::size_t nv = std::max(f.nvars(), g.nvars());
        std::vector<std::size_t> stride(nv + 1, 1);
        std::vector<std::size_t> bound(nv);
        for (std::size_t i = 0; i < nv; ++i) {
            bound[i] = std::size_t(f.degree(i)) + g.degree(i) + 1;
            if (stride[i] > max_cells / bound[i]) return std::nullopt;
            stride[i + 1] = stride[i] * bound[i];
        }
        const std::size_t cells = stride[nv];
        if (cells > max_cells) return std::nullopt;
        auto index = [&](const M& m) {
            std::size_t k = 0;
            for (std::size_t i = 0; i < nv; ++i) k += std::size_t(m[i]) * stride[i];
            return k;
        };
        std::vector<std::size_t> ia, ib;
        ia.reserve(f.size());
        ib.reserve(g.size());
        for (const auto& t : f.terms_) ia.push_back(index(t.monomial));
        for (const auto& t : g.terms_) ib.push_back(index(t.monomial));

        std::vector<Accumulator<R>> acc(cells);
        for (std::size_t i = 0; i < f.terms_.size(); ++i) {
            const R& c = f.terms_[i].coefficient;
            const std::size_t base = ia[i];
            for (std::size_t j = 0; j < g.terms_.size(); ++j) acc[base + ib[j]].add_mul(c, g.terms_[j].coefficient);
        }

        std::vector<Term> out;
        std::vector<exponent_t> e(nv);
        for (std::size_t k = 0; k < cells; ++k) {
            R c = acc[k].value();
            if (algebra::is_zero(c)) continue;
            std::size_t rest = k;
            for (std::size_t i = 0; i < nv; ++i) {
                e[i] = static_cast<exponent_t>(rest % bound[i]);
                rest /= bound[i];
            }
            out.push_back({M::from_exponents(e), std::move(c)});
        }
        std::ranges::sort(out, [](const Term& a, const Term& b) { return O{}(a.monomial, b.monomial) < 0; });
        return from_sorted_terms(std::move(out));
    }

    // Default multiplication: the chained heap for short operands (as in FLINT:
    // the shorter one has fewer than 20 terms or the longer one fewer than 50,
    // then preparing an array costs more than it saves), otherwise the dense
    // array when its work is not much larger than the number of products
    // (dense data) and the chained heap again for sparse data. The density
    // constant is chosen experimentally.
    static constexpr std::size_t heap_min_shorter = 20;
    static constexpr std::size_t heap_min_longer = 50;
    static constexpr std::size_t chunked_density_factor = 10;  // work <= factor * n * m (crossover measured near 13)
    static constexpr std::size_t array_density_factor = 5;     // box cells <= factor * n * m (crossover near 5.5)
    static constexpr std::size_t array_max_cells = std::size_t(1) << 30;  // only one window is allocated

    static Polynomial multiply(const Polynomial& f, const Polynomial& g) {
        const std::size_t na = f.size(), nb = g.size();
        if (std::min(na, nb) >= heap_min_shorter && std::max(na, nb) >= heap_min_longer) {
            if constexpr (chunked_order) {
                if (auto r = multiply_array_chunked(f, g, chunked_density_factor * na * nb)) return std::move(*r);
            } else {
                const std::size_t limit = std::min(array_max_cells, array_density_factor * na * nb);
                if (auto r = multiply_array(f, g, limit)) return std::move(*r);
            }
        }
        return multiply_chained(f, g);
    }

    // (4) "Chained heap" (Monagan, Pearce, 2007): as (3), but a product whose
    //     monomial equals one met on the insertion path is not inserted as a new
    //     heap node: it is appended to the chain of that node. In the dense case
    //     each monomial of the result collects many products, so the heap holds
    //     far fewer nodes and one extraction yields a whole chain. Each stream
    //     has at most one pending product, so chains are linked lists of stream
    //     indices stored in one array. The coefficients of a chain are summed by
    //     an Accumulator (delayed reduction).
    static Polynomial multiply_chained(const Polynomial& f, const Polynomial& g) {
        if (f.is_zero() || g.is_zero()) return Polynomial();
        const Polynomial& a = f.size() <= g.size() ? f : g;  // fewer streams
        const Polynomial& b = f.size() <= g.size() ? g : f;
        const std::size_t na = a.terms_.size(), nb = b.terms_.size();
        auto ta = [&](std::size_t k) -> const Term& { return a.terms_[na - 1 - k]; };
        auto tb = [&](std::size_t k) -> const Term& { return b.terms_[nb - 1 - k]; };

        constexpr std::size_t none = static_cast<std::size_t>(-1);
        std::vector<std::size_t> pos(na, 0);     // current position of stream i in b
        std::vector<std::size_t> next(na, none); // chain links
        struct Node {
            M monomial;
            std::size_t head;  // first stream of the chain
        };
        std::vector<Node> heap;
        heap.reserve(na);

        // insert the current product of stream i: walk up the insertion path;
        // an equal monomial on the path absorbs the product into its chain
        auto insert = [&](std::size_t i) {
            M m = ta(i).monomial * tb(pos[i]).monomial;
            std::size_t target = heap.size();
            while (target > 0) {
                const std::size_t parent = (target - 1) / 2;
                const auto c = O{}(heap[parent].monomial, m);
                if (c == 0) {
                    next[i] = heap[parent].head;
                    heap[parent].head = i;
                    return;
                }
                if (c > 0) break;
                target = parent;
            }
            next[i] = none;
            heap.emplace_back();
            for (std::size_t k = heap.size() - 1; k > target; k = (k - 1) / 2) heap[k] = std::move(heap[(k - 1) / 2]);
            heap[target] = Node{std::move(m), i};
        };
        // remove the root (Floyd): the hole left by the root moves down to a
        // leaf along the larger children (one comparison per level), then the
        // last node is placed into the hole and sifted up, which usually
        // stops after a level or two. The choice of the larger child is
        // unpredictable, so it is computed without a branch (child += cmp).
        auto pop_root = [&]() {
            Node top = std::move(heap.front());
            if (heap.size() == 1) {
                heap.pop_back();
                return top;
            }
            Node last = std::move(heap.back());
            heap.pop_back();
            const std::size_t n = heap.size();
            std::size_t hole = 0;
            for (std::size_t child = 1; child + 1 < n; child = 2 * hole + 1) {
                child += static_cast<std::size_t>(O{}(heap[child + 1].monomial, heap[child].monomial) > 0);
                heap[hole] = std::move(heap[child]);
                hole = child;
            }
            if (2 * hole + 1 < n) {  // a single child at the bottom
                heap[hole] = std::move(heap[2 * hole + 1]);
                hole = 2 * hole + 1;
            }
            while (hole > 0) {
                const std::size_t parent = (hole - 1) / 2;
                if (O{}(heap[parent].monomial, last.monomial) >= 0) break;
                heap[hole] = std::move(heap[parent]);
                hole = parent;
            }
            heap[hole] = std::move(last);
            return top;
        };

        insert(0);
        std::vector<Term> out;  // descending
        out.reserve(na + nb);
        std::vector<std::size_t> done;  // streams whose current product was consumed
        Accumulator<R> acc;
        while (!heap.empty()) {
            Node top = pop_root();
            acc.reset();
            done.clear();
            auto consume = [&](std::size_t s) {
                for (; s != none; s = next[s]) {
                    acc.add_mul(ta(s).coefficient, tb(pos[s]).coefficient);
                    done.push_back(s);
                }
            };
            consume(top.head);
            // equal monomials that were not on a common insertion path
            while (!heap.empty() && heap.front().monomial == top.monomial) consume(pop_root().head);
            // advance the consumed streams (their next products are strictly smaller)
            for (std::size_t s : done) {
                const bool was_head = pos[s] == 0;
                if (++pos[s] < nb) insert(s);
                if (was_head && s + 1 < na) insert(s + 1);
            }
            R c = acc.value();
            if (!algebra::is_zero(c)) out.push_back({std::move(top.monomial), std::move(c)});
        }
        std::ranges::reverse(out);
        return from_sorted_terms(std::move(out));
    }

private:
    std::vector<Term> terms_;

    void require_nonzero() const {
        if (terms_.empty()) throw std::domain_error("leading term of the zero polynomial");
    }
};

// Scalar operations with integer literals: 2*x*y - 3.
template<CommutativeRing R, typename O, MonomialType M>
    requires MonomialOrder<O, M> && (!std::same_as<R, long long>)
Polynomial<R, O, M> operator*(long long n, const Polynomial<R, O, M>& p) { return p * from_int<R>(n); }

template<CommutativeRing R, typename O, MonomialType M>
    requires MonomialOrder<O, M> && (!std::same_as<R, long long>)
Polynomial<R, O, M> operator*(const Polynomial<R, O, M>& p, long long n) { return p * from_int<R>(n); }

template<CommutativeRing R, typename O, MonomialType M>
    requires MonomialOrder<O, M> && (!std::same_as<R, long long>)
Polynomial<R, O, M> operator+(const Polynomial<R, O, M>& p, long long n) { return p + Polynomial<R, O, M>(n); }

template<CommutativeRing R, typename O, MonomialType M>
    requires MonomialOrder<O, M> && (!std::same_as<R, long long>)
Polynomial<R, O, M> operator-(const Polynomial<R, O, M>& p, long long n) { return p - Polynomial<R, O, M>(n); }

template<CommutativeRing R, typename O, MonomialType M>
    requires MonomialOrder<O, M> && (!std::same_as<R, long long>)
Polynomial<R, O, M> operator-(long long n, const Polynomial<R, O, M>& p) { return Polynomial<R, O, M>(n) - p; }

template<CommutativeRing R, typename O, MonomialType M>
    requires MonomialOrder<O, M> && (!std::same_as<R, long long>)
Polynomial<R, O, M> operator+(long long n, const Polynomial<R, O, M>& p) { return p + Polynomial<R, O, M>(n); }

// Power by repeated squaring (generic for every ring).
template<CommutativeRing R, typename O, MonomialType M>
    requires MonomialOrder<O, M>
Polynomial<R, O, M> pow(const Polynomial<R, O, M>& p, unsigned long long e) {
    return power(p, e);
}

} // namespace algebra
