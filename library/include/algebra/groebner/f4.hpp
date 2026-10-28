#pragma once

// Faugere's F4 algorithm (J.-C. Faugere, A new efficient algorithm for
// computing Groebner bases (F4), J. Pure Appl. Algebra 139, 1999).
//
// Buchberger's algorithm reduces one S-polynomial at a time; F4 reduces many
// at once by linear algebra. One step:
//   1. select all critical pairs of minimal sugar (the normal strategy of
//      Faugere by degree, extended by sugar to non-homogeneous systems);
//   2. for each pair (f, g) take the rows (lcm/LM(f)) f and (lcm/LM(g)) g;
//   3. symbolic preprocessing: for every monomial m of the rows that is not a
//      leading monomial yet, if LM(h) | m for some h in G, add the reducer row
//      (m/LM(h)) h - the rows now contain everything needed to reduce them;
//   4. the rows form a sparse matrix (columns = monomials in decreasing order);
//      Gaussian elimination brings it to echelon form;
//   5. the rows whose leading monomial is not a leading monomial of an
//      original row are new elements of the basis (Update of Gebauer-Moller).
// Each S-polynomial of the selected pairs is a difference of two rows, and the
// elimination performs exactly the reduction steps of Buchberger's algorithm,
// sharing the work between the pairs. Over Z_p the rows are reduced in
// 64-bit machine words with one reduction modulo p per entry at the end.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "../core/thread_pool.hpp"
#include "../poly/concepts.hpp"
#include "../poly/divmask.hpp"
#include "../rings/modular.hpp"
#include "../rings/prime_field.hpp"
#include "basis.hpp"
#include "buchberger.hpp"

namespace algebra {

struct F4Stats : GroebnerStats {
    std::size_t matrices = 0;        // linear algebra steps
    std::size_t rows = 0;            // rows of all matrices
    std::size_t reducer_rows = 0;    // ... of them from symbolic preprocessing
    std::size_t columns = 0;         // columns of all matrices
    std::size_t max_rows = 0;
    std::size_t max_columns = 0;
    std::size_t nonzeros = 0;        // nonzero entries of all matrices (before elimination)
    std::size_t new_polynomials = 0; // rows that became new basis elements
};

namespace detail {

// Sparse rows: column indices increase, i.e. monomials decrease.
template<typename K>
struct SparseRow {
    std::vector<std::uint32_t> col;
    std::vector<K> val;
};

// Elimination of `rows` (all monic or not) against the pivot rows `pivots`
// (pivot_of[c] = index into pivots or -1); each row is fully reduced by the
// pivots existing at that moment and, if nonzero, becomes a new monic pivot.
// Returns the indices (into pivots) of the pivots created from `rows`.
//
// The result is the normal form against the pivot set: the pivot columns of a
// reduced row are zero, and two normal forms of the same row differ by a
// combination of pivots without a leading column, i.e. by zero. Hence the
// order of application does not matter, and over a word-sized prime field the
// work splits into two phases: first every row is reduced against the pivots
// known on entry (rows are independent - this phase runs on the thread pool),
// then the surviving rows are reduced, in their original order, against the
// pivots created by the earlier survivors. A created pivot is itself a normal
// form, so it has no entries in the old pivot columns and phase two never
// reintroduces them; the two phases produce bit for bit the pivots of the
// sequential elimination.
template<typename K>
std::vector<std::size_t> eliminate(std::vector<SparseRow<K>>& pivots, std::vector<std::int64_t>& pivot_of,
                                   std::vector<SparseRow<K>>&& rows, std::size_t ncols) {
    std::vector<std::size_t> created;
    bool word_path = false;
    if constexpr (WordPrimeField<K>) word_path = K::current_modulus() < (std::uint64_t(1) << 31);
    if (word_path) {
      if constexpr (WordPrimeField<K>) {
        // Residues p - v and the pivot entries are below p < 2^31, so a product
        // is below 2^62. An entry is kept below 2^63: after an addition it is
        // below 2^63 + 2^62, and if it reaches 2^63 a multiple of p close to
        // 2^63 is subtracted (one comparison, no division per update).
        // The accumulator is thread-local and zero between uses (the harvest
        // loop clears every touched column), so the workers reuse their
        // buffers across calls. Only modulus-free operations on K (value,
        // from_raw) are used here: a worker thread has its own modulus.
        const std::uint64_t p = K::current_modulus();
        constexpr std::uint64_t half = std::uint64_t(1) << 63;
        const std::uint64_t big = (half / p) * p;
        auto accumulator = [ncols]() -> std::vector<std::uint64_t>& {
            static thread_local std::vector<std::uint64_t> acc;
            if (acc.size() < ncols) acc.assign(ncols, 0);
            return acc;
        };
        // replaces the row by its normal form against the current pivots
        auto reduce_row = [&](SparseRow<K>& row) {
            if (row.col.empty()) return;
            auto& acc = accumulator();
            const std::size_t first = row.col.front();
            for (std::size_t k = 0; k < row.col.size(); ++k) acc[row.col[k]] = row.val[k].value();
            for (std::size_t c = first; c < ncols; ++c) {
                if (acc[c] == 0) continue;
                const std::uint64_t v = acc[c] % p;
                acc[c] = v;
                if (v == 0 || pivot_of[c] < 0) continue;
                const auto& pv = pivots[static_cast<std::size_t>(pivot_of[c])];
                const std::uint64_t m = p - v;       // acc -= v * pivot (pivot is monic)
                for (std::size_t k = 0; k < pv.col.size(); ++k) {
                    std::uint64_t a = acc[pv.col[k]] + m * pv.val[k].value();
                    acc[pv.col[k]] = a >= half ? a - big : a;
                }
                acc[c] = 0;
            }
            SparseRow<K> out;
            for (std::size_t c = first; c < ncols; ++c) {
                if (acc[c] == 0) continue;
                const std::uint64_t v = acc[c] % p;
                acc[c] = 0;
                if (v == 0) continue;
                out.col.push_back(static_cast<std::uint32_t>(c));
                out.val.push_back(K::from_raw(v));
            }
            row = std::move(out);
        };
        // phase one: against the pivots known on entry, rows are independent
        if (rows.size() >= 4 && ncols >= 256) {
            ThreadPool::instance().run(rows.size(), [&](std::size_t i) { reduce_row(rows[i]); });
        } else {
            for (auto& row : rows) reduce_row(row);
        }
        // phase two: against the pivots created here, in the original order
        for (auto& row : rows) {
            reduce_row(row);
            if (row.col.empty()) continue;
            const K inv = one<K>() / row.val.front();
            for (auto& x : row.val) x *= inv;
            pivot_of[row.col.front()] = static_cast<std::int64_t>(pivots.size());
            created.push_back(pivots.size());
            pivots.push_back(std::move(row));
        }
      }
    } else {
        std::vector<K> acc(ncols, zero<K>());
        std::vector<char> nz(ncols, 0);
        for (auto& row : rows) {
            if (row.col.empty()) continue;
            const std::size_t first = row.col.front();
            for (std::size_t k = 0; k < row.col.size(); ++k) {
                acc[row.col[k]] = row.val[k];
                nz[row.col[k]] = 1;
            }
            for (std::size_t c = first; c < ncols; ++c) {
                if (!nz[c]) continue;
                if (algebra::is_zero(acc[c])) {
                    nz[c] = 0;
                    continue;
                }
                if (pivot_of[c] < 0) continue;
                const auto& pv = pivots[static_cast<std::size_t>(pivot_of[c])];
                const K v = acc[c];
                for (std::size_t k = 0; k < pv.col.size(); ++k) {
                    acc[pv.col[k]] -= v * pv.val[k];
                    nz[pv.col[k]] = 1;
                }
                acc[c] = zero<K>();
                nz[c] = 0;
            }
            SparseRow<K> out;
            for (std::size_t c = first; c < ncols; ++c) {
                if (!nz[c]) continue;
                nz[c] = 0;
                if (algebra::is_zero(acc[c])) continue;
                out.col.push_back(static_cast<std::uint32_t>(c));
                out.val.push_back(std::move(acc[c]));
                acc[c] = zero<K>();
            }
            if (out.col.empty()) continue;
            const K inv = one<K>() / out.val.front();
            for (auto& x : out.val) x *= inv;
            pivot_of[out.col.front()] = static_cast<std::int64_t>(pivots.size());
            created.push_back(pivots.size());
            pivots.push_back(std::move(out));
        }
    }
    return created;
}

} // namespace detail

// F4 with the normal strategy and the criteria of Gebauer and Moller.
// Returns the reduced Groebner basis of <F>.
template<PolynomialOverField P>
std::vector<P> f4(std::span<const P> F, F4Stats* stats = nullptr) {
    using K = typename P::coefficient_type;
    using M = typename P::monomial_type;
    using O = typename P::order_type;
    using Term = typename P::Term;
    F4Stats local;
    F4Stats& st = stats ? *stats : local;
    detail::BuchbergerState<P> s(&st);

    for (const P& f : F) {
        if (f.is_zero()) continue;
        std::uint64_t deg = 0;   // the sugar of an input polynomial is its total degree
        for (const auto& t : f.terms()) deg = std::max<std::uint64_t>(deg, t.monomial.degree());
        const std::size_t id = s.add(make_monic(f), deg);
        UpdateGebauerMoller::update(s, id);
    }

    struct RowSpec {
        M mult;
        std::size_t id;   // index into s.polys
    };
    while (!s.B.empty()) {
        // 1. the pairs of minimal sugar (for homogeneous systems in a graded
        //    order the sugar of a pair is the degree of its lcm)
        std::uint64_t d = s.B.front().sugar;
        for (const auto& p : s.B) d = std::min<std::uint64_t>(d, p.sugar);
        std::vector<typename detail::BuchbergerState<P>::Pair> sel;
        for (std::size_t k = s.B.size(); k-- > 0;)
            if (s.B[k].sugar == d) sel.push_back(s.take(k));
        st.pairs_reduced += sel.size();

        // 2. the rows of the pairs (duplicates removed)
        std::vector<RowSpec> specs;
        std::unordered_set<M> done;            // monomials that already lead a row
        std::vector<M> work;                   // monomials to examine
        std::unordered_map<std::size_t, std::unordered_set<M>> seen;   // (id, multiplier) of the rows
        for (const auto& p : sel)
            for (std::size_t id : {p.i, p.j}) {
                M mult = p.lcm / s.lm[id];
                if (!seen[id].insert(mult).second) continue;
                specs.push_back({std::move(mult), id});
            }
        const std::size_t spair_rows = specs.size();
        std::unordered_set<M> lead_of_spair_rows;
        for (const auto& r : specs) {
            lead_of_spair_rows.insert(r.mult * s.lm[r.id]);
            done.insert(r.mult * s.lm[r.id]);
            for (const auto& t : s.polys[r.id].terms()) work.push_back(r.mult * t.monomial);
        }
        // 3. symbolic preprocessing (divmasks refute most divisibility tests;
        //    G is scanned in the order of polynomial sizes, so the first
        //    divisor found is the shortest reducer and the scan stops there)
        std::vector<std::size_t> by_size(s.G.begin(), s.G.end());
        std::ranges::stable_sort(by_size, [&](std::size_t a, std::size_t b) { return s.polys[a].size() < s.polys[b].size(); });
        while (!work.empty()) {
            M m = std::move(work.back());
            work.pop_back();
            if (!done.insert(m).second) continue;
            const DivMask mm = divmask(m);
            std::size_t best = s.polys.size();
            for (std::size_t h : by_size) {
                if (may_divide(s.lm_mask[h], mm) && s.lm[h].divides(m)) {
                    best = h;
                    break;
                }
            }
            if (best == s.polys.size()) continue;
            M mult = m / s.lm[best];
            for (const auto& t : s.polys[best].terms()) work.push_back(mult * t.monomial);
            specs.push_back({std::move(mult), best});
        }
        // 4. columns: all monomials in decreasing order
        std::vector<M> cols(done.begin(), done.end());
        std::ranges::sort(cols, [](const M& a, const M& b) { return O{}(a, b) > 0; });
        std::unordered_map<M, std::uint32_t> col_of;
        col_of.reserve(cols.size());
        for (std::size_t c = 0; c < cols.size(); ++c) col_of.emplace(cols[c], static_cast<std::uint32_t>(c));
        auto make_row = [&](const RowSpec& r) {
            detail::SparseRow<K> row;
            const auto& terms = s.polys[r.id].terms();
            row.col.reserve(terms.size());
            row.val.reserve(terms.size());
            for (std::size_t k = terms.size(); k-- > 0;) {   // descending monomials
                row.col.push_back(col_of.at(r.mult * terms[k].monomial));
                row.val.push_back(terms[k].coefficient);
            }
            return row;
        };
        // the rows are built in parallel: make_row only multiplies monomials
        // and reads the column map
        std::vector<detail::SparseRow<K>> built(specs.size());
        if (specs.size() >= 16) {
            ThreadPool::instance().run(specs.size(), [&](std::size_t k) { built[k] = make_row(specs[k]); });
        } else {
            for (std::size_t k = 0; k < specs.size(); ++k) built[k] = make_row(specs[k]);
        }
        std::vector<detail::SparseRow<K>> pivots;
        std::vector<std::int64_t> pivot_of(cols.size(), -1);
        // reducer rows have distinct leading monomials: they are pivots as they are
        for (std::size_t k = spair_rows; k < specs.size(); ++k) {
            auto row = std::move(built[k]);
            st.nonzeros += row.col.size();
            pivot_of[row.col.front()] = static_cast<std::int64_t>(pivots.size());
            pivots.push_back(std::move(row));
        }
        std::vector<detail::SparseRow<K>> rows;
        for (std::size_t k = 0; k < spair_rows; ++k) {
            rows.push_back(std::move(built[k]));
            st.nonzeros += rows.back().col.size();
        }
        std::ranges::sort(rows, [](const auto& a, const auto& b) { return a.col.front() < b.col.front(); });
        ++st.matrices;
        st.rows += specs.size();
        st.reducer_rows += specs.size() - spair_rows;
        st.columns += cols.size();
        st.max_rows = std::max(st.max_rows, specs.size());
        st.max_columns = std::max(st.max_columns, cols.size());

        const auto created = detail::eliminate<K>(pivots, pivot_of, std::move(rows), cols.size());

        // 5. new elements: pivots whose leading monomial is new
        std::size_t added = 0;
        for (std::size_t idx : created) {
            const auto& row = pivots[idx];
            const M& lead = cols[row.col.front()];
            if (lead_of_spair_rows.contains(lead)) continue;
            std::vector<Term> terms;
            terms.reserve(row.col.size());
            for (std::size_t k = row.col.size(); k-- > 0;) terms.push_back({cols[row.col[k]], row.val[k]});
            const std::size_t id = s.add(P::from_sorted_terms(std::move(terms)), d);
            UpdateGebauerMoller::update(s, id);
            ++added;
        }
        st.new_polynomials += added;
        st.zero_reductions += sel.size() > added ? sel.size() - added : 0;
    }
    return reduced_basis(std::span<const P>(s.G_polys));
}

template<PolynomialOverField P>
std::vector<P> f4(const std::vector<P>& F, F4Stats* stats = nullptr) {
    return f4(std::span<const P>(F), stats);
}

} // namespace algebra
