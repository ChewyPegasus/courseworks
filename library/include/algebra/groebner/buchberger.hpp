#pragma once

// Buchberger's algorithm and its improvements.
//
//   buchberger_classic(F)          - the simplest algorithm (Cox, Little,
//                                    O'Shea, ch. 2, par. 7, Theorem 2): all
//                                    pairs of the current set, round after round;
//   buchberger<Update, Strategy>(F) - the algorithm with a set B of critical
//                                    pairs (Becker, Weispfenning; Agievich):
//
//     G := {}, B := {}, B* := {}
//     for f in F: g := remainder of f modulo G; if g != 0: Update(G, B, B*, g)
//     while B != {}:
//         select (f, h) in B by Strategy; move it from B to B*
//         if Update::skip(f, h): continue            (criteria checked late)
//         g := remainder of S(f, h) modulo G; if g != 0: Update(G, B, B*, g)
//     return the reduced basis of G
//
// The update procedure decides which critical pairs are created and which
// are removed without computing their S-polynomials (only from leading
// monomials); this is where the variants of the algorithm differ:
//
//   UpdateAll                - no criteria: all pairs (f, g), f in G;
//   UpdateBuchbergerCriteria - Buchberger's two criteria as in Cox, Little,
//                              O'Shea, ch. 2, par. 9, Theorem 11 (coprime
//                              leading monomials; a third element whose
//                              leading monomial divides the lcm and whose pairs
//                              with both elements are already treated);
//   UpdateGebauerMoller      - the criteria of Gebauer and Moller (procedure
//                              UPDATE of Becker and Weispfenning, 5.5): M, F,
//                              product and B criteria, elements of G with a
//                              leading monomial divisible by LM(g) are removed;
//   UpdateEx                 - Agievich's UpdateEx: pairs of the minimal system
//                              of generators of the module of syzygies of the
//                              leading monomials, r-pairs, processed pairs B*.
//
// The selection strategy decides the order of the pairs: NormalStrategy
// (smallest lcm in the monomial order, Buchberger 1985) or SugarStrategy
// (smallest "sugar" degree, Giovini, Mora, Niesi, Robbiano, Traverso 1991);
// SugarInheritedStrategy is the simplified sugar for the experiments only.
// Policies are types; the combination is chosen at compile time.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "../poly/concepts.hpp"
#include "../poly/division.hpp"
#include "../poly/divmask.hpp"
#include "../poly/s_polynomial.hpp"
#include "basis.hpp"

namespace algebra {

// Counters of one run.
struct GroebnerStats {
    std::size_t pairs_created = 0;     // critical pairs inserted into B
    std::size_t pairs_removed = 0;     // removed from B or never inserted by the update criteria
    std::size_t pairs_skipped = 0;     // selected, but skipped by a late criterion
    std::size_t pairs_reduced = 0;     // S-polynomials reduced
    std::size_t zero_reductions = 0;   // ... with zero remainder
    std::size_t basis_insertions = 0;  // polynomials inserted into G
    std::size_t basis_removals = 0;    // removed from G (leading monomial divisible by a new one)
    std::size_t max_pairs = 0;         // maximal size of B
    std::size_t max_basis = 0;         // maximal size of G
    ReductionStats reduction;          // elementary steps of the divisions
};

namespace detail {

template<GroebnerPolynomial P>
class BuchbergerState {
public:
    using M = typename P::monomial_type;
    using O = typename P::order_type;

    struct Pair {
        std::size_t i, j;       // ids; j was inserted after i
        M lcm;                  // lcm(LM(f_i), LM(f_j))
        DivMask lcm_mask;       // divmask of the lcm
        std::uint64_t sugar;    // sugar degree of the S-polynomial
        std::size_t seq;        // creation number (ties)
    };

    explicit BuchbergerState(GroebnerStats* stats) : stats_(stats ? stats : &local_) {}

    GroebnerStats& stats() { return *stats_; }

    // every polynomial ever inserted keeps its id; G is the active subset
    std::vector<P> polys;
    std::vector<M> lm;
    std::vector<DivMask> lm_mask;
    std::vector<std::uint64_t> sugar;
    std::vector<Pair>* fresh = nullptr;   // when set, push() also records a copy here
    std::vector<std::size_t> G;         // active ids in insertion order
    std::vector<P> G_polys;             // copies of the active polynomials (the divisors)
    std::vector<std::uint64_t> G_sugar; // their sugar degrees
    std::vector<Pair> B;

    // remainder of f modulo the active elements; sugar is raised by every
    // reduction step (deg of the multiplier + sugar of the divisor)
    P reduce_tracked(const P& f, std::uint64_t& f_sugar) {
        ReductionStats rs;
        rs.divisor_sugar = G_sugar;
        rs.sugar = f_sugar;
        P r = reduce(f, std::span<const P>(G_polys), &rs);
        stats_->reduction.reduction_steps += rs.reduction_steps;
        stats_->reduction.remainder_terms += rs.remainder_terms;
        f_sugar = rs.sugar;
        return r;
    }

    static std::uint64_t key(std::size_t i, std::size_t j) {
        if (i > j) std::swap(i, j);
        return (static_cast<std::uint64_t>(i) << 32) | static_cast<std::uint64_t>(j);
    }
    bool in_B(std::size_t i, std::size_t j) const { return pos_.contains(key(i, j)); }
    std::size_t position(std::size_t i, std::size_t j) const { return pos_.at(key(i, j)); }
    bool processed(std::size_t i, std::size_t j) const { return done_.contains(key(i, j)); }
    bool coprime(std::size_t i, std::size_t j) const { return gcd(lm[i], lm[j]).is_one(); }
    M lcm_of(std::size_t i, std::size_t j) const { return lcm(lm[i], lm[j]); }

    std::size_t add(P g, std::uint64_t s) {
        polys.push_back(std::move(g));
        lm.push_back(polys.back().leading_monomial());
        lm_mask.push_back(divmask(lm.back()));
        sugar.push_back(s);
        return polys.size() - 1;
    }
    void activate(std::size_t id) {
        G.push_back(id);
        G_polys.push_back(polys[id]);
        G_sugar.push_back(sugar[id]);
        ++stats_->basis_insertions;
        stats_->max_basis = std::max(stats_->max_basis, G.size());
    }
    void deactivate(std::size_t id) {
        auto it = std::ranges::find(G, id);
        if (it == G.end()) return;
        const auto k = static_cast<std::size_t>(it - G.begin());
        G.erase(it);
        G_polys.erase(G_polys.begin() + static_cast<std::ptrdiff_t>(k));
        G_sugar.erase(G_sugar.begin() + static_cast<std::ptrdiff_t>(k));
        ++stats_->basis_removals;
    }

    Pair make_pair(std::size_t i, std::size_t j) {
        M l = lcm_of(i, j);
        const std::uint64_t d = l.degree();
        const std::uint64_t s = std::max(sugar[i] + d - lm[i].degree(), sugar[j] + d - lm[j].degree());
        // exponents of the lcm are maxima, so its divmask is the union of bits
        const DivMask mask{lm_mask[i].bits | lm_mask[j].bits};
        return Pair{i, j, std::move(l), mask, s, seq_++};
    }
    void push(Pair p) {
        pos_.emplace(key(p.i, p.j), B.size());
        if (fresh) fresh->push_back(p);
        B.push_back(std::move(p));
        ++stats_->pairs_created;
        stats_->max_pairs = std::max(stats_->max_pairs, B.size());
    }
    // removes the pairs of B satisfying pred (counted as removed by criteria)
    template<typename Pred>
    void remove_pairs(Pred pred) {
        std::size_t w = 0;
        for (std::size_t r = 0; r < B.size(); ++r) {
            if (pred(B[r])) {
                pos_.erase(key(B[r].i, B[r].j));
                ++stats_->pairs_removed;
                continue;
            }
            if (w != r) {
                B[w] = std::move(B[r]);
                pos_[key(B[w].i, B[w].j)] = w;
            }
            ++w;
        }
        B.resize(w);
    }
    Pair take(std::size_t index) {
        Pair p = std::move(B[index]);
        pos_.erase(key(p.i, p.j));
        done_.insert(key(p.i, p.j));
        if (index + 1 != B.size()) {
            B[index] = std::move(B.back());
            pos_[key(B[index].i, B[index].j)] = index;
        }
        B.pop_back();
        return p;
    }

private:
    GroebnerStats local_;
    GroebnerStats* stats_;
    std::unordered_map<std::uint64_t, std::size_t> pos_;   // key -> index in B
    std::unordered_set<std::uint64_t> done_;
    std::size_t seq_ = 0;
};

} // namespace detail

// ---- selection strategies -----------------------------------------------------

struct NormalStrategy {
    static constexpr std::string_view name = "normal";
    template<typename Pair, typename O>
    static bool better(const Pair& a, const Pair& b, O order) {
        if (auto c = order(a.lcm, b.lcm); c != 0) return c < 0;
        return a.seq < b.seq;
    }
};

struct SugarStrategy {
    static constexpr std::string_view name = "sugar";
    template<typename Pair, typename O>
    static bool better(const Pair& a, const Pair& b, O order) {
        if (a.sugar != b.sugar) return a.sugar < b.sugar;
        if (auto c = order(a.lcm, b.lcm); c != 0) return c < 0;
        return a.seq < b.seq;
    }
};

// ---- update procedures --------------------------------------------------------

// Update: G := G + {g}, B := B + {(f, g) : f in G}.
struct UpdateAll {
    static constexpr std::string_view name = "all pairs";
    template<typename State>
    static void update(State& s, std::size_t g) {
        for (std::size_t f : s.G) s.push(s.make_pair(f, g));
        s.activate(g);
    }
    template<typename State, typename Pair>
    static bool skip(State&, const Pair&) { return false; }
};

// Cox, Little, O'Shea, ch. 2, par. 9, Theorem 11: a selected pair (i, j) is
// skipped if LM(f_i), LM(f_j) are coprime, or if there is k with
// LM(f_k) | lcm(LM(f_i), LM(f_j)) whose pairs with i and j are no longer in B.
struct UpdateBuchbergerCriteria {
    static constexpr std::string_view name = "Buchberger criteria";
    template<typename State>
    static void update(State& s, std::size_t g) { UpdateAll::update(s, g); }
    template<typename State, typename Pair>
    static bool skip(State& s, const Pair& p) {
        if (s.coprime(p.i, p.j)) return true;
        for (std::size_t k : s.G) {
            if (k == p.i || k == p.j) continue;
            if (may_divide(s.lm_mask[k], p.lcm_mask) && s.lm[k].divides(p.lcm) && !s.in_B(p.i, k) && !s.in_B(p.j, k))
                return true;
        }
        return false;
    }
};

// Gebauer, Moller (procedure UPDATE of Becker, Weispfenning, Groebner Bases,
// 1993, 5.5).
struct UpdateGebauerMoller {
    static constexpr std::string_view name = "Gebauer-Moller";
    template<typename State>
    static void update(State& s, std::size_t g) {
        using M = typename State::M;
        const std::size_t n = s.G.size();
        std::vector<M> L(n);
        std::vector<DivMask> Lmask(n);
        for (std::size_t a = 0; a < n; ++a) {
            L[a] = s.lcm_of(s.G[a], g);
            Lmask[a] = DivMask{s.lm_mask[s.G[a]].bits | s.lm_mask[g].bits};
        }
        // M and F criteria: (h1, g) is kept if LM(h1), LM(g) are coprime or no
        // other remaining or kept pair (h2, g) has lcm(h2, g) | lcm(h1, g)
        std::vector<std::size_t> D;
        for (std::size_t a = 0; a < n; ++a) {
            bool dominated = false;
            if (!s.coprime(s.G[a], g)) {
                for (std::size_t b = a + 1; b < n && !dominated; ++b)
                    dominated = may_divide(Lmask[b], Lmask[a]) && L[b].divides(L[a]);
                for (std::size_t d : D) {
                    if (dominated) break;
                    dominated = may_divide(Lmask[d], Lmask[a]) && L[d].divides(L[a]);
                }
            }
            if (dominated) ++s.stats().pairs_removed;
            else D.push_back(a);
        }
        // B criterion on the old pairs
        const auto& lmg = s.lm[g];
        const DivMask gmask = s.lm_mask[g];
        s.remove_pairs([&](const auto& p) {
            if (!may_divide(gmask, p.lcm_mask) || !lmg.divides(p.lcm)) return false;
            return !(s.lcm_of(p.i, g) == p.lcm) && !(s.lcm_of(p.j, g) == p.lcm);
        });
        // product criterion on the new pairs
        for (std::size_t a : D) {
            if (s.coprime(s.G[a], g)) ++s.stats().pairs_removed;
            else s.push(s.make_pair(s.G[a], g));
        }
        // elements with a leading monomial divisible by LM(g) leave G
        std::vector<std::size_t> gone;
        for (std::size_t f : s.G)
            if (may_divide(gmask, s.lm_mask[f]) && lmg.divides(s.lm[f])) gone.push_back(f);
        for (std::size_t f : gone) s.deactivate(f);
        s.activate(g);
    }
    template<typename State, typename Pair>
    static bool skip(State&, const Pair&) { return false; }
};

// Agievich, "Usovershenstvovannyi algoritm Bukhbergera" (UpdateEx).
struct UpdateEx {
    static constexpr std::string_view name = "UpdateEx";
    template<typename State>
    static void update(State& s, std::size_t g) {
        const auto& lmg = s.lm[g];
        const DivMask gmask = s.lm_mask[g];
        // 1. remove (f, h) with LM(h) not dividing LM(f) and LM(g) | lcm(f, h)
        s.remove_pairs([&](const auto& p) {
            return may_divide(gmask, p.lcm_mask) && !s.lm[p.j].divides(s.lm[p.i]) && lmg.divides(p.lcm);
        });
        // 2. r-pairs: f with LM(g) | LM(f) leaves G, the pair (f, g) is kept
        std::vector<std::size_t> gone;
        for (std::size_t f : s.G)
            if (may_divide(gmask, s.lm_mask[f]) && lmg.divides(s.lm[f])) gone.push_back(f);
        for (std::size_t f : gone) {
            s.deactivate(f);
            s.push(s.make_pair(f, g));
        }
        // 3. R := {(f, g) : f in G}
        const std::size_t n = s.G.size();
        std::vector<typename State::M> L(n);
        std::vector<DivMask> Lmask(n);
        std::vector<char> alive(n, 1);
        for (std::size_t a = 0; a < n; ++a) {
            L[a] = s.lcm_of(s.G[a], g);
            Lmask[a] = DivMask{s.lm_mask[s.G[a]].bits | gmask.bits};
        }
        // 4. a pair with a common divisor of the leading monomials is removed if
        //    another pair (h, g) of R has lcm(h, g) | lcm(f, g) and either LM(g)
        //    does not divide lcm(f, h), or it does and (f, h) is already processed
        for (std::size_t a = 0; a < n; ++a) {
            const std::size_t f = s.G[a];
            if (s.coprime(f, g)) continue;
            for (std::size_t b = 0; b < n; ++b) {
                if (b == a || !alive[b] || !may_divide(Lmask[b], Lmask[a]) || !L[b].divides(L[a])) continue;
                const std::size_t h = s.G[b];
                const bool divides = lmg.divides(s.lcm_of(f, h));
                if (!divides || s.processed(f, h)) {
                    alive[a] = 0;
                    ++s.stats().pairs_removed;
                    break;
                }
            }
        }
        // 5. pairs without a common divisor (product criterion)
        for (std::size_t a = 0; a < n; ++a)
            if (alive[a] && s.coprime(s.G[a], g)) {
                alive[a] = 0;
                ++s.stats().pairs_removed;
            }
        // 6, 7. G := G + {g}, B := B + R
        std::vector<std::size_t> R;
        for (std::size_t a = 0; a < n; ++a)
            if (alive[a]) R.push_back(s.G[a]);
        s.activate(g);
        for (std::size_t f : R) s.push(s.make_pair(f, g));
    }
    template<typename State, typename Pair>
    static bool skip(State&, const Pair&) { return false; }
};

// The sugar strategy without the reduction steps: the remainder inherits the
// sugar of its S-pair. This is a common simplification and it is wrong for
// non-homogeneous systems (a remainder whose degree grew during the reduction
// looks "cheap"); it is kept for the experiment that measures the difference.
struct SugarInheritedStrategy : SugarStrategy {
    static constexpr std::string_view name = "sugar-inherited";
    static constexpr bool raise_sugar = false;
};

namespace detail {
template<typename S>
constexpr bool raises_sugar() {
    if constexpr (requires { S::raise_sugar; }) return S::raise_sugar;
    else return true;
}
} // namespace detail

template<typename U, typename P>
concept PairUpdate =requires(detail::BuchbergerState<P>& s, std::size_t g,
                              const typename detail::BuchbergerState<P>::Pair& p) {
    { U::name } -> std::convertible_to<std::string_view>;
    U::update(s, g);
    { U::skip(s, p) } -> std::convertible_to<bool>;
};

template<typename S, typename P>
concept PairStrategy = requires(const typename detail::BuchbergerState<P>::Pair& a, typename P::order_type o) {
    { S::name } -> std::convertible_to<std::string_view>;
    { S::better(a, a, o) } -> std::convertible_to<bool>;
};

// ---- the algorithms ---------------------------------------------------------------

// The improved algorithm with a set of critical pairs. Returns the reduced
// Groebner basis of <F>.
template<typename Update = UpdateGebauerMoller, typename Strategy = NormalStrategy, GroebnerPolynomial P>
    requires PairUpdate<Update, P> && PairStrategy<Strategy, P>
std::vector<P> buchberger(std::span<const P> F, GroebnerStats* stats = nullptr) {
    using O = typename P::order_type;
    using Pair = typename detail::BuchbergerState<P>::Pair;
    detail::BuchbergerState<P> s(stats);
    // Selection is a priority queue: new pairs are pushed as the update
    // procedures create them, removed pairs stay in the heap and are thrown
    // away when popped (lazy deletion; a pair is alive iff it is still in B).
    // The best pair is popped in O(log |B|) instead of a scan of B.
    const auto worse = [](const Pair& a, const Pair& b) { return Strategy::better(b, a, O{}); };
    std::vector<Pair> heap, created;
    s.fresh = &created;
    auto drain = [&] {
        for (Pair& p : created) {
            heap.push_back(std::move(p));
            std::push_heap(heap.begin(), heap.end(), worse);
        }
        created.clear();
    };
    auto insert = [&](P g, std::uint64_t sugar) {
        const std::size_t id = s.add(normalize_generator(g), sugar);
        Update::update(s, id);
        drain();
    };
    for (const P& f : F) {
        if (f.is_zero()) continue;
        std::uint64_t deg = 0;
        for (const auto& t : f.terms()) deg = std::max<std::uint64_t>(deg, t.monomial.degree());
        const std::uint64_t input_deg = deg;
        P g = s.reduce_tracked(f, deg);
        if constexpr (!detail::raises_sugar<Strategy>()) deg = input_deg;
        if (!g.is_zero()) insert(std::move(g), deg);
    }
    while (!s.B.empty()) {
        std::pop_heap(heap.begin(), heap.end(), worse);
        const Pair best = std::move(heap.back());
        heap.pop_back();
        if (!s.in_B(best.i, best.j)) continue;   // removed by the update criteria
        auto p = s.take(s.position(best.i, best.j));
        if (Update::skip(s, p)) {
            ++s.stats().pairs_skipped;
            continue;
        }
        std::uint64_t sugar = p.sugar;
        P g = s.reduce_tracked(s_polynomial(s.polys[p.i], s.polys[p.j]), sugar);
        if constexpr (!detail::raises_sugar<Strategy>()) sugar = p.sugar;
        ++s.stats().pairs_reduced;
        if (g.is_zero()) ++s.stats().zero_reductions;
        else insert(std::move(g), sugar);
    }
    return reduced_basis(std::span<const P>(s.G_polys));
}

template<typename Update = UpdateGebauerMoller, typename Strategy = NormalStrategy, GroebnerPolynomial P>
    requires PairUpdate<Update, P> && PairStrategy<Strategy, P>
std::vector<P> buchberger(const std::vector<P>& F, GroebnerStats* stats = nullptr) {
    return buchberger<Update, Strategy>(std::span<const P>(F), stats);
}

// The simplest algorithm (Cox, Little, O'Shea, ch. 2, par. 7, Theorem 2):
//   G := F; repeat G' := G; for every pair {p, q} of G': r := remainder of
//   S(p, q) modulo G'; if r != 0: G := G + {r}; until G = G'.
template<PolynomialOverField P>
std::vector<P> buchberger_classic(std::span<const P> F, GroebnerStats* stats = nullptr) {
    GroebnerStats local;
    GroebnerStats& st = stats ? *stats : local;
    std::vector<P> G;
    for (const P& f : F)
        if (!f.is_zero()) G.push_back(f);
    st.basis_insertions = G.size();
    while (true) {
        const std::vector<P> prev = G;
        const std::span<const P> Gp(prev);
        for (std::size_t i = 0; i < prev.size(); ++i)
            for (std::size_t j = i + 1; j < prev.size(); ++j) {
                ++st.pairs_created;
                P r = reduce(s_polynomial(prev[i], prev[j]), Gp, &st.reduction);
                ++st.pairs_reduced;
                if (r.is_zero()) {
                    ++st.zero_reductions;
                } else {
                    G.push_back(std::move(r));
                    ++st.basis_insertions;
                }
            }
        st.max_basis = std::max(st.max_basis, G.size());
        if (G.size() == prev.size()) break;
    }
    return reduced_basis(std::span<const P>(G));
}

template<PolynomialOverField P>
std::vector<P> buchberger_classic(const std::vector<P>& F, GroebnerStats* stats = nullptr) {
    return buchberger_classic(std::span<const P>(F), stats);
}

} // namespace algebra
