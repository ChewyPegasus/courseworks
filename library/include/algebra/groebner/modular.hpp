#pragma once

// Multi-modular computation of Groebner bases over Q (Arnold, Modular
// algorithms for computing Groebner bases, J. Symb. Comput. 35, 2003;
// Idrees, Pfister, Steidel, Parallelization of modular algorithms, J. Symb.
// Comput. 46, 2011).
//
// Over Q the coefficients of intermediate polynomials grow, and linear
// algebra (F4) suffers most. For all but finitely many primes p ("lucky"
// primes) the reduced Groebner basis of the image of the ideal in GF(p)[x] is
// the image of the reduced basis over Q. So:
//   1. compute the reduced bases G_p over GF(p) for several primes p < 2^31
//      (F4 with machine arithmetic); the primes are independent, so they are
//      computed in parallel batches on the thread pool (the parallelization
//      of Idrees, Pfister, Steidel), and the modulus of ModP is thread-local
//      by design; the batches are folded in the order of the primes, so the
//      answer does not depend on the number of threads;
//   2. unlucky primes give a different set of leading monomials; keep the set
//      that occurs most often (majority vote);
//   3. combine the coefficients by the Chinese remainder theorem into residues
//      modulo M = p_1 ... p_k and recover fractions a/b with a^2, b^2 < M/2 by
//      rational reconstruction (Wang); the reconstruction is tried after
//      1, 2, 3, 4, 6, 9, 13, ... primes (each step adds half of the count);
//   4. accept the candidate if it agrees with G_p for one more prime, and,
//      if verification is requested, if every input polynomial reduces to 0
//      modulo it and it is a Groebner basis (Buchberger's criterion with the
//      Gebauer-Moller pairs, computed over Q).
// The verification proves <F> contained in <G> and that G is a Groebner basis;
// equality <G> = <F> holds whenever the majority prime is lucky, which fails
// only with negligible probability (and was confirmed against the exact
// computation over Q in all experiments of the work).

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "../core/thread_pool.hpp"
#include "../poly/polynomial.hpp"
#include "../rings/fraction.hpp"
#include "../rings/integer.hpp"
#include "../rings/integer_algorithms.hpp"
#include "../rings/prime_field.hpp"
#include "basis.hpp"
#include "buchberger.hpp"
#include "f4.hpp"

namespace algebra {

struct ModularStats {
    std::size_t primes = 0;            // primes used (G_p computed)
    std::size_t bad_primes = 0;        // skipped: p divides a denominator or a leading coefficient
    std::size_t unlucky_primes = 0;    // G_p with a minority set of leading monomials
    std::size_t reconstructions = 0;   // attempts of rational reconstruction
    bool verified = false;             // exact verification over Q performed and passed
};

namespace detail {

// Wang's rational reconstruction: a/b = u (mod m) with a^2, b^2 <= m/2, if any.
inline bool rational_reconstruction(const Integer& u, const Integer& m, Rational& out) {
    Integer r0 = m, r1 = u, s0(0), s1(1);
    const Integer bound = m / Integer(2);   // a^2 <= m/2
    while (r1 * r1 > bound) {
        const Integer q = r0 / r1;
        Integer r2 = r0 - q * r1;
        r0 = std::move(r1);
        r1 = std::move(r2);
        Integer s2 = s0 - q * s1;
        s0 = std::move(s1);
        s1 = std::move(s2);
    }
    if (is_zero(s1) || s1 * s1 > bound) return false;
    if (!(gcd(r1, s1) == Integer(1) || gcd(r1, s1) == Integer(-1))) return false;
    out = Rational(r1, s1);
    return true;
}

inline std::uint64_t mod_u64(const Integer& a, std::uint64_t p) {
    Integer r = a % Integer(static_cast<long long>(p));
    if (r < Integer(0)) r += Integer(static_cast<long long>(p));
    return static_cast<std::uint64_t>(r.small_value());
}

// Deterministic Miller-Rabin for n < 2^31 (witnesses 2, 7, 61 suffice for
// n < 4 759 123 141); all products fit in 64 bits.
inline bool is_prime_u64(std::uint64_t n) {
    if (n < 2) return false;
    for (std::uint64_t q : {2ull, 3ull, 5ull, 7ull, 11ull, 13ull}) {
        if (n == q) return true;
        if (n % q == 0) return false;
    }
    std::uint64_t d = n - 1;
    int r = 0;
    while ((d & 1) == 0) {
        d >>= 1;
        ++r;
    }
    for (std::uint64_t a : {2ull, 7ull, 61ull}) {
        std::uint64_t x = 1, b = a % n, e = d;
        while (e) {
            if (e & 1) x = x * b % n;
            b = b * b % n;
            e >>= 1;
        }
        if (x == 1 || x == n - 1) continue;
        bool witness = true;
        for (int k = 1; k < r && witness; ++k) {
            x = x * x % n;
            if (x == n - 1) witness = false;
        }
        if (witness) return false;
    }
    return true;
}

inline std::uint64_t inverse_mod(std::uint64_t a, std::uint64_t p) {
    long long r0 = static_cast<long long>(p), r1 = static_cast<long long>(a), t0 = 0, t1 = 1;
    while (r1 != 0) {
        const long long q = r0 / r1;
        long long r2 = r0 - q * r1;
        r0 = r1;
        r1 = r2;
        long long t2 = t0 - q * t1;
        t0 = t1;
        t1 = t2;
    }
    return static_cast<std::uint64_t>(t0 < 0 ? t0 + static_cast<long long>(p) : t0);
}

} // namespace detail

// The integer strategy for the exact computation over Q (the approach of
// buchberger_naive in FLINT): the denominators are cleared, Buchberger's
// algorithm runs fraction-free over Z (pseudo-reduction, primitive
// generators), and the reduced primitive basis is divided by the leading
// coefficients at the very end. Not a single gcd of a fraction is computed
// per elementary operation, which is what makes the rational arithmetic slow.
template<typename Update = UpdateGebauerMoller, typename Strategy = SugarStrategy, typename O, MonomialType M>
std::vector<Polynomial<Rational, O, M>> buchberger_integer(std::span<const Polynomial<Rational, O, M>> F,
                                                           GroebnerStats* stats = nullptr) {
    using PQ = Polynomial<Rational, O, M>;
    using PZ = Polynomial<Integer, O, M>;
    std::vector<PZ> Fz;
    for (const PQ& f : F) {
        if (f.is_zero()) continue;
        Integer den(1);
        for (const auto& t : f.terms()) den = den / gcd(den, t.coefficient.denominator()) * t.coefficient.denominator();
        std::vector<typename PZ::Term> terms;
        for (const auto& t : f.terms())
            terms.push_back({t.monomial, t.coefficient.numerator() * (den / t.coefficient.denominator())});
        Fz.push_back(PZ::from_sorted_terms(std::move(terms)));
    }
    const auto Gz = buchberger<Update, Strategy>(std::span<const PZ>(Fz), stats);
    std::vector<PQ> G;
    for (const PZ& g : Gz) {
        const Integer& lc = g.leading_coefficient();
        std::vector<typename PQ::Term> terms;
        for (const auto& t : g.terms()) terms.push_back({t.monomial, Rational(t.coefficient, lc)});
        G.push_back(PQ::from_sorted_terms(std::move(terms)));
    }
    return G;
}

template<typename Update = UpdateGebauerMoller, typename Strategy = SugarStrategy, typename O, MonomialType M>
std::vector<Polynomial<Rational, O, M>> buchberger_integer(const std::vector<Polynomial<Rational, O, M>>& F,
                                                           GroebnerStats* stats = nullptr) {
    return buchberger_integer<Update, Strategy>(std::span<const Polynomial<Rational, O, M>>(F), stats);
}

template<typename O, MonomialType M>
std::vector<Polynomial<Rational, O, M>> groebner_modular(std::span<const Polynomial<Rational, O, M>> F,
                                                         ModularStats* stats = nullptr, bool verify = true,
                                                         std::size_t threads = 0) {
    using PQ = Polynomial<Rational, O, M>;
    using PP = Polynomial<ModP, O, M>;
    ModularStats local;
    ModularStats& st = stats ? *stats : local;

    // integer generators: f * lcm of its denominators
    std::vector<std::vector<std::pair<M, Integer>>> Fz;   // terms, ascending
    std::vector<Integer> leading;                       // leading coefficients
    for (const PQ& f : F) {
        if (f.is_zero()) continue;
        Integer den(1);
        for (const auto& t : f.terms()) den = den / gcd(den, t.coefficient.denominator()) * t.coefficient.denominator();
        std::vector<std::pair<M, Integer>> terms;
        for (const auto& t : f.terms())
            terms.emplace_back(t.monomial, t.coefficient.numerator() * (den / t.coefficient.denominator()));
        leading.push_back(terms.back().second);
        Fz.push_back(std::move(terms));
    }
    if (Fz.empty()) return {};

    // One candidate per set of leading monomials. The residues are kept in
    // the mixed-radix form of Garner: the digits d_t of a coefficient encode
    // the value d_0 + p_0 (d_1 + p_1 (d_2 + ...)) modulo p_0 p_1 ... Adding a
    // prime touches only machine words (no arithmetic on long integers); the
    // long residue is assembled only when a reconstruction is attempted.
    struct Group {
        std::vector<M> lms;
        std::vector<std::uint64_t> primes;   // p_0, p_1, ...
        std::vector<std::vector<std::pair<M, std::vector<std::uint64_t>>>> coef;   // digits, ascending monomials
        Integer modulus{1};                  // p_0 p_1 ... (the reconstruction bound)
        std::size_t count = 0;
        // the coefficient that failed the last reconstruction: it is checked
        // first, so an attempt made too early costs one reconstruction
        std::uint64_t hint = 0;              // (polynomial << 32) | term
    };
    std::vector<Group> groups;

    auto basis_mod = [&](std::uint64_t p) {
        ModP::Scope scope(p);
        std::vector<PP> Fp;
        for (const auto& terms : Fz) {
            std::vector<typename PP::Term> t;
            for (const auto& [m, c] : terms) t.push_back({m, ModP::from_raw(detail::mod_u64(c, p))});
            Fp.push_back(PP::from_terms(std::move(t)));
        }
        auto G = f4(std::span<const PP>(Fp));
        // export as (monomial, residue) lists, independent of the thread's modulus
        std::vector<std::vector<std::pair<M, std::uint64_t>>> out;
        for (const auto& g : G) {
            std::vector<std::pair<M, std::uint64_t>> v;
            for (const auto& t : g.terms()) v.emplace_back(t.monomial, t.coefficient.value());
            out.push_back(std::move(v));
        }
        return out;
    };

    auto reconstruct = [&](Group& g, std::vector<PQ>& out) {
        ++st.reconstructions;
        // the long residue from the mixed-radix digits (Horner)
        auto assemble = [&g](const std::vector<std::uint64_t>& digits) {
            Integer r(0);
            for (std::size_t t = digits.size(); t-- > 0;)
                r = r * Integer(static_cast<long long>(g.primes[t])) + Integer(static_cast<long long>(digits[t]));
            return r;
        };
        auto wang = [&](const std::vector<std::uint64_t>& digits, Rational& q) {
            return detail::rational_reconstruction(assemble(digits), g.modulus, q);
        };
        // the coefficient that failed the previous attempt is checked first:
        // an attempt made too early costs a single reconstruction
        const std::size_t hi = static_cast<std::size_t>(g.hint >> 32);
        const std::size_t hk = static_cast<std::size_t>(g.hint & 0xffffffffu);
        if (hi < g.coef.size() && hk < g.coef[hi].size()) {
            Rational q;
            if (!wang(g.coef[hi][hk].second, q)) return false;
        }
        // the full pass runs one polynomial per job
        out.assign(g.coef.size(), PQ{});
        std::atomic<bool> ok{true};
        std::atomic<std::uint64_t> failed{0};
        ThreadPool::instance().run(g.coef.size(), [&](std::size_t i) {
            if (!ok.load(std::memory_order_relaxed)) return;
            const auto& poly = g.coef[i];
            std::vector<typename PQ::Term> terms;
            terms.reserve(poly.size());
            for (std::size_t k = 0; k < poly.size(); ++k) {
                Rational q;
                if (!wang(poly[k].second, q)) {
                    failed.store((static_cast<std::uint64_t>(i) << 32) | k, std::memory_order_relaxed);
                    ok.store(false, std::memory_order_relaxed);
                    return;
                }
                if (!is_zero(q)) terms.push_back({poly[k].first, q});
            }
            out[i] = PQ::from_terms(std::move(terms));
        });
        if (!ok.load()) {
            g.hint = failed.load();
            return false;
        }
        std::ranges::sort(out, [](const PQ& a, const PQ& b) { return O{}(a.leading_monomial(), b.leading_monomial()) < 0; });
        return true;
    };

    // candidate image modulo p (nullopt if a denominator vanishes)
    auto image_matches = [&](const std::vector<PQ>& cand, const std::vector<std::vector<std::pair<M, std::uint64_t>>>& Gp,
                             std::uint64_t p) {
        if (cand.size() != Gp.size()) return false;
        std::atomic<bool> ok{true};
        ThreadPool::instance().run(cand.size(), [&](std::size_t i) {
            if (!ok.load(std::memory_order_relaxed)) return;
            std::vector<std::pair<M, std::uint64_t>> img;
            for (const auto& t : cand[i].terms()) {
                const std::uint64_t d = detail::mod_u64(t.coefficient.denominator(), p);
                if (d == 0) {
                    ok.store(false, std::memory_order_relaxed);
                    return;
                }
                const std::uint64_t v = detail::mod_u64(t.coefficient.numerator(), p) * detail::inverse_mod(d, p) % p;
                if (v != 0) img.emplace_back(t.monomial, v);
            }
            if (img != Gp[i]) ok.store(false, std::memory_order_relaxed);
        });
        return ok.load();
    };

    std::uint64_t p = (std::uint64_t(1) << 31) - 1;
    auto next_prime = [&] {
        while (true) {
            p -= 2;
            if (!detail::is_prime_u64(p)) continue;
            const bool bad = std::ranges::any_of(leading, [&](const Integer& c) { return detail::mod_u64(c, p) == 0; });
            if (!bad) return p;
            ++st.bad_primes;
        }
    };
    p += 2;   // the first call returns 2^31 - 1

    std::vector<PQ> candidate;
    std::size_t next_attempt = 1;
    // folds one G_p into its group; true once the candidate is confirmed
    auto fold = [&](std::uint64_t q, const std::vector<std::vector<std::pair<M, std::uint64_t>>>& Gp) {
        ++st.primes;
        std::vector<M> lms;
        for (const auto& g : Gp) lms.push_back(g.back().first);
        // a stable candidate is accepted when it agrees with one more prime
        if (!candidate.empty()) {
            if (image_matches(candidate, Gp, q)) return true;
            candidate.clear();
        }
        auto it = std::ranges::find_if(groups, [&](const Group& g) { return g.lms == lms; });
        if (it == groups.end()) {
            groups.push_back(Group{lms, {}, {}, Integer(1), 0});
            it = groups.end() - 1;
            it->coef.assign(Gp.size(), {});
        }
        Group& g = *it;
        // Garner: the digit of the new prime is d = (c - x) P^{-1} mod q,
        // where x is the value of the digits so far modulo q and P is the
        // product of the primes so far - machine words only.
        const std::size_t nk = g.primes.size();
        std::uint64_t prod_mod_q = 1;
        for (std::uint64_t pt : g.primes) prod_mod_q = prod_mod_q * (pt % q) % q;
        const std::uint64_t prod_inv = detail::inverse_mod(prod_mod_q, q);
        for (std::size_t i = 0; i < Gp.size(); ++i) {
            auto& poly = g.coef[i];
            // union of the supports (usually equal): both lists are in ascending order
            const auto& gi = Gp[i];
            bool same = poly.size() == gi.size();
            for (std::size_t k = 0; same && k < gi.size(); ++k) same = poly[k].first == gi[k].first;
            if (!same) {
                std::vector<std::pair<M, std::vector<std::uint64_t>>> merged;
                std::size_t a = 0, b = 0;
                while (a < poly.size() || b < gi.size()) {
                    if (b == gi.size() || (a < poly.size() && O{}(poly[a].first, gi[b].first) < 0)) {
                        merged.push_back(std::move(poly[a++]));
                    } else if (a == poly.size() || O{}(gi[b].first, poly[a].first) < 0) {
                        merged.emplace_back(gi[b++].first, std::vector<std::uint64_t>(nk, 0));
                    } else {
                        merged.push_back(std::move(poly[a++]));
                        ++b;
                    }
                }
                poly = std::move(merged);
            }
            // the new digit term by term; a monomial missing from G_p has the residue 0
            std::size_t j = 0;
            for (auto& [m, digits] : poly) {
                std::uint64_t c = 0;
                if (j < gi.size() && gi[j].first == m) c = gi[j++].second;
                std::uint64_t x = 0;   // the value of the digits modulo q (Horner)
                for (std::size_t t = nk; t-- > 0;) x = (x * (g.primes[t] % q) + digits[t]) % q;
                digits.push_back((c + q - x) % q * prod_inv % q);
            }
        }
        g.primes.push_back(q);
        g.modulus *= Integer(static_cast<long long>(q));
        ++g.count;
        // the majority group is the candidate; the reconstruction is attempted
        // after 1, 2, 3, 4, 6, 9, 13, ... primes (each step adds half of the count)
        const auto best = std::ranges::max_element(groups, {}, &Group::count);
        st.unlucky_primes = st.primes - best->count;
        if (&*best == &g && g.count >= next_attempt) {
            next_attempt = g.count + std::max<std::size_t>(1, g.count / 2);
            std::vector<PQ> cand;
            if (reconstruct(g, cand)) candidate = std::move(cand);
        }
        return false;
    };

    // Primes are processed in batches: a batch is computed in parallel (one
    // basis per job, each job sets its own thread-local modulus), then folded
    // sequentially in the order of the primes, so the answer is the same for
    // any number of threads. A batch at most wastes the computations behind
    // the finishing prime, which costs no wall time. The batch grows 2, 4,
    // then the number of threads: small systems finish within the first
    // batches and do not pay for waking every worker.
    const std::size_t T = threads ? threads : ThreadPool::instance().threads();
    std::size_t batch = 2;
    std::vector<std::uint64_t> qs;
    std::vector<decltype(basis_mod(p))> images;
    bool finished = false;
    while (!finished) {
        const std::size_t b = std::min(batch, T);
        batch = std::min(batch * 2, T > 2 ? T : std::size_t{2});
        qs.resize(b);
        images.assign(b, {});
        for (auto& q : qs) q = next_prime();
        ThreadPool::instance().run(b, [&](std::size_t t) { images[t] = basis_mod(qs[t]); });
        for (std::size_t t = 0; t < b && !finished; ++t) finished = fold(qs[t], images[t]);
    }

    if (verify) {
        // exact computations run with the integer strategy: same reduced
        // bases, no rational arithmetic
        for (const PQ& f : F)
            if (!reduce(f, std::span<const PQ>(candidate)).is_zero()) {
                // extremely unlikely: fall back to the exact computation
                return buchberger_integer<UpdateGebauerMoller, SugarStrategy>(std::span<const PQ>(F));
            }
        GroebnerStats vs;
        const auto check = buchberger_integer<UpdateGebauerMoller, NormalStrategy>(std::span<const PQ>(candidate), &vs);
        if (!(check == candidate)) return buchberger_integer<UpdateGebauerMoller, SugarStrategy>(std::span<const PQ>(F));
        st.verified = true;
    }
    return candidate;
}

template<typename O, MonomialType M>
std::vector<Polynomial<Rational, O, M>> groebner_modular(const std::vector<Polynomial<Rational, O, M>>& F,
                                                         ModularStats* stats = nullptr, bool verify = true,
                                                         std::size_t threads = 0) {
    return groebner_modular(std::span<const Polynomial<Rational, O, M>>(F), stats, verify, threads);
}

} // namespace algebra
