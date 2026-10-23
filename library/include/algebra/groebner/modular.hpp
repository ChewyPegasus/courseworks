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
//      (F4 with machine arithmetic);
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
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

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

template<typename O, MonomialType M>
std::vector<Polynomial<Rational, O, M>> groebner_modular(std::span<const Polynomial<Rational, O, M>> F,
                                                         ModularStats* stats = nullptr, bool verify = true) {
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

    // one candidate per set of leading monomials: CRT residues term by term
    struct Group {
        std::vector<M> lms;
        std::vector<std::vector<std::pair<M, Integer>>> coef;   // residues, ascending monomials
        Integer modulus{1};
        std::size_t count = 0;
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

    auto reconstruct = [&](const Group& g, std::vector<PQ>& out) {
        ++st.reconstructions;
        out.clear();
        for (const auto& poly : g.coef) {
            std::vector<typename PQ::Term> terms;
            for (const auto& [m, r] : poly) {
                Rational q;
                if (!detail::rational_reconstruction(r, g.modulus, q)) return false;
                if (!is_zero(q)) terms.push_back({m, q});
            }
            out.push_back(PQ::from_terms(std::move(terms)));
        }
        std::ranges::sort(out, [](const PQ& a, const PQ& b) { return O{}(a.leading_monomial(), b.leading_monomial()) < 0; });
        return true;
    };

    // candidate image modulo p (nullopt if a denominator vanishes)
    auto image_matches = [&](const std::vector<PQ>& cand, const std::vector<std::vector<std::pair<M, std::uint64_t>>>& Gp,
                             std::uint64_t p) {
        if (cand.size() != Gp.size()) return false;
        for (std::size_t i = 0; i < cand.size(); ++i) {
            std::vector<std::pair<M, std::uint64_t>> img;
            for (const auto& t : cand[i].terms()) {
                const std::uint64_t d = detail::mod_u64(t.coefficient.denominator(), p);
                if (d == 0) return false;
                const std::uint64_t v = detail::mod_u64(t.coefficient.numerator(), p) * detail::inverse_mod(d, p) % p;
                if (v != 0) img.emplace_back(t.monomial, v);
            }
            if (img != Gp[i]) return false;
        }
        return true;
    };

    std::uint64_t p = (std::uint64_t(1) << 31) - 1;
    auto next_prime = [&] {
        while (true) {
            p -= 2;
            if (!is_prime(Integer(static_cast<long long>(p)))) continue;
            const bool bad = std::ranges::any_of(leading, [&](const Integer& c) { return detail::mod_u64(c, p) == 0; });
            if (!bad) return p;
            ++st.bad_primes;
        }
    };
    p += 2;   // the first call returns 2^31 - 1

    std::vector<PQ> candidate;
    std::size_t next_attempt = 1;
    while (true) {
        const std::uint64_t q = next_prime();
        const auto Gp = basis_mod(q);
        ++st.primes;
        std::vector<M> lms;
        for (const auto& g : Gp) lms.push_back(g.back().first);
        // a stable candidate is accepted when it agrees with one more prime
        if (!candidate.empty()) {
            if (image_matches(candidate, Gp, q)) break;
            candidate.clear();
        }
        auto it = std::ranges::find_if(groups, [&](const Group& g) { return g.lms == lms; });
        if (it == groups.end()) {
            groups.push_back(Group{lms, {}, Integer(1), 0});
            it = groups.end() - 1;
            it->coef.assign(Gp.size(), {});
        }
        Group& g = *it;
        // CRT: x = r + M ((c - r) M^{-1} mod q) for every monomial of the union of supports
        const Integer Mq(static_cast<long long>(q));
        const std::uint64_t m_mod_q = detail::mod_u64(g.modulus, q);
        const std::uint64_t m_inv = detail::inverse_mod(m_mod_q, q);
        for (std::size_t i = 0; i < Gp.size(); ++i) {
            auto& poly = g.coef[i];
            // union of the supports (usually equal): both lists are in ascending order
            const auto& gi = Gp[i];
            bool same = poly.size() == gi.size();
            for (std::size_t k = 0; same && k < gi.size(); ++k) same = poly[k].first == gi[k].first;
            if (!same) {
                std::vector<std::pair<M, Integer>> merged;
                std::size_t a = 0, b = 0;
                while (a < poly.size() || b < gi.size()) {
                    if (b == gi.size() || (a < poly.size() && O{}(poly[a].first, gi[b].first) < 0)) {
                        merged.push_back(std::move(poly[a++]));
                    } else if (a == poly.size() || O{}(gi[b].first, poly[a].first) < 0) {
                        merged.emplace_back(gi[b++].first, Integer(0));
                    } else {
                        merged.push_back(std::move(poly[a++]));
                        ++b;
                    }
                }
                poly = std::move(merged);
            }
            // CRT term by term; a monomial missing from G_p has the residue 0
            std::size_t j = 0;
            for (auto& [m, r] : poly) {
                std::uint64_t c = 0;
                if (j < gi.size() && gi[j].first == m) c = gi[j++].second;
                const std::uint64_t r_mod = detail::mod_u64(r, q);
                const std::uint64_t k = (c + q - r_mod) % q * m_inv % q;
                if (k != 0) r += g.modulus * Integer(static_cast<long long>(k));
            }
        }
        g.modulus *= Mq;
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
    }

    if (verify) {
        for (const PQ& f : F)
            if (!reduce(f, std::span<const PQ>(candidate)).is_zero()) {
                // extremely unlikely: fall back to the exact computation
                return buchberger<UpdateGebauerMoller, SugarStrategy>(F);
            }
        GroebnerStats vs;
        const auto check = buchberger<UpdateGebauerMoller, NormalStrategy>(std::span<const PQ>(candidate), &vs);
        if (!(check == candidate)) return buchberger<UpdateGebauerMoller, SugarStrategy>(F);
        st.verified = true;
    }
    return candidate;
}

template<typename O, MonomialType M>
std::vector<Polynomial<Rational, O, M>> groebner_modular(const std::vector<Polynomial<Rational, O, M>>& F,
                                                         ModularStats* stats = nullptr, bool verify = true) {
    return groebner_modular(std::span<const Polynomial<Rational, O, M>>(F), stats, verify);
}

} // namespace algebra
