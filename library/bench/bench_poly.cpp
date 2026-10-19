// Benchmarks of the polynomial part of the library (experimental part of the
// coursework). Output: CSV lines
//     experiment,variant,ring,param,size,time_ms
// Usage: bench_poly [experiment ...]   (no arguments = all experiments)
//
// Methodology: the variants compared in one experiment point are measured
// INTERLEAVED (A, B, C, A, B, C, ...), so a drift of the CPU frequency or
// background load affects all of them equally; the median over the rounds is
// reported. A variant is dropped from further rounds once a single run of it
// exceeds 2 s (after at least 3 runs).

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <functional>
#include <print>
#include <queue>
#include <random>
#include <string>
#include <string_view>
#include <vector>

#include "algebra/algebra.hpp"
#include "algebra/poly/random.hpp"

using namespace algebra;

namespace {

using Fp = GFp<1000003>;
std::size_t sink = 0;  // keeps results observable for the optimizer

struct Variant {
    std::string name;
    std::string ring;
    long long param;
    std::function<std::size_t()> run;
};

// Interleaved rounds: at least 5 runs of every variant and 0.5 s in total,
// at most 15 rounds.
void measure_group(std::string_view exp, std::size_t size, std::vector<Variant> variants) {
    std::vector<std::vector<double>> times(variants.size());
    std::vector<bool> active(variants.size(), true);
    double total = 0;
    for (int round = 0; round < 15; ++round) {
        bool any = false;
        for (std::size_t v = 0; v < variants.size(); ++v) {
            if (!active[v]) continue;
            any = true;
            auto t0 = std::chrono::steady_clock::now();
            sink += variants[v].run();
            auto t1 = std::chrono::steady_clock::now();
            double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
            times[v].push_back(ms);
            total += ms;
            if (ms > 2000.0 && times[v].size() >= 3) active[v] = false;
        }
        if (!any || (round + 1 >= 5 && total >= 500.0)) break;
    }
    for (std::size_t v = 0; v < variants.size(); ++v) {
        auto t = times[v];
        std::ranges::sort(t);
        std::println("{},{},{},{},{},{:.4f}", exp, variants[v].name, variants[v].ring, variants[v].param, size,
                     t[t.size() / 2]);
    }
    std::fflush(stdout);
}

// ---- univariate multiplication ------------------------------------------------

template<typename R>
void univariate(std::string_view ring, std::size_t max_n) {
    std::mt19937_64 rng(1);
    RandomCoefficient<R> coeff{1000000};
    for (std::size_t n = 16; n <= max_n; n *= 2) {
        auto a = random_upoly<R>(rng, n - 1, coeff), b = random_upoly<R>(rng, n - 1, coeff);
        std::vector<Variant> vs{{"schoolbook", std::string(ring), 0,
                                 [&] { return mul_schoolbook(a.coeffs(), b.coeffs()).size(); }}};
        for (std::size_t th : {16u, 32u, 64u})
            vs.push_back({"karatsuba", std::string(ring), static_cast<long long>(th),
                          [&, th] { return mul_karatsuba(a.coeffs(), b.coeffs(), th).size(); }});
        measure_group("umul", n, std::move(vs));
    }
}

template<typename R>
void threshold(std::string_view ring, std::size_t n) {
    std::mt19937_64 rng(2);
    RandomCoefficient<R> coeff{1000000};
    auto a = random_upoly<R>(rng, n - 1, coeff), b = random_upoly<R>(rng, n - 1, coeff);
    std::vector<Variant> vs{{"schoolbook", std::string(ring), 0,
                             [&] { return mul_schoolbook(a.coeffs(), b.coeffs()).size(); }}};
    for (std::size_t th = 1; th <= 512; th *= 2)
        vs.push_back({"karatsuba", std::string(ring), static_cast<long long>(th),
                      [&, th] { return mul_karatsuba(a.coeffs(), b.coeffs(), th).size(); }});
    measure_group("uthreshold", n, std::move(vs));
}

// ---- multivariate multiplication -------------------------------------------------

// Fateman's benchmark: f = (1 + x + y + z + t)^n, compute f * (f + 1).
template<typename P>
P fateman(unsigned n) {
    P s = P::one();
    for (std::size_t i = 0; i < 4; ++i) s += P::variable(i);
    return pow(s, n);
}

// The first version of the heap algorithm (kept for the comparison of the two
// versions): std::priority_queue (top() must be copied), all n streams are
// inserted at once.
template<typename P>
P multiply_heap_v1(const P& f, const P& g) {
    using Term = typename P::Term;
    using M = typename P::monomial_type;
    using O = typename P::order_type;
    if (f.is_zero() || g.is_zero()) return P();
    const P& a = f.size() <= g.size() ? f : g;
    const P& b = f.size() <= g.size() ? g : f;
    struct Entry { M monomial; std::size_t i, j; };
    auto less = [](const Entry& x, const Entry& y) { return O{}(x.monomial, y.monomial) < 0; };
    std::priority_queue<Entry, std::vector<Entry>, decltype(less)> heap(less);
    const auto& at = a.terms();
    const auto& bt = b.terms();
    const std::size_t na = at.size(), nb = bt.size();
    auto ta = [&](std::size_t k) -> const Term& { return at[na - 1 - k]; };
    auto tb = [&](std::size_t k) -> const Term& { return bt[nb - 1 - k]; };
    for (std::size_t i = 0; i < na; ++i) heap.push({ta(i).monomial * tb(0).monomial, i, 0});
    std::vector<Term> out;
    while (!heap.empty()) {
        Entry e = heap.top();
        heap.pop();
        auto c = ta(e.i).coefficient * tb(e.j).coefficient;
        if (e.j + 1 < nb) heap.push({ta(e.i).monomial * tb(e.j + 1).monomial, e.i, e.j + 1});
        while (!heap.empty() && heap.top().monomial == e.monomial) {
            Entry s = heap.top();
            heap.pop();
            c += ta(s.i).coefficient * tb(s.j).coefficient;
            if (s.j + 1 < nb) heap.push({ta(s.i).monomial * tb(s.j + 1).monomial, s.i, s.j + 1});
        }
        if (!is_zero(c)) out.push_back({std::move(e.monomial), std::move(c)});
    }
    std::ranges::reverse(out);
    return P::from_sorted_terms(std::move(out));
}

void fateman_algorithms(unsigned max_n) {
    using P = Polynomial<Fp>;
    for (unsigned n = 2; n <= max_n; ++n) {
        P f = fateman<P>(n), g = f + P::one();
        measure_group("fateman", f.size(), {
            {"heap", "GF(p)", n, [&] { return P::multiply_heap(f, g).size(); }},
            {"sort", "GF(p)", n, [&] { return P::multiply_sort(f, g).size(); }},
            {"merge", "GF(p)", n, [&] { return P::multiply_merge(f, g).size(); }},
        });
    }
}

void sparse_algorithms() {
    using P = Polynomial<Fp>;
    std::mt19937_64 rng(3);
    for (std::size_t t = 25; t <= 1600; t *= 2) {
        P f = random_polynomial<P>(rng, 6, t, 40), g = random_polynomial<P>(rng, 6, t, 40);
        const long long terms = static_cast<long long>(P::multiply_heap(f, g).size());
        std::vector<Variant> vs{
            {"heap", "GF(p)", terms, [&] { return P::multiply_heap(f, g).size(); }},
            {"sort", "GF(p)", terms, [&] { return P::multiply_sort(f, g).size(); }},
        };
        if (t <= 400) vs.push_back({"merge", "GF(p)", terms, [&] { return P::multiply_merge(f, g).size(); }});
        measure_group("sparse", f.size(), std::move(vs));
    }
}

// heap v1 vs v2 for both monomial representations
void heap_versions(unsigned max_n) {
    using PD = Polynomial<Fp, GRevLex, DynMonomial>;
    using PS = Polynomial<Fp, GRevLex, StaticMonomial<4>>;
    for (unsigned n = 2; n <= max_n; ++n) {
        PD fd = fateman<PD>(n), gd = fd + PD::one();
        PS fs = fateman<PS>(n), gs = fs + PS::one();
        measure_group("heapver", fd.size(), {
            {"v1", "Dyn", n, [&] { return multiply_heap_v1(fd, gd).size(); }},
            {"v2", "Dyn", n, [&] { return PD::multiply_heap(fd, gd).size(); }},
            {"v1", "Static", n, [&] { return multiply_heap_v1(fs, gs).size(); }},
            {"v2", "Static", n, [&] { return PS::multiply_heap(fs, gs).size(); }},
        });
    }
}

void monomial_representation(unsigned max_n) {
    using PD = Polynomial<Fp, GRevLex, DynMonomial>;
    using PS = Polynomial<Fp, GRevLex, StaticMonomial<4>>;
    for (unsigned n = 2; n <= max_n; ++n) {
        PD fd = fateman<PD>(n), gd = fd + PD::one();
        PS fs = fateman<PS>(n), gs = fs + PS::one();
        measure_group("monomial", fd.size(), {
            {"DynMonomial", "GF(p)", n, [&] { return PD::multiply_heap(fd, gd).size(); }},
            {"StaticMonomial<4>", "GF(p)", n, [&] { return PS::multiply_heap(fs, gs).size(); }},
        });
    }
}

void coefficient_rings(unsigned max_n) {
    using PF = Polynomial<Fp, GRevLex, StaticMonomial<4>>;
    using PZ = Polynomial<Integer, GRevLex, StaticMonomial<4>>;
    using PQ = Polynomial<Rational, GRevLex, StaticMonomial<4>>;
    for (unsigned n = 2; n <= max_n; ++n) {
        PF ff = fateman<PF>(n), gf = ff + PF::one();
        PZ fz = fateman<PZ>(n), gz = fz + PZ::one();
        PQ fq = fateman<PQ>(n), gq = fq + PQ::one();
        measure_group("coeff", ff.size(), {
            {"heap", "GF(p)", n, [&] { return PF::multiply_heap(ff, gf).size(); }},
            {"heap", "Z", n, [&] { return PZ::multiply_heap(fz, gz).size(); }},
            {"heap", "Q", n, [&] { return PQ::multiply_heap(fq, gq).size(); }},
        });
    }
}

void orders(unsigned max_n) {
    using PL = Polynomial<Fp, Lex, StaticMonomial<4>>;
    using PG = Polynomial<Fp, GrLex, StaticMonomial<4>>;
    using PR = Polynomial<Fp, GRevLex, StaticMonomial<4>>;
    for (unsigned n = 2; n <= max_n; ++n) {
        PL fl = fateman<PL>(n), gl = fl + PL::one();
        PG fg = fateman<PG>(n), gg = fg + PG::one();
        PR fr = fateman<PR>(n), gr = fr + PR::one();
        measure_group("order", fl.size(), {
            {"lex", "GF(p)", n, [&] { return PL::multiply_heap(fl, gl).size(); }},
            {"grlex", "GF(p)", n, [&] { return PG::multiply_heap(fg, gg).size(); }},
            {"grevlex", "GF(p)", n, [&] { return PR::multiply_heap(fr, gr).size(); }},
        });
    }
}

// ---- multivariate division -------------------------------------------------------

// A random f divided by the same 4 random polynomials in the three orders.
// steps rows: param = number of reduction steps, time_ms = number of remainder terms.
void division() {
    using PL = Polynomial<Fp, Lex, StaticMonomial<4>>;
    using PG = Polynomial<Fp, GrLex, StaticMonomial<4>>;
    using PR = Polynomial<Fp, GRevLex, StaticMonomial<4>>;
    std::mt19937_64 rng(4);
    std::vector<PL> F;
    for (int k = 0; k < 4; ++k) F.push_back(random_polynomial<PL>(rng, 4, 6, 4));
    std::vector<PG> FG;
    std::vector<PR> FR;
    for (const auto& p : F) { FG.push_back(p.with_order<GrLex>()); FR.push_back(p.with_order<GRevLex>()); }
    for (std::size_t t = 50; t <= 3200; t *= 2) {
        PL f = random_polynomial<PL>(rng, 4, t, 16);
        PG fg = f.with_order<GrLex>();
        PR fr = f.with_order<GRevLex>();
        auto steps = [&](std::string_view name, auto& p, auto& G) {
            ReductionStats st;
            reduce(p, std::span(std::as_const(G)), &st);
            std::println("division,steps,{},{},{},{}", name, st.reduction_steps, p.size(), st.remainder_terms);
        };
        steps("lex", f, F);
        steps("grlex", fg, FG);
        steps("grevlex", fr, FR);
        measure_group("division", f.size(), {
            {"reduce", "lex", 4, [&] { return reduce(f, std::span(std::as_const(F))).size(); }},
            {"reduce", "grlex", 4, [&] { return reduce(fg, std::span(std::as_const(FG))).size(); }},
            {"reduce", "grevlex", 4, [&] { return reduce(fr, std::span(std::as_const(FR))).size(); }},
        });
    }
}

bool wanted(const std::vector<std::string>& args, std::string_view name) {
    return args.empty() || std::ranges::find(args, name) != args.end();
}

}  // namespace

int main(int argc, char** argv) {
    std::vector<std::string> args(argv + 1, argv + argc);
    std::println("experiment,variant,ring,param,size,time_ms");

    if (wanted(args, "umul")) {
        univariate<Fp>("GF(p)", 4096);
        univariate<Integer>("Z", 2048);
    }
    if (wanted(args, "uthreshold")) {
        threshold<Fp>("GF(p)", 1024);
        threshold<Integer>("Z", 512);
    }
    if (wanted(args, "fateman")) fateman_algorithms(12);
    if (wanted(args, "sparse")) sparse_algorithms();
    if (wanted(args, "heapver")) heap_versions(12);
    if (wanted(args, "monomial")) monomial_representation(14);
    if (wanted(args, "coeff")) coefficient_rings(12);
    if (wanted(args, "order")) orders(14);
    if (wanted(args, "division")) division();
    if (sink == 42) std::println("");  // never true in practice; prevents dead-code elimination
}
