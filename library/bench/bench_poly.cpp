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
#include <utility>
#include <vector>

#include "algebra/algebra.hpp"
#include "algebra/poly/random.hpp"

using namespace algebra;

namespace bench {

// Z_n without the delayed-reduction Accumulator specialization: every product
// is reduced immediately (the baseline for the accumulator experiment).
template<std::uint64_t N>
class PlainZmod {
public:
    using algebra_category = integral_domain_tag;
    static constexpr std::uint64_t characteristic = N;
    static constexpr std::uint64_t modulus = N;

    PlainZmod() = default;
    PlainZmod(long long v) : x_(v) {}
    static PlainZmod zero() { return PlainZmod(); }
    static PlainZmod one() { return PlainZmod(1); }
    static PlainZmod from_raw(std::uint64_t v) { PlainZmod r; r.x_ = Zmod<N>::from_raw(v); return r; }
    bool is_zero() const { return x_.is_zero(); }
    std::uint64_t value() const { return x_.value(); }

    PlainZmod operator-() const { PlainZmod r; r.x_ = -x_; return r; }
    PlainZmod& operator+=(const PlainZmod& o) { x_ += o.x_; return *this; }
    PlainZmod& operator-=(const PlainZmod& o) { x_ -= o.x_; return *this; }
    PlainZmod& operator*=(const PlainZmod& o) { x_ *= o.x_; return *this; }
    friend PlainZmod operator+(PlainZmod a, const PlainZmod& b) { return a += b; }
    friend PlainZmod operator-(PlainZmod a, const PlainZmod& b) { return a -= b; }
    friend PlainZmod operator*(PlainZmod a, const PlainZmod& b) { return a *= b; }
    bool operator==(const PlainZmod&) const = default;
    std::string to_string() const { return x_.to_string(); }

private:
    Zmod<N> x_;
};

}  // namespace bench

namespace {

using Fp = GFp<1000003>;
using PFp = bench::PlainZmod<1000003>;
using Packed = PackedMonomial<4, GRevLex, 12>;     // one word: 5 fields of 12 bits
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

void univariate_gfp() {
    std::mt19937_64 rng(1);
    for (std::size_t n = 16; n <= 65536; n *= 2) {
        auto a = random_upoly<Fp>(rng, n - 1), b = random_upoly<Fp>(rng, n - 1);
        std::vector<Variant> vs;
        if (n <= 8192)
            vs.push_back({"schoolbook", "GF(p)", 0, [&] { return mul_schoolbook(a.coeffs(), b.coeffs()).size(); }});
        vs.push_back({"karatsuba", "GF(p)", long(default_karatsuba_threshold),
                      [&] { return mul_karatsuba(a.coeffs(), b.coeffs(), default_karatsuba_threshold).size(); }});
        vs.push_back({"ntt", "GF(p)", 0, [&] { return mul_ntt(a.coeffs(), b.coeffs()).size(); }});
        measure_group("umul", n, std::move(vs));
    }
}

void univariate_z() {
    std::mt19937_64 rng(1);
    RandomCoefficient<Integer> coeff{1000000};
    for (std::size_t n = 16; n <= 4096; n *= 2) {
        auto a = random_upoly<Integer>(rng, n - 1, coeff), b = random_upoly<Integer>(rng, n - 1, coeff);
        std::vector<BigInt> ba, bb;
        for (const auto& c : a.coeffs()) ba.push_back(c.to_big());
        for (const auto& c : b.coeffs()) bb.push_back(c.to_big());
        measure_group("umul", n, {
            {"schoolbook", "Z", 0, [&] { return mul_schoolbook(a.coeffs(), b.coeffs()).size(); }},
            {"karatsuba", "Z", long(default_karatsuba_threshold),
             [&] { return mul_karatsuba(a.coeffs(), b.coeffs(), default_karatsuba_threshold).size(); }},
            {"karatsuba", "BigInt", long(default_karatsuba_threshold),
             [&] { return mul_karatsuba(ba, bb, default_karatsuba_threshold).size(); }},
        });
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

void ntt_threshold() {
    std::mt19937_64 rng(6);
    constexpr std::size_t th = default_karatsuba_threshold;
    for (std::size_t n : {64u, 96u, 128u, 192u, 256u, 384u, 512u, 768u, 1024u, 1536u, 2048u}) {
        auto a = random_upoly<Fp>(rng, n - 1), b = random_upoly<Fp>(rng, n - 1);
        measure_group("nttthreshold", n, {
            {"karatsuba", "GF(p)", th, [&] { return mul_karatsuba(a.coeffs(), b.coeffs(), th).size(); }},
            {"ntt", "GF(p)", 0, [&] { return mul_ntt(a.coeffs(), b.coeffs()).size(); }},
        });
    }
}

// ---- delayed reduction ---------------------------------------------------------

template<typename P>
P fateman(unsigned n) {
    P s = P::one();
    for (std::size_t i = 0; i < 4; ++i) s += P::variable(i);
    return pow(s, n);
}

void accumulator_effect() {
    std::mt19937_64 rng(7);
    for (std::size_t n : {256u, 1024u, 4096u}) {
        auto a = random_upoly<Fp>(rng, n - 1), b = random_upoly<Fp>(rng, n - 1);
        std::vector<PFp> pa, pb;
        for (const auto& c : a.coeffs()) pa.push_back(PFp::from_raw(c.value()));
        for (const auto& c : b.coeffs()) pb.push_back(PFp::from_raw(c.value()));
        measure_group("accum", n, {
            {"delayed", "schoolbook", 0, [&] { return mul_schoolbook(a.coeffs(), b.coeffs()).size(); }},
            {"immediate", "schoolbook", 0, [&] { return mul_schoolbook(pa, pb).size(); }},
        });
    }
    using PF = Polynomial<Fp, GRevLex, Packed>;
    using PP = Polynomial<PFp, GRevLex, Packed>;
    for (unsigned n : {8u, 12u, 16u}) {
        PF f = fateman<PF>(n), g = f + PF::one();
        PP fp = fateman<PP>(n), gp = fp + PP::one();
        measure_group("accum", f.size(), {
            {"delayed", "chained", n, [&] { return PF::multiply_chained(f, g).size(); }},
            {"immediate", "chained", n, [&] { return PP::multiply_chained(fp, gp).size(); }},
            {"delayed", "array", n, [&] { return PF::multiply_array(f, g, 1u << 22)->size(); }},
            {"immediate", "array", n, [&] { return PP::multiply_array(fp, gp, 1u << 22)->size(); }},
        });
    }
}

// ---- multivariate multiplication -------------------------------------------------

// The first version of the heap algorithm: std::priority_queue (top() must be
// copied), all n streams inserted at once, immediate reduction.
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

void fateman_algorithms() {
    using P = Polynomial<Fp>;
    for (unsigned n = 2; n <= 12; ++n) {
        P f = fateman<P>(n), g = f + P::one();
        measure_group("fateman", f.size(), {
            {"merge", "GF(p)", n, [&] { return P::multiply_merge(f, g).size(); }},
            {"sort", "GF(p)", n, [&] { return P::multiply_sort(f, g).size(); }},
            {"heap", "GF(p)", n, [&] { return P::multiply_heap(f, g).size(); }},
            {"chained", "GF(p)", n, [&] { return P::multiply_chained(f, g).size(); }},
            {"array", "GF(p)", n, [&] { return P::multiply_array(f, g, 1u << 22)->size(); }},
            {"chunked", "GF(p)", n, [&] { return P::multiply_array_chunked(f, g, std::size_t(1) << 30)->size(); }},
        });
    }
}

void sparse_algorithms() {
    using P = Polynomial<Fp>;
    std::mt19937_64 rng(3);
    for (std::size_t t = 25; t <= 1600; t *= 2) {
        P f = random_polynomial<P>(rng, 6, t, 40), g = random_polynomial<P>(rng, 6, t, 40);
        const long long terms = static_cast<long long>((f * g).size());
        std::vector<Variant> vs{
            {"sort", "GF(p)", terms, [&] { return P::multiply_sort(f, g).size(); }},
            {"heap", "GF(p)", terms, [&] { return P::multiply_heap(f, g).size(); }},
            {"chained", "GF(p)", terms, [&] { return P::multiply_chained(f, g).size(); }},
        };
        if (t <= 400) vs.push_back({"merge", "GF(p)", terms, [&] { return P::multiply_merge(f, g).size(); }});
        measure_group("sparse", f.size(), std::move(vs));
    }
}

void heap_versions() {
    using PD = Polynomial<Fp, GRevLex, DynMonomial>;
    using PS = Polynomial<Fp, GRevLex, StaticMonomial<4>>;
    for (unsigned n = 2; n <= 12; ++n) {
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

void monomial_representation() {
    using PD = Polynomial<Fp, GRevLex, DynMonomial>;
    using PS = Polynomial<Fp, GRevLex, StaticMonomial<4>>;
    using P16 = Polynomial<Fp, GRevLex, PackedMonomial<4, GRevLex, 16>>;
    using P12 = Polynomial<Fp, GRevLex, Packed>;
    for (unsigned n = 4; n <= 16; n += 2) {
        PD fd = fateman<PD>(n), gd = fd + PD::one();
        PS fs = fateman<PS>(n), gs = fs + PS::one();
        P16 f16 = fateman<P16>(n), g16 = f16 + P16::one();
        P12 f12 = fateman<P12>(n), g12 = f12 + P12::one();
        measure_group("monomial", fd.size(), {
            {"DynMonomial", "GF(p)", n, [&] { return PD::multiply_chained(fd, gd).size(); }},
            {"StaticMonomial<4>", "GF(p)", n, [&] { return PS::multiply_chained(fs, gs).size(); }},
            {"Packed16", "GF(p)", n, [&] { return P16::multiply_chained(f16, g16).size(); }},
            {"Packed12", "GF(p)", n, [&] { return P12::multiply_chained(f12, g12).size(); }},
        });
    }
}

void coefficient_rings() {
    using PF = Polynomial<Fp, GRevLex, Packed>;
    using PZ = Polynomial<Integer, GRevLex, Packed>;
    using PB = Polynomial<BigInt, GRevLex, Packed>;
    using PQ = Polynomial<Rational, GRevLex, Packed>;
    using PBQ = Polynomial<BigRational, GRevLex, Packed>;
    for (unsigned n = 4; n <= 12; n += 2) {
        PF ff = fateman<PF>(n), gf = ff + PF::one();
        PZ fz = fateman<PZ>(n), gz = fz + PZ::one();
        PB fb = fateman<PB>(n), gb = fb + PB::one();
        PQ fq = fateman<PQ>(n), gq = fq + PQ::one();
        PBQ fbq = fateman<PBQ>(n), gbq = fbq + PBQ::one();
        measure_group("coeff", ff.size(), {
            {"chained", "GF(p)", n, [&] { return PF::multiply_chained(ff, gf).size(); }},
            {"chained", "Integer", n, [&] { return PZ::multiply_chained(fz, gz).size(); }},
            {"chained", "BigInt", n, [&] { return PB::multiply_chained(fb, gb).size(); }},
            {"chained", "Rational", n, [&] { return PQ::multiply_chained(fq, gq).size(); }},
            {"chained", "BigRational", n, [&] { return PBQ::multiply_chained(fbq, gbq).size(); }},
        });
    }
}

void orders() {
    using PL = Polynomial<Fp, Lex, PackedMonomial<4, Lex, 12>>;
    using PG = Polynomial<Fp, GrLex, PackedMonomial<4, GrLex, 12>>;
    using PR = Polynomial<Fp, GRevLex, PackedMonomial<4, GRevLex, 12>>;
    for (unsigned n = 4; n <= 16; n += 2) {
        PL fl = fateman<PL>(n), gl = fl + PL::one();
        PG fg = fateman<PG>(n), gg = fg + PG::one();
        PR fr = fateman<PR>(n), gr = fr + PR::one();
        measure_group("order", fl.size(), {
            {"lex", "GF(p)", n, [&] { return PL::multiply_chained(fl, gl).size(); }},
            {"grlex", "GF(p)", n, [&] { return PG::multiply_chained(fg, gg).size(); }},
            {"grevlex", "GF(p)", n, [&] { return PR::multiply_chained(fr, gr).size(); }},
        });
    }
}

// Old default (Johnson heap, DynMonomial, immediate reduction, Boost numbers)
// against the new default operator* with packed monomials, and the new default
// with DynMonomial (what one gets without choosing a monomial type).
void before_after(unsigned max_n) {
    using OldF = Polynomial<PFp, GRevLex, DynMonomial>;
    using NewF = Polynomial<Fp, GRevLex, Packed>;
    using NewFD = Polynomial<Fp, GRevLex, DynMonomial>;
    using OldZ = Polynomial<BigInt, GRevLex, DynMonomial>;
    using NewZ = Polynomial<Integer, GRevLex, Packed>;
    for (unsigned n = 4; n <= max_n; n += 2) {
        OldF fo = fateman<OldF>(n), go = fo + OldF::one();
        NewF fn = fateman<NewF>(n), gn = fn + NewF::one();
        NewFD fd = fateman<NewFD>(n), gd = fd + NewFD::one();
        OldZ zo = fateman<OldZ>(n), zgo = zo + OldZ::one();
        NewZ zn = fateman<NewZ>(n), zgn = zn + NewZ::one();
        std::vector<Variant> vs{
            {"new", "GF(p)", n, [&] { return (fn * gn).size(); }},
            {"new-dyn", "GF(p)", n, [&] { return (fd * gd).size(); }},
            {"new", "Z", n, [&] { return (zn * zgn).size(); }},
        };
        if (n <= 12) {
            vs.push_back({"old", "GF(p)", n, [&] { return multiply_heap_v1(fo, go).size(); }});
            vs.push_back({"old", "Z", n, [&] { return multiply_heap_v1(zo, zgo).size(); }});
        }
        measure_group("beforeafter", fn.size(), std::move(vs));
    }
}

void sparse_best() {
    using P = Polynomial<Fp, GRevLex, PackedMonomial<6, GRevLex, 8>>;  // 7 fields of 8 bits: one word
    std::mt19937_64 rng(3);
    for (std::size_t t = 25; t <= 1600; t *= 2) {
        P f = random_polynomial<P>(rng, 6, t, 40), g = random_polynomial<P>(rng, 6, t, 40);
        const long long terms = static_cast<long long>((f * g).size());
        measure_group("sparsebest", f.size(), {
            {"default", "GF(p)", terms, [&] { return (f * g).size(); }},
            {"sort", "GF(p)", terms, [&] { return P::multiply_sort(f, g).size(); }},
        });
    }
}

// Box array (one mixed-radix array, final sort) against the chunked array
// (chunks by degree, odometer output, per-degree cell width) on Fateman's
// test in the three orders, over GF(p) and Z.
void chunked_array(unsigned max_n) {
    using PF = Polynomial<Fp, GRevLex, Packed>;
    using PZ = Polynomial<Integer, GRevLex, Packed>;
    using PFG = Polynomial<Fp, GrLex, PackedMonomial<4, GrLex, 12>>;
    using PFL = Polynomial<Fp, Lex, PackedMonomial<4, Lex, 12>>;
    constexpr std::size_t big = std::size_t(1) << 30;
    for (unsigned n = 8; n <= max_n; n += 4) {
        PF f = fateman<PF>(n), g = f + PF::one();
        PZ fz = fateman<PZ>(n), gz = fz + PZ::one();
        PFG fg = fateman<PFG>(n), gg = fg + PFG::one();
        PFL fl = fateman<PFL>(n), gl = fl + PFL::one();
        measure_group("chunked", f.size(), {
            {"box", "GF(p)", n, [&] { return PF::multiply_array(f, g, big)->size(); }},
            {"chunked", "GF(p)", n, [&] { return PF::multiply_array_chunked(f, g, big)->size(); }},
            {"box", "Z", n, [&] { return PZ::multiply_array(fz, gz, big)->size(); }},
            {"chunked", "Z", n, [&] { return PZ::multiply_array_chunked(fz, gz, big)->size(); }},
            {"chunked-grlex", "GF(p)", n, [&] { return PFG::multiply_array_chunked(fg, gg, big)->size(); }},
            {"chunked-lex", "GF(p)", n, [&] { return PFL::multiply_array_chunked(fl, gl, big)->size(); }},
        });
    }
}

// Array against chained heap as a function of cells / (n m): random
// polynomials in 4 variables with exponents of total degree <= 12 (array of
// 25^4 cells) and a growing number of terms.
void density() {
    using P = Polynomial<Fp, GRevLex, Packed>;
    std::mt19937_64 rng(9);
    for (std::size_t t : {20u, 30u, 40u, 60u, 80u, 160u, 320u, 640u, 1280u}) {
        P f = random_polynomial<P>(rng, 4, t, 12), g = random_polynomial<P>(rng, 4, t, 12);
        std::size_t cells = 1;
        for (std::size_t i = 0; i < 4; ++i) cells *= std::size_t(f.degree(i)) + g.degree(i) + 1;
        const long long ratio_x100 = static_cast<long long>(100.0 * double(cells) / double(f.size() * g.size()));
        // work of the chunked array (array size + visited cells): the least
        // max_cost it accepts, found by bisection
        std::size_t lo = 0, hi = std::size_t(1) << 30;
        while (hi - lo > 1) {
            const std::size_t mid = lo + (hi - lo) / 2;
            (P::multiply_array_chunked(f, g, mid) ? hi : lo) = mid;
        }
        std::println("density,cost,GF(p),{},{},{:.4f}", ratio_x100, f.size(), double(hi) / double(f.size() * g.size()));
        measure_group("density", f.size(), {
            {"array", "GF(p)", ratio_x100, [&] { return P::multiply_array(f, g, std::size_t(1) << 30)->size(); }},
            {"chunked", "GF(p)", ratio_x100, [&] { return P::multiply_array_chunked(f, g, std::size_t(1) << 30)->size(); }},
            {"chained", "GF(p)", ratio_x100, [&] { return P::multiply_chained(f, g).size(); }},
        });
    }
}

// ---- multivariate division -------------------------------------------------------

// A random f divided by the same 4 random polynomials in the three orders,
// with the dividend in a geobucket or in one sorted array.
// steps rows: param = number of reduction steps, time_ms = number of remainder terms.
void division() {
    using PL = Polynomial<Fp, Lex, PackedMonomial<4, Lex, 12>>;
    using PG = Polynomial<Fp, GrLex, PackedMonomial<4, GrLex, 12>>;
    using PR = Polynomial<Fp, GRevLex, PackedMonomial<4, GRevLex, 12>>;
    using PD = Polynomial<Fp, Lex, DynMonomial>;
    std::mt19937_64 rng(4);
    std::vector<PD> F0;
    for (int k = 0; k < 4; ++k) F0.push_back(random_polynomial<PD>(rng, 4, 6, 4));
    auto conv = [&]<typename P>(const PD& p) {
        return p.template with_order<typename P::order_type>().template with_monomial<typename P::monomial_type>();
    };
    std::vector<PL> FL;
    std::vector<PG> FG;
    std::vector<PR> FR;
    for (const auto& p : F0) {
        FL.push_back(conv.operator()<PL>(p));
        FG.push_back(conv.operator()<PG>(p));
        FR.push_back(conv.operator()<PR>(p));
    }
    for (std::size_t t = 50; t <= 12800; t *= 2) {
        PD f0 = random_polynomial<PD>(rng, 4, t, 20);
        PL fl = conv.operator()<PL>(f0);
        PG fg = conv.operator()<PG>(f0);
        PR fr = conv.operator()<PR>(f0);
        auto steps = [&](std::string_view name, auto& p, auto& G) {
            ReductionStats st;
            reduce(p, std::span(std::as_const(G)), &st);
            std::println("division,steps,{},{},{},{}", name, st.reduction_steps, p.size(), st.remainder_terms);
        };
        steps("lex", fl, FL);
        steps("grlex", fg, FG);
        steps("grevlex", fr, FR);
        measure_group("division", fl.size(), {
            {"geobucket", "lex", 4, [&] { return reduce(fl, std::span(std::as_const(FL))).size(); }},
            {"merging", "lex", 4, [&] { return reduce_merging(fl, std::span(std::as_const(FL))).size(); }},
            {"geobucket", "grlex", 4, [&] { return reduce(fg, std::span(std::as_const(FG))).size(); }},
            {"merging", "grlex", 4, [&] { return reduce_merging(fg, std::span(std::as_const(FG))).size(); }},
            {"geobucket", "grevlex", 4, [&] { return reduce(fr, std::span(std::as_const(FR))).size(); }},
            {"merging", "grevlex", 4, [&] { return reduce_merging(fr, std::span(std::as_const(FR))).size(); }},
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
        univariate_gfp();
        univariate_z();
    }
    if (wanted(args, "uthreshold")) {
        threshold<Fp>("GF(p)", 1024);
        threshold<Integer>("Z", 512);
    }
    if (wanted(args, "nttthreshold")) ntt_threshold();
    if (wanted(args, "accum")) accumulator_effect();
    if (wanted(args, "fateman")) fateman_algorithms();
    if (wanted(args, "sparse")) sparse_algorithms();
    if (wanted(args, "heapver")) heap_versions();
    if (wanted(args, "monomial")) monomial_representation();
    if (wanted(args, "coeff")) coefficient_rings();
    if (wanted(args, "order")) orders();
    if (wanted(args, "beforeafter")) before_after(20);
    if (wanted(args, "sparsebest")) sparse_best();
    if (wanted(args, "density")) density();
    if (wanted(args, "chunked")) chunked_array(20);
    if (wanted(args, "division")) division();
    if (sink == 42) std::println("");  // never true in practice; prevents dead-code elimination
}
