// Benchmarks of the polynomial part of the library (experimental part of the
// coursework). Output: CSV lines
//     experiment,variant,ring,param,size,time_ms
// Usage: bench_poly [experiment ...]   (no arguments = all experiments)

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <print>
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

// Median of several runs; repeats until at least 3 runs and 0.3 s in total
// (at most 11 runs, a single run if it is longer than 2 s).
template<typename F>
double measure(F&& f) {
    std::vector<double> times;
    double total = 0;
    while (times.size() < 11 && (times.size() < 3 || total < 300.0)) {
        auto t0 = std::chrono::steady_clock::now();
        sink += f();
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        times.push_back(ms);
        total += ms;
        if (ms > 2000.0) break;
    }
    std::ranges::sort(times);
    return times[times.size() / 2];
}

void row(std::string_view exp, std::string_view variant, std::string_view ring, long long param, std::size_t size,
         double ms) {
    std::println("{},{},{},{},{},{:.4f}", exp, variant, ring, param, size, ms);
    std::fflush(stdout);
}

// ---- univariate multiplication ------------------------------------------------

template<typename R>
void univariate(std::string_view ring, std::size_t max_n) {
    std::mt19937_64 rng(1);
    RandomCoefficient<R> coeff{1000000};
    for (std::size_t n = 16; n <= max_n; n *= 2) {
        auto a = random_upoly<R>(rng, n - 1, coeff), b = random_upoly<R>(rng, n - 1, coeff);
        row("umul", "schoolbook", ring, 0, n, measure([&] { return mul_schoolbook(a.coeffs(), b.coeffs()).size(); }));
        for (std::size_t th : {16u, 32u, 64u})
            row("umul", "karatsuba", ring, static_cast<long long>(th), n,
                measure([&] { return mul_karatsuba(a.coeffs(), b.coeffs(), th).size(); }));
    }
}

template<typename R>
void threshold(std::string_view ring, std::size_t n) {
    std::mt19937_64 rng(2);
    RandomCoefficient<R> coeff{1000000};
    auto a = random_upoly<R>(rng, n - 1, coeff), b = random_upoly<R>(rng, n - 1, coeff);
    row("uthreshold", "schoolbook", ring, 0, n, measure([&] { return mul_schoolbook(a.coeffs(), b.coeffs()).size(); }));
    for (std::size_t th = 1; th <= 512; th *= 2)
        row("uthreshold", "karatsuba", ring, static_cast<long long>(th), n,
            measure([&] { return mul_karatsuba(a.coeffs(), b.coeffs(), th).size(); }));
}

// ---- multivariate multiplication -------------------------------------------------

// Fateman's benchmark: f = (1 + x + y + z + t)^n, compute f * (f + 1).
template<typename P>
P fateman(unsigned n) {
    P s = P::one();
    for (std::size_t i = 0; i < 4; ++i) s += P::variable(i);
    return pow(s, n);
}

template<typename P>
void fateman_algorithms(std::string_view ring, unsigned max_n, unsigned max_merge) {
    for (unsigned n = 2; n <= max_n; ++n) {
        P f = fateman<P>(n), g = f + P::one();
        row("fateman", "heap", ring, n, f.size(), measure([&] { return P::multiply_heap(f, g).size(); }));
        row("fateman", "sort", ring, n, f.size(), measure([&] { return P::multiply_sort(f, g).size(); }));
        if (n <= max_merge)
            row("fateman", "merge", ring, n, f.size(), measure([&] { return P::multiply_merge(f, g).size(); }));
    }
}

template<typename P>
void sparse_algorithms(std::string_view ring) {
    std::mt19937_64 rng(3);
    for (std::size_t t = 25; t <= 1600; t *= 2) {
        P f = random_polynomial<P>(rng, 6, t, 40), g = random_polynomial<P>(rng, 6, t, 40);
        std::size_t terms = P::multiply_heap(f, g).size();
        row("sparse", "heap", ring, static_cast<long long>(terms), f.size(), measure([&] { return P::multiply_heap(f, g).size(); }));
        row("sparse", "sort", ring, static_cast<long long>(terms), f.size(), measure([&] { return P::multiply_sort(f, g).size(); }));
        if (t <= 400)
            row("sparse", "merge", ring, static_cast<long long>(terms), f.size(),
                measure([&] { return P::multiply_merge(f, g).size(); }));
    }
}

template<typename P>
void fateman_one(std::string_view exp, std::string_view variant, std::string_view ring, unsigned lo, unsigned hi) {
    for (unsigned n = lo; n <= hi; ++n) {
        P f = fateman<P>(n), g = f + P::one();
        row(exp, variant, ring, n, f.size(), measure([&] { return P::multiply_heap(f, g).size(); }));
    }
}

// ---- multivariate division -------------------------------------------------------

// Remainder of a random f on division by s random polynomials, as a function
// of the size of f, for the three classical orders.
template<typename O>
void division(std::string_view order) {
    using P = Polynomial<Fp, O, StaticMonomial<4>>;
    std::mt19937_64 rng(4);
    std::vector<P> F;
    for (int k = 0; k < 4; ++k) F.push_back(random_polynomial<P>(rng, 4, 6, 4));
    for (std::size_t t = 50; t <= 3200; t *= 2) {
        P f = random_polynomial<P>(rng, 4, t, 16);
        ReductionStats st;
        reduce(f, std::span<const P>(F), &st);
        row("division", "steps", order, static_cast<long long>(st.reduction_steps), f.size(),
            static_cast<double>(st.remainder_terms));
        row("division", "reduce", order, static_cast<long long>(F.size()), f.size(),
            measure([&] { return reduce(f, std::span<const P>(F)).size(); }));
        row("division", "divide", order, static_cast<long long>(F.size()), f.size(),
            measure([&] { return divide(f, std::span<const P>(F)).remainder.size(); }));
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
    if (wanted(args, "fateman")) fateman_algorithms<Polynomial<Fp>>("GF(p)", 12, 12);
    if (wanted(args, "sparse")) sparse_algorithms<Polynomial<Fp>>("GF(p)");
    if (wanted(args, "monomial")) {
        fateman_one<Polynomial<Fp, GRevLex, DynMonomial>>("monomial", "DynMonomial", "GF(p)", 2, 14);
        fateman_one<Polynomial<Fp, GRevLex, StaticMonomial<4>>>("monomial", "StaticMonomial<4>", "GF(p)", 2, 14);
    }
    if (wanted(args, "coeff")) {
        fateman_one<Polynomial<Fp, GRevLex, StaticMonomial<4>>>("coeff", "heap", "GF(p)", 2, 12);
        fateman_one<Polynomial<Integer, GRevLex, StaticMonomial<4>>>("coeff", "heap", "Z", 2, 12);
        fateman_one<Polynomial<Rational, GRevLex, StaticMonomial<4>>>("coeff", "heap", "Q", 2, 12);
    }
    if (wanted(args, "order")) {
        fateman_one<Polynomial<Fp, Lex, StaticMonomial<4>>>("order", "lex", "GF(p)", 2, 14);
        fateman_one<Polynomial<Fp, GrLex, StaticMonomial<4>>>("order", "grlex", "GF(p)", 2, 14);
        fateman_one<Polynomial<Fp, GRevLex, StaticMonomial<4>>>("order", "grevlex", "GF(p)", 2, 14);
    }
    if (wanted(args, "division")) {
        division<Lex>("lex");
        division<GrLex>("grlex");
        division<GRevLex>("grevlex");
    }
    if (sink == 42) std::println("");  // never true in practice; prevents dead-code elimination
}
