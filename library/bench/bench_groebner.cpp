// Benchmarks of the Groebner basis algorithms (experimental part of the
// diploma). Output: CSV lines
//   experiment,variant,system,field,time_ms,pairs_reduced,zero_reductions,
//   pairs_created,pairs_removed,basis,extra
// (extra: F4 - rows of all matrices / max columns; modular - primes used).
// Usage: bench_groebner [experiment ...]   (no arguments = all experiments)
//
// Methodology as in bench_poly: the variants of one system are measured
// interleaved (A, B, C, A, B, C, ...), the median of the rounds is reported;
// at least 3 rounds unless a run takes longer than 2 s; a variant whose run
// took longer than the budget is not run on the larger systems of the family.
// The reduced bases computed by F4 are written to bench/results/bases for the
// comparison with SymPy (reference_groebner.py).

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <print>
#include <random>
#include <string>
#include <vector>

#include "algebra/algebra.hpp"

using namespace algebra;

namespace {

struct Outcome {
    std::size_t basis = 0;
    GroebnerStats st;
    std::size_t extra1 = 0, extra2 = 0;
};

struct Variant {
    std::string name;
    std::function<Outcome()> run;
};

// per experiment/family/variant: times on the previous two systems of the family
std::map<std::string, std::pair<double, double>> last_time;
// A variant is not run on the next (larger) system of the family if its
// predicted time - the last time multiplied by the last observed growth
// (at least 10x) - exceeds the budget.
constexpr double budget_ms = 60000.0;

void measure(const std::string& exp, const std::string& system, const std::string& field, std::vector<Variant> vs) {
    std::vector<std::vector<double>> times(vs.size());
    std::vector<Outcome> outcomes(vs.size());
    std::vector<bool> active(vs.size());
    const std::string family = system.substr(0, system.find('-'));
    for (std::size_t v = 0; v < vs.size(); ++v) {
        const auto it = last_time.find(exp + "/" + family + "/" + vs[v].name);
        if (it == last_time.end()) {
            active[v] = true;
            continue;
        }
        const auto [prev, last] = it->second;
        const double growth = prev > 0 ? std::max(10.0, last / prev) : 10.0;
        active[v] = last * growth < budget_ms;
    }
    for (int round = 0; round < 5; ++round) {
        bool any = false;
        for (std::size_t v = 0; v < vs.size(); ++v) {
            if (!active[v]) continue;
            any = true;
            const auto t0 = std::chrono::steady_clock::now();
            outcomes[v] = vs[v].run();
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            times[v].push_back(ms);
            if (ms > 2000.0) active[v] = false;
        }
        if (!any || round + 1 >= 3) break;
    }
    for (std::size_t v = 0; v < vs.size(); ++v) {
        if (times[v].empty()) continue;
        auto t = times[v];
        std::ranges::sort(t);
        const double med = t[t.size() / 2];
        auto& lt = last_time[exp + "/" + family + "/" + vs[v].name];
        lt = std::make_pair(lt.second, med);
        const auto& o = outcomes[v];
        std::println("{},{},{},{},{:.3f},{},{},{},{},{},{}/{}", exp, vs[v].name, system, field, med, o.st.pairs_reduced,
                     o.st.zero_reductions, o.st.pairs_created, o.st.pairs_removed, o.basis, o.extra1, o.extra2);
    }
    std::fflush(stdout);
}

template<typename Update, typename Strategy, typename P>
Variant buch(std::string name, const std::vector<P>& F) {
    return {std::move(name), [&F] {
                Outcome o;
                o.basis = buchberger<Update, Strategy>(F, &o.st).size();
                return o;
            }};
}

template<typename P>
Variant f4v(const std::vector<P>& F) {
    return {"f4", [&F] {
                Outcome o;
                F4Stats fs;
                o.basis = f4(F, &fs).size();
                o.st = fs;
                o.extra1 = fs.rows;
                o.extra2 = fs.max_columns;
                return o;
            }};
}

template<typename P>
Variant classic(const std::vector<P>& F) {
    return {"classic", [&F] {
                Outcome o;
                o.basis = buchberger_classic(F, &o.st).size();
                return o;
            }};
}

template<typename P>
void write_basis(const std::string& name, const std::vector<P>& G, std::size_t nvars) {
    std::filesystem::create_directories("bench/results/bases");
    std::vector<std::string> names;
    for (std::size_t i = 0; i < nvars; ++i) names.push_back("x" + std::to_string(i));
    std::ofstream out("bench/results/bases/" + name + ".txt");
    for (const auto& g : G) out << g.to_string(names) << "\n";
}

using Fp = GFp<32003>;
using PF = Polynomial<Fp, GRevLex>;

struct System {
    std::string name;
    std::size_t nvars;
    std::function<std::vector<PF>()> gen;
};

std::vector<System> families() {
    std::vector<System> s;
    for (std::size_t n = 4; n <= 9; ++n) s.push_back({"katsura-" + std::to_string(n), n + 1, [n] { return katsura<PF>(n); }});
    for (std::size_t n = 5; n <= 7; ++n) s.push_back({"cyclic-" + std::to_string(n), n, [n] { return cyclic<PF>(n); }});
    return s;
}

// all variants of the improved algorithm and F4 over GF(32003), grevlex
void algorithms() {
    for (const auto& sys : families()) {
        const auto F = sys.gen();
        measure("gbalg", sys.name, "GF(32003)", {
            buch<UpdateAll, NormalStrategy>("all-normal", F),
            buch<UpdateBuchbergerCriteria, NormalStrategy>("crit-normal", F),
            buch<UpdateGebauerMoller, NormalStrategy>("gm-normal", F),
            buch<UpdateGebauerMoller, SugarStrategy>("gm-sugar", F),
            buch<UpdateEx, NormalStrategy>("ex-normal", F),
            buch<UpdateEx, SugarStrategy>("ex-sugar", F),
            f4v(F),
        });
        write_basis(sys.name + "_gf", f4(F), sys.nvars);
    }
}

// the classic algorithm only on small systems
void classic_small() {
    std::vector<std::pair<std::string, std::vector<PF>>> sys;
    sys.push_back({"katsura-2", katsura<PF>(2)});
    sys.push_back({"cyclic-3", cyclic<PF>(3)});
    sys.push_back({"cyclic-4", cyclic<PF>(4)});
    {
        PolynomialRing<Fp, GRevLex> R{"x", "y"};
        sys.push_back({"cox-2.7", R({"x^3 - 2*x*y", "x^2*y - 2*y^2 + x"})});
    }
    for (const auto& [name, F] : sys)
        measure("gbclassic", name, "GF(32003)", {
            classic(F),
            buch<UpdateAll, NormalStrategy>("all-normal", F),
            buch<UpdateGebauerMoller, NormalStrategy>("gm-normal", F),
            f4v(F),
        });
}

// the structure of the F4 matrices (one run per system, the statistics only):
// extra = matrices/rows/reducer rows/columns/max rows/max columns/nonzeros/new polynomials
void f4_structure() {
    for (const auto& sys : families()) {
        const auto F = sys.gen();
        F4Stats fs;
        const std::size_t basis = f4(F, &fs).size();
        std::println("gbf4,f4,{},GF(32003),nan,{},{},{},{},{},{}/{}/{}/{}/{}/{}/{}/{}", sys.name, fs.pairs_reduced,
                     fs.zero_reductions, fs.pairs_created, fs.pairs_removed, basis, fs.matrices, fs.rows,
                     fs.reducer_rows, fs.columns, fs.max_rows, fs.max_columns, fs.nonzeros, fs.new_polynomials);
    }
    std::fflush(stdout);
}

// Agievich's experiment: UpdateEx against Gebauer-Moller on random systems
// over GF(2) with the field equations, and on random dense systems over GF(32003)
void agievich() {
    using P2 = Polynomial<GFp<2>, GRevLex>;
    for (std::size_t n = 6; n <= 14; ++n)
        for (std::uint64_t seed = 1; seed <= 30; ++seed) {
            std::mt19937_64 rng(1000 * n + seed);
            const auto F = random_quadratic_system<P2>(rng, n, n, 0.5, 1, true);
            measure("agievich", "gf2-n" + std::to_string(n) + "-s" + std::to_string(seed), "GF(2)", {
                buch<UpdateGebauerMoller, NormalStrategy>("gm-normal", F),
                buch<UpdateEx, NormalStrategy>("ex-normal", F),
                buch<UpdateGebauerMoller, SugarStrategy>("gm-sugar", F),
                buch<UpdateEx, SugarStrategy>("ex-sugar", F),
            });
        }
    for (std::size_t n = 3; n <= 7; ++n)
        for (std::uint64_t seed = 1; seed <= 10; ++seed) {
            std::mt19937_64 rng(7000 * n + seed);
            const auto F = random_quadratic_system<PF>(rng, n, n + 1, 0.6, 32002, false);
            measure("agievich", "gfp-n" + std::to_string(n) + "-s" + std::to_string(seed), "GF(32003)", {
                buch<UpdateGebauerMoller, NormalStrategy>("gm-normal", F),
                buch<UpdateEx, NormalStrategy>("ex-normal", F),
                buch<UpdateGebauerMoller, SugarStrategy>("gm-sugar", F),
                buch<UpdateEx, SugarStrategy>("ex-sugar", F),
            });
        }
}

// lex against grevlex
void orders() {
    // In lex the strategies that order the pairs by degree (sugar, the degree
    // selection of F4) do not finish within minutes already on Katsura-4 and
    // cyclic-5 (a single run cannot be interrupted), so they are measured on
    // the smallest systems only; the normal strategy runs on all of them.
    using PL = Polynomial<Fp, Lex>;
    auto variants = [](const std::vector<PL>& FL, const std::vector<PF>& FR, bool small, bool zero_dim) {
        std::vector<Variant> vs{buch<UpdateGebauerMoller, NormalStrategy>("lex-gm-normal", FL)};
        if (small) {
            vs.push_back(buch<UpdateGebauerMoller, SugarStrategy>("lex-gm-sugar", FL));
            vs.push_back(f4v(FL));
        }
        vs.push_back(buch<UpdateGebauerMoller, NormalStrategy>("grevlex-gm-normal", FR));
        vs.push_back(buch<UpdateGebauerMoller, SugarStrategy>("grevlex-gm-sugar", FR));
        vs.push_back({"grevlex-f4", [&FR] { Outcome o; F4Stats fs; o.basis = f4(FR, &fs).size(); o.st = fs; return o; }});
        // the lex basis through the change of ordering (zero-dimensional only)
        if (zero_dim)
            vs.push_back({"grevlex-f4-fglm", [&FR] { Outcome o; o.basis = fglm<Lex>(f4(FR)).size(); return o; }});
        return vs;
    };
    for (std::size_t n = 3; n <= 6; ++n) {
        const auto FL = katsura<PL>(n);
        const auto FR = katsura<PF>(n);
        measure("gborder", "katsura-" + std::to_string(n), "GF(32003)", variants(FL, FR, n == 3, true));
    }
    for (std::size_t n = 4; n <= 6; ++n) {
        const auto FL = cyclic<PL>(n);
        const auto FR = cyclic<PF>(n);
        measure("gborder", "cyclic-" + std::to_string(n), "GF(32003)", variants(FL, FR, n == 4, n != 4));
    }
}

// over Q: the exact algorithms against the multi-modular one. The monomials
// are packed (one machine word), as everywhere the library competes with
// FLINT, whose monomials are packed as well.
template<typename PQ>
void rationals_for(const std::vector<std::pair<std::string, std::vector<PQ>>>& sys) {
    for (const auto& [name, F] : sys) {
        std::vector<Variant> vs{
            buch<UpdateGebauerMoller, SugarStrategy>("gm-sugar", F),
            {"gm-sugar-int", [&F] { Outcome o; GroebnerStats st; o.basis = buchberger_integer(F, &st).size(); o.st = st; return o; }},
            {"modular", [&F] { Outcome o; ModularStats ms; o.basis = groebner_modular(F, &ms).size(); o.extra1 = ms.primes; o.extra2 = ms.unlucky_primes; return o; }},
            {"modular-noverify", [&F] { Outcome o; ModularStats ms; o.basis = groebner_modular(F, &ms, false).size(); o.extra1 = ms.primes; return o; }},
            {"modular-1t", [&F] { Outcome o; ModularStats ms; o.basis = groebner_modular(F, &ms, false, 1).size(); o.extra1 = ms.primes; return o; }},
        };
        // F4 directly over Q suffers from the coefficient growth: small systems only
        if (name == "katsura-3" || name == "katsura-4" || name == "katsura-5" || name == "cyclic-5")
            vs.push_back({"f4", [&F] { Outcome o; F4Stats fs; o.basis = f4(F, &fs).size(); o.st = fs; return o; }});
        measure("gbq", name, "Q", std::move(vs));
        const std::size_t nv = name.starts_with("katsura") ? std::stoul(name.substr(8)) + 1 : std::stoul(name.substr(7));
        write_basis(name + "_q", groebner_modular(F), nv);
    }
}

void rationals() {
    using PK = Polynomial<Rational, GRevLex, PackedMonomial<8, GRevLex, 7>>;
    using PC = Polynomial<Rational, GRevLex, PackedMonomial<7, GRevLex, 8>>;
    std::vector<std::pair<std::string, std::vector<PK>>> ks;
    for (std::size_t n = 3; n <= 7; ++n) ks.push_back({"katsura-" + std::to_string(n), katsura<PK>(n)});
    std::vector<std::pair<std::string, std::vector<PC>>> cs;
    for (std::size_t n = 5; n <= 7; ++n) cs.push_back({"cyclic-" + std::to_string(n), cyclic<PC>(n)});
    rationals_for(ks);
    rationals_for(cs);
}

// the sugar strategy with and without raising the sugar on the reduction steps
void sugar() {
    std::vector<std::pair<std::string, std::vector<PF>>> sys;
    for (std::size_t n = 4; n <= 8; ++n) sys.push_back({"katsura-" + std::to_string(n), katsura<PF>(n)});
    for (std::size_t n = 5; n <= 7; ++n) sys.push_back({"cyclic-" + std::to_string(n), cyclic<PF>(n)});
    for (const auto& [name, F] : sys)
        measure("gbsugar", name, "GF(32003)", {
            buch<UpdateGebauerMoller, NormalStrategy>("gm-normal", F),
            buch<UpdateGebauerMoller, SugarStrategy>("gm-sugar", F),
            buch<UpdateGebauerMoller, SugarInheritedStrategy>("gm-sugar-inherited", F),
        });
    // in lex the degree may grow during the reduction (the smallest systems only, see orders())
    using PL = Polynomial<Fp, Lex>;
    std::vector<std::pair<std::string, std::vector<PL>>> lex{{"lex-katsura-3", katsura<PL>(3)},
                                                             {"lex-cyclic-4", cyclic<PL>(4)}};
    for (const auto& [name, F] : lex)
        measure("gbsugar", name, "GF(32003)", {
            buch<UpdateGebauerMoller, NormalStrategy>("gm-normal", F),
            buch<UpdateGebauerMoller, SugarStrategy>("gm-sugar", F),
            buch<UpdateGebauerMoller, SugarInheritedStrategy>("gm-sugar-inherited", F),
        });
}

// monomial representations in the Groebner basis computation
void monomials() {
    {
        using PP = Polynomial<Fp, GRevLex, PackedMonomial<8, GRevLex, 7>>;   // 9 fields of 7 bits: one word
        for (std::size_t n = 5; n <= 7; ++n) {
            const auto FD = katsura<PF>(n);
            const auto FP = katsura<PP>(n);
            measure("gbmono", "katsura-" + std::to_string(n), "GF(32003)", {
                buch<UpdateGebauerMoller, SugarStrategy>("dyn-gm-sugar", FD),
                buch<UpdateGebauerMoller, SugarStrategy>("packed-gm-sugar", FP),
                {"dyn-f4", [&FD] { Outcome o; o.basis = f4(FD).size(); return o; }},
                {"packed-f4", [&FP] { Outcome o; o.basis = f4(FP).size(); return o; }},
            });
        }
    }
    {
        using PP = Polynomial<Fp, GRevLex, PackedMonomial<7, GRevLex, 8>>;   // 8 fields of 8 bits
        for (std::size_t n = 5; n <= 7; ++n) {
            const auto FD = cyclic<PF>(n);
            const auto FP = cyclic<PP>(n);
            measure("gbmono", "cyclic-" + std::to_string(n), "GF(32003)", {
                buch<UpdateGebauerMoller, SugarStrategy>("dyn-gm-sugar", FD),
                buch<UpdateGebauerMoller, SugarStrategy>("packed-gm-sugar", FP),
                {"dyn-f4", [&FD] { Outcome o; o.basis = f4(FD).size(); return o; }},
                {"packed-f4", [&FP] { Outcome o; o.basis = f4(FP).size(); return o; }},
            });
        }
    }
}

bool wanted(const std::vector<std::string>& args, std::string_view name) {
    return args.empty() || std::ranges::find(args, name) != args.end();
}

}  // namespace

int main(int argc, char** argv) {
    std::vector<std::string> args(argv + 1, argv + argc);
    std::println("experiment,variant,system,field,time_ms,pairs_reduced,zero_reductions,pairs_created,pairs_removed,basis,extra");
    if (wanted(args, "gbclassic")) classic_small();
    if (wanted(args, "gbalg")) algorithms();
    if (wanted(args, "gbf4")) f4_structure();
    if (wanted(args, "agievich")) agievich();
    if (wanted(args, "gborder")) orders();
    if (wanted(args, "gbq")) rationals();
    if (wanted(args, "gbmono")) monomials();
    if (wanted(args, "gbsugar")) sugar();
}
