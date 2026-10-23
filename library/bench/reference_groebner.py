"""Reference Groebner basis computations (SymPy 1.14, python-flint 0.9) for the
diploma: timing and verification of the library's reduced bases.

Usage:
  python reference_groebner.py > results/reference_groebner.csv
Output: experiment,variant,system,field,time_ms,match
  match = 1 if the reduced basis equals the one written by bench_groebner
  (bench/results/bases/<system>_gf.txt or _q.txt), 0 if not, -1 if no file.
Every computation runs in a separate process with a time limit; a variant that
exceeds it is not run on the larger systems of the family.
"""
import os
import subprocess
import sys
import time

TIMEOUT_S = 300
P = 32003
HERE = os.path.dirname(os.path.abspath(__file__))
BASES = os.path.join(HERE, "results", "bases")


def katsura(n, gens):
    u = gens  # u_0 .. u_n
    def U(k):
        k = abs(k)
        return u[k] if k <= n else 0
    F = []
    for m in range(n):
        F.append(sum(U(l) * U(m - l) for l in range(-n, n + 1)) - u[m])
    F.append(u[0] + 2 * sum(u[1:]) - 1)
    return F


def cyclic(n, gens):
    x = gens
    F = []
    for k in range(1, n):
        s = 0
        for i in range(n):
            t = 1
            for j in range(k):
                t *= x[(i + j) % n]
            s += t
        F.append(s)
    prod = 1
    for v in x:
        prod *= v
    F.append(prod - 1)
    return F


def system(name):
    import sympy
    fam, n = name.rsplit("-", 1)
    n = int(n)
    nv = n + 1 if fam == "katsura" else n
    gens = sympy.symbols(" ".join(f"x{i}" for i in range(nv)))
    if nv == 1:
        gens = (gens,)
    F = katsura(n, gens) if fam == "katsura" else cyclic(n, gens)
    return [sympy.expand(f) for f in F], gens


def worker(name, field, method):
    import sympy
    F, gens = system(name)
    if method.startswith("flint"):
        import flint
        ctx = flint.fmpz_mpoly_ctx.get(tuple(str(g) for g in gens), ordering="degrevlex")
        polys = [ctx.from_dict({tuple(int(e) for e in m): int(c) for m, c in sympy.Poly(f, *gens).terms()}) for f in F]
        vec = flint.fmpz_mpoly_vec(polys, ctx)
        t0 = time.perf_counter()
        G = vec.buchberger_naive()
        G = G.autoreduction()
        ms = (time.perf_counter() - t0) * 1000.0
        print(f"{ms:.3f},-1")
        return
    kw = {"order": "grevlex", "method": method}
    if field == "GF(32003)":
        kw["modulus"] = P
    t0 = time.perf_counter()
    G = sympy.groebner(F, *gens, **kw)
    ms = (time.perf_counter() - t0) * 1000.0
    suffix = "gf" if field == "GF(32003)" else "q"
    path = os.path.join(BASES, f"{name}_{suffix}.txt")
    match = -1
    if os.path.exists(path):
        names = {str(g): g for g in gens}
        opts = {"modulus": P} if field == "GF(32003)" else {"domain": "QQ"}
        mine = []
        with open(path) as f:
            for line in f:
                line = line.strip()
                if line:
                    p = sympy.Poly(sympy.sympify(line, locals=names), *gens, **opts)
                    mine.append(p.monic())
        theirs = [sympy.Poly(g, *gens, **opts).monic() for g in G.exprs]
        # Poly objects over GF(p) are compared with ==, not by hashing (the hash
        # depends on the internal representation)
        same = len(mine) == len(theirs) and all(m in theirs for m in mine) and all(t in mine for t in theirs)
        match = 1 if same else 0
    print(f"{ms:.3f},{match}")


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--one":
        worker(*sys.argv[2:5])
        return
    print("experiment,variant,system,field,time_ms,match")
    sys.stdout.flush()
    plan = [
        ("GF(32003)", ["buchberger", "f5b"],
         [f"katsura-{n}" for n in range(4, 10)] + [f"cyclic-{n}" for n in range(5, 8)]),
        ("Q", ["buchberger", "f5b", "flint-naive"],
         [f"katsura-{n}" for n in range(3, 8)] + [f"cyclic-{n}" for n in range(5, 8)]),
    ]
    for field, methods, systems in plan:
        for method in methods:
            failed = set()
            for name in systems:
                fam = name.rsplit("-", 1)[0]
                if fam in failed:
                    continue
                try:
                    r = subprocess.run([sys.executable, "-I", os.path.abspath(__file__), "--one", name, field, method],
                                       capture_output=True, text=True, timeout=TIMEOUT_S)
                    out = r.stdout.strip().splitlines()
                    if r.returncode != 0 or not out:
                        failed.add(fam)
                        print(f"ref_groebner,{method},{name},{field},nan,error", file=sys.stderr)
                        continue
                    ms, match = out[-1].split(",")
                    print(f"ref_groebner,{method},{name},{field},{ms},{match}")
                except subprocess.TimeoutExpired:
                    failed.add(fam)
                    print(f"ref_groebner,{method},{name},{field},timeout,-1")
                sys.stdout.flush()


if __name__ == "__main__":
    main()
