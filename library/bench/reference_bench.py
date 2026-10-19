"""External references for the coursework experiments: FLINT (through
python-flint, i.e. the C library itself; Python overhead is negligible for the
sizes measured) and SymPy (pure Python, dict-based sparse polynomials).

Same benchmarks as bench_poly:
  ref_fateman  f * (f + 1), f = (1 + x + y + z + t)^n, over GF(1000003) and Z;
  ref_sparse   random polynomials in 6 variables, total degree <= 40, T terms
               (generated the same way as in bench_poly, with Python's RNG);
  ref_umul     univariate multiplication over GF(1000003), length n.

Output: CSV in the format of bench_poly (experiment,variant,ring,param,size,time_ms).
Usage: python reference_bench.py > results/reference.csv
Requires: sympy, python-flint (pip install sympy python-flint).
"""
import random
import statistics
import sys
import time

import flint
from sympy import GF, ZZ
from sympy.polys.rings import ring

P = 1000003


def measure(fn):
    times, total = [], 0.0
    while len(times) < 11 and (len(times) < 5 or total < 500.0):
        t0 = time.perf_counter()
        fn()
        ms = (time.perf_counter() - t0) * 1000.0
        times.append(ms)
        total += ms
        if ms > 2000.0 and len(times) >= 3:
            break
    return statistics.median(times)


def row(exp, variant, ring_name, param, size, ms):
    print(f"{exp},{variant},{ring_name},{param},{size},{ms:.4f}")
    sys.stdout.flush()


def fateman():
    for n in range(2, 21):
        for name, ctx in (("GF(p)", flint.nmod_mpoly_ctx.get(("x", "y", "z", "t"), ordering="degrevlex", modulus=P)),
                          ("Z", flint.fmpz_mpoly_ctx.get(("x", "y", "z", "t"), ordering="degrevlex"))):
            x, y, z, t = ctx.gens()
            f = (1 + x + y + z + t) ** n
            g = f + 1
            row("ref_fateman", "flint", name, n, len(f), measure(lambda: f * g))
        if n <= 12:
            for name, dom in (("GF(p)", GF(P)), ("Z", ZZ)):
                R, x, y, z, t = ring("x,y,z,t", dom)
                f = (1 + x + y + z + t) ** n
                g = f + 1
                row("ref_fateman", "sympy", name, n, len(f.terms()), measure(lambda: f * g))


def random_terms(rng, nvars, nterms, max_degree):
    terms = {}
    for _ in range(nterms):
        e = [0] * nvars
        for _ in range(rng.randint(0, max_degree)):
            e[rng.randrange(nvars)] += 1
        terms[tuple(e)] = rng.randrange(1, P)
    return terms


def sparse():
    rng = random.Random(3)
    ctx = flint.nmod_mpoly_ctx.get(tuple("abcdef"), ordering="degrevlex", modulus=P)
    R = ring("a,b,c,d,e,f", GF(P))[0]
    t = 25
    while t <= 1600:
        tf, tg = random_terms(rng, 6, t, 40), random_terms(rng, 6, t, 40)
        f, g = ctx.from_dict(tf), ctx.from_dict(tg)
        size = len(f)
        prod_terms = len(f * g)
        row("ref_sparse", "flint", "GF(p)", prod_terms, size, measure(lambda: f * g))
        sf, sg = R.from_dict(tf), R.from_dict(tg)
        row("ref_sparse", "sympy", "GF(p)", prod_terms, size, measure(lambda: sf * sg))
        t *= 2


def univariate():
    rng = random.Random(1)
    n = 16
    while n <= 65536:
        a = flint.nmod_poly([rng.randrange(P) for _ in range(n)], P)
        b = flint.nmod_poly([rng.randrange(P) for _ in range(n)], P)
        row("ref_umul", "flint", "GF(p)", 0, n, measure(lambda: a * b))
        n *= 2


def main():
    print("experiment,variant,ring,param,size,time_ms")
    wanted = sys.argv[1:]
    if not wanted or "fateman" in wanted:
        fateman()
    if not wanted or "sparse" in wanted:
        sparse()
    if not wanted or "umul" in wanted:
        univariate()


if __name__ == "__main__":
    main()
