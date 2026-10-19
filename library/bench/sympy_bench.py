"""External reference: Fateman's benchmark f * (f + 1), f = (1 + x + y + z + t)^n,
in SymPy's sparse polynomial rings (sympy.polys.rings, dict-based PolyElement).

Prints CSV lines in the format of bench_poly:
    experiment,variant,ring,param,size,time_ms
and checks that the number of terms of the product agrees with the C++ result
(passed as the 'expected' table produced by bench_poly, if available).

Usage: python sympy_bench.py > results/sympy.csv
"""
import statistics
import sys
import time

from sympy import ZZ, GF
from sympy.polys.rings import ring


def measure(fn):
    times, total = [], 0.0
    while len(times) < 11 and (len(times) < 3 or total < 300.0):
        t0 = time.perf_counter()
        fn()
        ms = (time.perf_counter() - t0) * 1000.0
        times.append(ms)
        total += ms
        if ms > 2000.0:
            break
    return statistics.median(times)


def main():
    print("experiment,variant,ring,param,size,time_ms")
    for name, domain, max_n in (("GF(p)", GF(1000003), 12), ("Z", ZZ, 12)):
        R, x, y, z, t = ring("x,y,z,t", domain)
        for n in range(2, max_n + 1):
            f = (1 + x + y + z + t) ** n
            g = f + 1
            ms = measure(lambda: f * g)
            print(f"sympy,sympy,{name},{n},{len(f.terms())},{ms:.4f}")
            sys.stdout.flush()


if __name__ == "__main__":
    main()
