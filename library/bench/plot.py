"""Figures (PDF, vector) and LaTeX tables for the coursework from the CSV
results of bench_poly (two runs) and reference_bench (FLINT, SymPy).

Usage: python plot.py <results_dir> <tex_dir>
    figures -> <tex_dir>/images/*.pdf, tables -> <tex_dir>/tables/*.tex
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Categorical slots of the reference palette in fixed order; markers are a
# second channel for black-and-white printing.
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
MARKERS = ["o", "s", "^", "D", "v", "P"]
INK = "#3a3a38"
GRID = "#d9d8d4"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,  # embed TrueType outlines instead of Type 3
    "font.size": 10,
    "axes.edgecolor": GRID,
    "axes.labelcolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "lines.linewidth": 2,
    "lines.markersize": 5,
})


def load(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            r["param"] = int(r["param"])
            r["size"] = int(r["size"])
            r["time_ms"] = float(r["time_ms"])
            rows.append(r)
    return rows


def key_of(r):
    return (r["experiment"], r["variant"], r["ring"], r["param"], r["size"])


def min_of_runs(first, second):
    other = {key_of(r): r["time_ms"] for r in second}
    out = []
    for r in first:
        r = dict(r)
        if r["variant"] not in ("steps", "cost") and key_of(r) in other:
            r["time_ms"] = min(r["time_ms"], other[key_of(r)])
        out.append(r)
    return out


def series(rows, **filt):
    return [r for r in rows if all(r[k] == v for k, v in filt.items())]


def one(rows, **filt):
    s = series(rows, **filt)
    return s[0]["time_ms"] if s else None


def plot_lines(ax, data, labels, x, xlabel, logx=False, base=10):
    for i, (label, rows) in enumerate(zip(labels, data)):
        if not rows:
            continue
        ax.plot([r[x] for r in rows], [r["time_ms"] for r in rows], color=COLORS[i], marker=MARKERS[i], label=label)
    if logx:
        ax.set_xscale("log", base=base)
    ax.set_yscale("log")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("время, мс")
    ax.legend()


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(os.path.join(out, name))
    plt.close(fig)


def fmt(ms):
    if ms is None:
        return "--"
    if ms >= 100:
        return f"{ms:.0f}"
    if ms >= 10:
        return f"{ms:.1f}"
    if ms >= 1:
        return f"{ms:.2f}"
    return f"{ms:.3f}"


def ratio(a, b, digits=1):
    if a is None or b is None or b == 0:
        return "--"
    return f"{a / b:.{digits}f}"


def table(path, header, body, colspec):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\\begin{tabular}{" + colspec + "}\n\\hline\n")
        f.write(" & ".join(header) + " \\\\\n\\hline\n")
        for row_ in body:
            f.write(" & ".join(row_) + " \\\\\n")
        f.write("\\hline\n\\end{tabular}\n")


def main():
    results, tex = sys.argv[1], sys.argv[2]
    img = os.path.join(tex, "images")
    tab = os.path.join(tex, "tables")
    os.makedirs(img, exist_ok=True)
    os.makedirs(tab, exist_ok=True)
    # The library and the references (FLINT, SymPy) are run alternately twice;
    # the CPU frequency drifts only downwards (throttling), so the minimum of
    # the two runs is taken for every point. The spread between the runs is
    # reported separately (noise.tex).
    run1 = load(os.path.join(results, "bench_poly.csv"))
    rows = min_of_runs(run1, load(os.path.join(results, "bench_poly_run2.csv")))
    ref = min_of_runs(load(os.path.join(results, "reference.csv")), load(os.path.join(results, "reference_run2.csv")))

    # ---- univariate multiplication ------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
    plot_lines(axes[0], [series(rows, experiment="umul", ring="GF(p)", variant=v) for v in ["schoolbook", "karatsuba", "ntt"]]
               + [series(ref, experiment="ref_umul", variant="flint")],
               ["школьный", "Карацуба (порог 32)", "NTT", "FLINT"], "size", "длина n", True, 2)
    axes[0].set_title("GF(p)", color=INK)
    plot_lines(axes[1], [series(rows, experiment="umul", ring="Z", variant="schoolbook"),
                         series(rows, experiment="umul", ring="Z", variant="karatsuba"),
                         series(rows, experiment="umul", ring="BigInt", variant="karatsuba")],
               ["школьный, Integer", "Карацуба, Integer", "Карацуба, BigInt"], "size", "длина n", True, 2)
    axes[1].set_title("Z", color=INK)
    save(fig, img, "umul.pdf")

    body = []
    for n in sorted({r["size"] for r in series(rows, experiment="umul", ring="GF(p)")}):
        s = one(rows, experiment="umul", ring="GF(p)", variant="schoolbook", size=n)
        k = one(rows, experiment="umul", ring="GF(p)", variant="karatsuba", size=n)
        t = one(rows, experiment="umul", ring="GF(p)", variant="ntt", size=n)
        fl = one(ref, experiment="ref_umul", size=n)
        best = min(x for x in (s, k, t) if x is not None)
        body.append([str(n), fmt(s), fmt(k), fmt(t), fmt(fl), ratio(best, fl)])
    table(os.path.join(tab, "umul.tex"), ["$n$", "школьный", "Карацуба", "NTT", "FLINT", "лучший/FLINT"], body,
          "|r|rrr|r|r|")

    body = []
    for n in sorted({r["size"] for r in series(rows, experiment="umul", ring="Z")}):
        s = one(rows, experiment="umul", ring="Z", variant="schoolbook", size=n)
        k = one(rows, experiment="umul", ring="Z", variant="karatsuba", size=n)
        b = one(rows, experiment="umul", ring="BigInt", variant="karatsuba", size=n)
        body.append([str(n), fmt(s), fmt(k), fmt(b), ratio(b, k)])
    table(os.path.join(tab, "umulz.tex"), ["$n$", "школьный", "Карацуба", "Карацуба, BigInt", "BigInt/Integer"], body,
          "|r|rr|r|r|")

    # ---- thresholds ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.6))
    for ax, ring_name in zip(axes, ["GF(p)", "Z"]):
        k = series(rows, experiment="uthreshold", ring=ring_name, variant="karatsuba")
        s = series(rows, experiment="uthreshold", ring=ring_name, variant="schoolbook")
        ax.plot([r["param"] for r in k], [r["time_ms"] for r in k], color=COLORS[1], marker=MARKERS[1], label="Карацуба")
        ax.axhline(s[0]["time_ms"], color=COLORS[0], linestyle="--", linewidth=1.5, label="школьный")
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xlabel("порог перехода на школьный метод")
        ax.set_ylabel("время, мс")
        ax.set_title(f"{ring_name}, n = {s[0]['size']}", color=INK)
        ax.legend()
    save(fig, img, "uthreshold.pdf")

    body = []
    for n in sorted({r["size"] for r in series(rows, experiment="nttthreshold")}):
        k = one(rows, experiment="nttthreshold", variant="karatsuba", size=n)
        t = one(rows, experiment="nttthreshold", variant="ntt", size=n)
        body.append([str(n), fmt(k), fmt(t), ratio(k, t, 2)])
    table(os.path.join(tab, "nttthreshold.tex"), ["$n$", "Карацуба, мс", "NTT, мс", "Карацуба/NTT"], body, "|r|rr|r|")

    # ---- delayed reduction -------------------------------------------------------------
    body = []
    for r in series(rows, experiment="accum", variant="delayed"):
        imm = one(rows, experiment="accum", variant="immediate", ring=r["ring"], size=r["size"])
        what = {"schoolbook": "школьный, $n = {}$", "chained": "цепочки, Фейтман $n = {}$",
                "array": "массив, Фейтман $n = {}$"}[r["ring"]]
        label = what.format(r["size"] if r["ring"] == "schoolbook" else r["param"])
        body.append([label, fmt(imm), fmt(r["time_ms"]), ratio(imm, r["time_ms"])])
    table(os.path.join(tab, "accum.tex"), ["операция", "сразу, мс", "отложенно, мс", "ускорение"], body, "|l|rr|r|")

    # ---- multivariate algorithms (dense) -----------------------------------------------
    algos = ["merge", "sort", "heap", "chained", "array", "chunked"]
    names = ["слияние", "сортировка", "куча", "куча с цепочками", "массив-ящик", "массив по степеням"]
    fig, ax = plt.subplots(figsize=(6.6, 4.1))
    plot_lines(ax, [series(rows, experiment="fateman", variant=v) for v in algos], names, "param",
               "степень n в тесте Фейтмана")
    save(fig, img, "fateman.pdf")
    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="fateman")}):
        size = series(rows, experiment="fateman", param=n)[0]["size"]
        body.append([str(n), str(size)] + [fmt(one(rows, experiment="fateman", variant=v, param=n)) for v in algos])
    table(os.path.join(tab, "fateman.tex"),
          ["$n$", "термов $f$", "слияние", "сорт.", "куча", "цепочки", "ящик", "по степ."], body, "|r|r|rrrrrr|")

    # box array against the chunked array
    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="chunked")}):
        g = lambda v, rg: one(rows, experiment="chunked", variant=v, ring=rg, param=n)
        size = series(rows, experiment="chunked", param=n)[0]["size"]
        body.append([str(n), str(size), fmt(g("box", "GF(p)")), fmt(g("chunked", "GF(p)")),
                     ratio(g("box", "GF(p)"), g("chunked", "GF(p)")), fmt(g("box", "Z")), fmt(g("chunked", "Z")),
                     ratio(g("box", "Z"), g("chunked", "Z")), fmt(g("chunked-grlex", "GF(p)")),
                     fmt(g("chunked-lex", "GF(p)"))])
    table(os.path.join(tab, "chunked.tex"),
          ["$n$", "термов $f$", "ящик", "по степ.", "ускор.", "ящик", "по степ.", "ускор.", "grlex", "lex"], body,
          "|r|r|rrr|rrr|rr|")

    # density: x = work of the chunked array (array size + visited cells) / nm
    cost = {r["param"]: r["time_ms"] for r in series(rows, experiment="density", variant="cost")}
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    for i, (v, label) in enumerate([("array", "массив-ящик"), ("chunked", "массив по степеням"),
                                    ("chained", "куча с цепочками")]):
        s = [r for r in series(rows, experiment="density", variant=v) if r["param"] in cost]
        ax.plot([cost[r["param"]] for r in s], [r["time_ms"] for r in s], color=COLORS[i + 3], marker=MARKERS[i + 3],
                label=label)
    ax.axvline(10, color=INK, linestyle=":", linewidth=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.invert_xaxis()
    ax.set_xlabel("работа массива по степеням / число произведений nm")
    ax.set_ylabel("время, мс")
    ax.legend()
    save(fig, img, "density.pdf")
    body = []
    for r in series(rows, experiment="density", variant="cost"):
        g = lambda v: one(rows, experiment="density", variant=v, param=r["param"])
        body.append([str(r["size"]), f"{r['param'] / 100:.1f}", f"{r['time_ms']:.2f}", fmt(g("array")),
                     fmt(g("chunked")), fmt(g("chained"))])
    table(os.path.join(tab, "density.tex"),
          ["термов", "ячеек ящика$/nm$", "работа$/nm$", "ящик", "по степ.", "цепочки"], body, "|r|rr|rrr|")

    # ---- sparse ---------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.9))
    plot_lines(axes[0], [series(rows, experiment="sparse", variant=v) for v in ["merge", "sort", "heap", "chained"]],
               ["слияние", "сортировка", "куча", "куча с цепочками"], "size", "число термов сомножителя", True)
    axes[0].set_title("алгоритмы (DynMonomial)", color=INK)
    plot_lines(axes[1], [series(rows, experiment="sparsebest", variant="default"),
                         series(ref, experiment="ref_sparse", variant="flint"),
                         series(ref, experiment="ref_sparse", variant="sympy")],
               ["библиотека (упакованные мономы)", "FLINT", "SymPy"], "size", "число термов сомножителя", True)
    axes[1].set_title("сравнение с FLINT и SymPy", color=INK)
    save(fig, img, "sparse.pdf")
    body = []
    for r in series(rows, experiment="sparsebest", variant="default"):
        fl = series(ref, experiment="ref_sparse", variant="flint")
        sy = series(ref, experiment="ref_sparse", variant="sympy")
        # match by the requested number of terms (25, 50, ...): same position in the list
        k = series(rows, experiment="sparsebest", variant="default").index(r)
        flr = fl[k] if k < len(fl) else None
        syr = sy[k] if k < len(sy) else None
        body.append([str(r["size"]), str(r["param"]), fmt(r["time_ms"]),
                     f"{flr['size']}" if flr else "--", fmt(flr["time_ms"] if flr else None),
                     fmt(syr["time_ms"] if syr else None),
                     ratio(r["time_ms"], flr["time_ms"] if flr else None, 2)])
    table(os.path.join(tab, "sparse.tex"),
          ["термов", "термов $fg$", "библиотека", "термов (FLINT)", "FLINT", "SymPy", "библ./FLINT"], body,
          "|r|r|r|r|r|r|r|")

    # ---- heap versions, monomials, coefficients, orders ---------------------------------
    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="heapver")}):
        cells = [str(n), str(series(rows, experiment="heapver", param=n)[0]["size"])]
        for rg in ["Dyn", "Static"]:
            v1 = one(rows, experiment="heapver", variant="v1", ring=rg, param=n)
            v2 = one(rows, experiment="heapver", variant="v2", ring=rg, param=n)
            cells += [fmt(v1), fmt(v2), ratio(v1, v2, 2)]
        body.append(cells)
    table(os.path.join(tab, "heapver.tex"),
          ["$n$", "термов $f$", "Dyn v1", "Dyn v2", "v1/v2", "Static v1", "Static v2", "v1/v2"], body, "|r|r|rrr|rrr|")

    reps = ["DynMonomial", "StaticMonomial<4>", "Packed16", "Packed12"]
    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="monomial")}):
        t = [one(rows, experiment="monomial", variant=v, param=n) for v in reps]
        body.append([str(n), str(series(rows, experiment="monomial", param=n)[0]["size"])] + [fmt(x) for x in t]
                    + [ratio(t[0], t[3])])
    table(os.path.join(tab, "monomial.tex"),
          ["$n$", "термов $f$", "Dyn", "Static", "Packed, 2 слова", "Packed, 1 слово", "Dyn/Packed"], body,
          "|r|r|rrrr|r|")

    rings = ["GF(p)", "Integer", "BigInt", "Rational", "BigRational"]
    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="coeff")}):
        t = [one(rows, experiment="coeff", ring=rg, param=n) for rg in rings]
        body.append([str(n)] + [fmt(x) for x in t] + [ratio(t[2], t[1]), ratio(t[4], t[3])])
    table(os.path.join(tab, "coeff.tex"),
          ["$n$", "GF($p$)", "Integer", "BigInt", "Rational", "BigRational", "BigInt/Int.", "BigRat./Rat."], body,
          "|r|rrrrr|rr|")

    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="order")}):
        t = [one(rows, experiment="order", variant=v, param=n) for v in ["lex", "grlex", "grevlex"]]
        body.append([str(n)] + [fmt(x) for x in t])
    table(os.path.join(tab, "order.tex"), ["$n$", "lex", "grlex", "grevlex"], body, "|r|rrr|")

    # ---- before / after and references -------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.9))
    for ax, rg, title in zip(axes, ["GF(p)", "Z"], ["GF(p)", "Z"]):
        data = [series(rows, experiment="beforeafter", variant="old", ring=rg),
                series(rows, experiment="beforeafter", variant="new", ring=rg),
                series(ref, experiment="ref_fateman", variant="flint", ring=rg),
                series(ref, experiment="ref_fateman", variant="sympy", ring=rg)]
        plot_lines(ax, data, ["прежняя версия", "новая версия", "FLINT", "SymPy"], "param",
                   "степень n в тесте Фейтмана")
        ax.set_title(title, color=INK)
    save(fig, img, "beforeafter.pdf")
    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="beforeafter")}):
        old_f = one(rows, experiment="beforeafter", variant="old", ring="GF(p)", param=n)
        new_f = one(rows, experiment="beforeafter", variant="new", ring="GF(p)", param=n)
        dyn_f = one(rows, experiment="beforeafter", variant="new-dyn", ring="GF(p)", param=n)
        fl_f = one(ref, experiment="ref_fateman", variant="flint", ring="GF(p)", param=n)
        old_z = one(rows, experiment="beforeafter", variant="old", ring="Z", param=n)
        new_z = one(rows, experiment="beforeafter", variant="new", ring="Z", param=n)
        fl_z = one(ref, experiment="ref_fateman", variant="flint", ring="Z", param=n)
        body.append([str(n), fmt(old_f), fmt(dyn_f), fmt(new_f), fmt(fl_f), ratio(new_f, fl_f),
                     fmt(old_z), fmt(new_z), fmt(fl_z), ratio(new_z, fl_z)])
    table(os.path.join(tab, "beforeafter.tex"),
          ["$n$", "было", "Dyn", "Packed", "FLINT", "/FLINT", "было", "стало", "FLINT", "/FLINT"], body,
          "|r|rrrr|r|rrr|r|")
    body = []
    for n in sorted({r["param"] for r in series(ref, experiment="ref_fateman", variant="sympy")}):
        new_f = one(rows, experiment="beforeafter", variant="new", ring="GF(p)", param=n)
        new_z = one(rows, experiment="beforeafter", variant="new", ring="Z", param=n)
        sy_f = one(ref, experiment="ref_fateman", variant="sympy", ring="GF(p)", param=n)
        sy_z = one(ref, experiment="ref_fateman", variant="sympy", ring="Z", param=n)
        if new_f is None:
            continue
        body.append([str(n), fmt(sy_f), fmt(new_f), ratio(sy_f, new_f, 0), fmt(sy_z), fmt(new_z), ratio(sy_z, new_z, 0)])
    table(os.path.join(tab, "sympy.tex"),
          ["$n$", "SymPy GF($p$)", "библ.", "SymPy/библ.", "SymPy $\\mathbb{Z}$", "библ.", "SymPy/библ."], body,
          "|r|rr|r|rr|r|")

    # ---- division ---------------------------------------------------------------------
    body = []
    for n in sorted({r["size"] for r in series(rows, experiment="division", variant="steps")}):
        cells = [str(n)]
        for o in ["lex", "grlex", "grevlex"]:
            st = series(rows, experiment="division", variant="steps", ring=o, size=n)
            g = one(rows, experiment="division", variant="geobucket", ring=o, size=n)
            m = one(rows, experiment="division", variant="merging", ring=o, size=n)
            cells += [str(st[0]["param"]) if st else "--", fmt(m), fmt(g)]
        body.append(cells)
    table(os.path.join(tab, "division.tex"),
          ["термов $f$", "шагов", "слиян.", "геоб.", "шагов", "слиян.", "геоб.", "шагов", "слиян.", "геоб."], body,
          "|r|rrr|rrr|rrr|")
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    data, labels = [], []
    for o in ["lex", "grevlex"]:
        for v, vn in [("merging", "слияние"), ("geobucket", "геобакеты")]:
            data.append(series(rows, experiment="division", variant=v, ring=o))
            labels.append(f"{o}, {vn}")
    plot_lines(ax, data, labels, "size", "число термов делимого f", True)
    save(fig, img, "division.pdf")

    # ---- run-to-run spread -------------------------------------------------------------
    run2 = load(os.path.join(results, "bench_poly_run2.csv"))
    if run2:
        key = key_of
        timed = lambda r: r["variant"] not in ("steps", "cost")
        second = {key(r): r["time_ms"] for r in run2 if timed(r)}
        ratios = sorted(abs(second[key(r)] / r["time_ms"] - 1.0) for r in run1
                        if timed(r) and key(r) in second and r["time_ms"] >= 1.0)
        q = lambda p: ratios[min(len(ratios) - 1, int(p * len(ratios)))]
        with open(os.path.join(tab, "noise.tex"), "w", encoding="utf-8") as f:
            f.write("\\begin{tabular}{|l|r|}\n\\hline\n")
            f.write(f"число сравнённых замеров (не короче 1 мс) & {len(ratios)} \\\\\n")
            f.write(f"медиана относительного расхождения & {100 * q(0.5):.1f}\\% \\\\\n")
            f.write(f"90-й процентиль & {100 * q(0.9):.1f}\\% \\\\\n")
            f.write(f"максимум & {100 * ratios[-1]:.1f}\\% \\\\\n")
            f.write("\\hline\n\\end{tabular}\n")
        print(f"noise: n={len(ratios)} median={q(0.5):.3f} p90={q(0.9):.3f} max={ratios[-1]:.3f}")


if __name__ == "__main__":
    main()
