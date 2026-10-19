"""Figures (PDF, vector) and LaTeX tables for the coursework from the CSV
results of bench_poly and sympy_bench.

Usage: python plot.py <results_dir> <tex_dir>
    figures -> <tex_dir>/images/*.pdf, tables -> <tex_dir>/tables/*.tex
"""
import csv
import os
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Categorical slots 1-4 of the reference palette, fixed order; markers are a
# second channel for black-and-white printing.
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
MARKERS = ["o", "s", "^", "D"]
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
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            r["param"] = int(r["param"])
            r["size"] = int(r["size"])
            r["time_ms"] = float(r["time_ms"])
            rows.append(r)
    return rows


def series(rows, **filt):
    return [r for r in rows if all(r[k] == v for k, v in filt.items())]


def draw(ax, data, x, labels, xlabel, ylabel="время, мс", logx=True, logy=True):
    for i, (label, rows) in enumerate(zip(labels, data)):
        xs = [r[x] for r in rows]
        ys = [r["time_ms"] for r in rows]
        ax.plot(xs, ys, color=COLORS[i], marker=MARKERS[i], label=label)
    if logx:
        ax.set_xscale("log", base=2 if x == "size" and logx == 2 else 10)
    if logy:
        ax.set_yscale("log")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend()


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(os.path.join(out, name))
    plt.close(fig)


def fmt(ms):
    if ms >= 100:
        return f"{ms:.0f}"
    if ms >= 10:
        return f"{ms:.1f}"
    if ms >= 1:
        return f"{ms:.2f}"
    return f"{ms:.3f}"


def table(path, header, body, colspec):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\\begin{tabular}{" + colspec + "}\n\\hline\n")
        f.write(" & ".join(header) + " \\\\\n\\hline\n")
        for row in body:
            f.write(" & ".join(row) + " \\\\\n")
        f.write("\\hline\n\\end{tabular}\n")


def main():
    results, tex = sys.argv[1], sys.argv[2]
    img = os.path.join(tex, "images")
    tab = os.path.join(tex, "tables")
    os.makedirs(img, exist_ok=True)
    os.makedirs(tab, exist_ok=True)
    rows = load(os.path.join(results, "bench_poly.csv"))
    sympy_path = os.path.join(results, "sympy.csv")
    sym = load(sympy_path) if os.path.exists(sympy_path) else []

    # 1. univariate multiplication: two panels (GF(p), Z)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, ring in zip(axes, ["GF(p)", "Z"]):
        data = [series(rows, experiment="umul", ring=ring, variant="schoolbook"),
                series(rows, experiment="umul", ring=ring, variant="karatsuba", param=16)]
        draw(ax, data, "size", ["школьный", "Карацуба (порог 16)"], "длина n (число коэффициентов)")
        ax.set_xscale("log", base=2)
        ax.set_title("GF(p)" if ring == "GF(p)" else "Z", color=INK)
    save(fig, img, "umul.pdf")

    body = []
    for n in sorted({r["size"] for r in series(rows, experiment="umul", ring="GF(p)")}):
        cells = [str(n)]
        for ring in ["GF(p)", "Z"]:
            s = series(rows, experiment="umul", ring=ring, size=n, variant="schoolbook")
            k = series(rows, experiment="umul", ring=ring, size=n, variant="karatsuba", param=16)
            if s and k:
                cells += [fmt(s[0]["time_ms"]), fmt(k[0]["time_ms"]), f"{s[0]['time_ms'] / k[0]['time_ms']:.1f}"]
            else:
                cells += ["--", "--", "--"]
        body.append(cells)
    table(os.path.join(tab, "umul.tex"),
          ["$n$", "школ., мс", "Кар., мс", "уск.", "школ., мс", "Кар., мс", "уск."], body, "|r|rrr|rrr|")

    # 2. Karatsuba threshold
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, ring in zip(axes, ["GF(p)", "Z"]):
        k = series(rows, experiment="uthreshold", ring=ring, variant="karatsuba")
        s = series(rows, experiment="uthreshold", ring=ring, variant="schoolbook")
        ax.plot([r["param"] for r in k], [r["time_ms"] for r in k], color=COLORS[1], marker=MARKERS[1],
                label="Карацуба")
        ax.axhline(s[0]["time_ms"], color=COLORS[0], linestyle="--", linewidth=1.5, label="школьный")
        ax.set_xscale("log", base=2)
        ax.set_xlabel("порог перехода на школьный метод")
        ax.set_ylabel("время, мс")
        ax.set_title(f"{ring}, n = {s[0]['size']}", color=INK)
        ax.legend()
    save(fig, img, "uthreshold.pdf")

    # 3. Fateman: algorithms + SymPy
    fig, ax = plt.subplots(figsize=(6.4, 4))
    data = [series(rows, experiment="fateman", variant=v) for v in ["heap", "sort", "merge"]]
    labels = ["куча (Джонсон)", "сортировка", "слияние"]
    if sym:
        data.append(series(sym, ring="GF(p)"))
        labels.append("SymPy (dict)")
    draw(ax, data, "param", labels, "степень n в тесте Фейтмана", logx=False)
    save(fig, img, "fateman.pdf")

    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="fateman")}):
        cells = [str(n)]
        h = series(rows, experiment="fateman", variant="heap", param=n)
        cells.append(str(h[0]["size"]))
        for v in ["heap", "sort", "merge"]:
            s = series(rows, experiment="fateman", variant=v, param=n)
            cells.append(fmt(s[0]["time_ms"]) if s else "--")
        sy = series(sym, ring="GF(p)", param=n)
        cells.append(fmt(sy[0]["time_ms"]) if sy else "--")
        body.append(cells)
    table(os.path.join(tab, "fateman.tex"), ["$n$", "термов $f$", "куча", "сорт.", "слияние", "SymPy"], body,
          "|r|r|rrr|r|")

    # 4. sparse
    fig, ax = plt.subplots(figsize=(6.4, 4))
    data = [series(rows, experiment="sparse", variant=v) for v in ["heap", "sort", "merge"]]
    draw(ax, data, "size", ["куча (Джонсон)", "сортировка", "слияние"], "число термов сомножителя")
    save(fig, img, "sparse.pdf")

    # 5. monomial representation
    fig, ax = plt.subplots(figsize=(6.4, 4))
    data = [series(rows, experiment="monomial", variant=v) for v in ["DynMonomial", "StaticMonomial<4>"]]
    draw(ax, data, "param", ["DynMonomial (std::vector)", "StaticMonomial<4> (std::array)"],
         "степень n в тесте Фейтмана", logx=False)
    save(fig, img, "monomial.pdf")

    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="monomial")}):
        d = series(rows, experiment="monomial", variant="DynMonomial", param=n)
        s = series(rows, experiment="monomial", variant="StaticMonomial<4>", param=n)
        if d and s:
            body.append([str(n), str(d[0]["size"]), fmt(d[0]["time_ms"]), fmt(s[0]["time_ms"]),
                         f"{d[0]['time_ms'] / s[0]['time_ms']:.1f}"])
    table(os.path.join(tab, "monomial.tex"), ["$n$", "термов $f$", "Dyn, мс", "Static, мс", "отношение"], body,
          "|r|r|rr|r|")

    # 6. coefficient rings
    fig, ax = plt.subplots(figsize=(6.4, 4))
    data = [series(rows, experiment="coeff", ring=r) for r in ["GF(p)", "Z", "Q"]]
    draw(ax, data, "param", ["GF(p), p = 1000003", "Z (cpp_int)", "Q (cpp_rational)"],
         "степень n в тесте Фейтмана", logx=False)
    save(fig, img, "coeff.pdf")

    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="coeff")}):
        cells = [str(n)]
        for r in ["GF(p)", "Z", "Q"]:
            s = series(rows, experiment="coeff", ring=r, param=n)
            cells.append(fmt(s[0]["time_ms"]) if s else "--")
        sy = series(sym, ring="Z", param=n)
        cells.append(fmt(sy[0]["time_ms"]) if sy else "--")
        body.append(cells)
    table(os.path.join(tab, "coeff.tex"), ["$n$", "GF($p$)", "$\\mathbb{Z}$", "$\\mathbb{Q}$",
                                           "SymPy, $\\mathbb{Z}$"], body, "|r|rrr|r|")

    # 7. orders
    fig, ax = plt.subplots(figsize=(6.4, 4))
    data = [series(rows, experiment="order", variant=v) for v in ["lex", "grlex", "grevlex"]]
    draw(ax, data, "param", ["lex", "grlex", "grevlex"], "степень n в тесте Фейтмана", logx=False)
    save(fig, img, "order.pdf")

    # 8. division
    fig, ax = plt.subplots(figsize=(6.4, 4))
    data = [series(rows, experiment="division", variant="reduce", ring=o) for o in ["lex", "grlex", "grevlex"]]
    draw(ax, data, "size", ["lex", "grlex", "grevlex"], "число термов делимого f")
    save(fig, img, "division.pdf")

    # heap v1 vs v2 (measured interleaved in the same run)
    body = []
    for n in sorted({r["param"] for r in series(rows, experiment="heapver")}):
        cells = [str(n), str(series(rows, experiment="heapver", param=n)[0]["size"])]
        for ring in ["Dyn", "Static"]:
            v1 = series(rows, experiment="heapver", variant="v1", ring=ring, param=n)[0]["time_ms"]
            v2 = series(rows, experiment="heapver", variant="v2", ring=ring, param=n)[0]["time_ms"]
            cells += [fmt(v1), fmt(v2), f"{v1 / v2:.2f}"]
        body.append(cells)
    table(os.path.join(tab, "heapver.tex"),
          ["$n$", "термов $f$", "Dyn v1", "Dyn v2", "v1/v2", "Static v1", "Static v2", "v1/v2"], body,
          "|r|r|rrr|rrr|")

    # run-to-run spread: the whole benchmark was executed twice
    run2_path = os.path.join(results, "bench_poly_run2.csv")
    if os.path.exists(run2_path):
        key = lambda r: (r["experiment"], r["variant"], r["ring"], r["param"], r["size"])
        second = {key(r): r["time_ms"] for r in load(run2_path) if r["variant"] != "steps"}
        ratios = sorted(abs(second[key(r)] / r["time_ms"] - 1.0) for r in rows
                        if r["variant"] != "steps" and key(r) in second and r["time_ms"] >= 1.0)
        q = lambda p: ratios[min(len(ratios) - 1, int(p * len(ratios)))]
        with open(os.path.join(tab, "noise.tex"), "w", encoding="utf-8") as f:
            f.write("\\begin{tabular}{|l|r|}\n\\hline\n")
            f.write(f"число сравнённых замеров (не короче 1 мс) & {len(ratios)} \\\\\n")
            f.write(f"медиана относительного расхождения & {100 * q(0.5):.1f}\\% \\\\\n")
            f.write(f"90-й процентиль & {100 * q(0.9):.1f}\\% \\\\\n")
            f.write(f"максимум & {100 * ratios[-1]:.1f}\\% \\\\\n")
            f.write("\\hline\n\\end{tabular}\n")
        print(f"noise: n={len(ratios)} median={q(0.5):.3f} p90={q(0.9):.3f} max={ratios[-1]:.3f}")

    # steps rows: param = reduction steps, time_ms = number of remainder terms
    body = []
    for n in sorted({r["size"] for r in series(rows, experiment="division")}):
        cells = [str(n)]
        for o in ["lex", "grlex", "grevlex"]:
            st = series(rows, experiment="division", ring=o, variant="steps", size=n)
            t = series(rows, experiment="division", ring=o, variant="reduce", size=n)
            cells.append(str(st[0]["param"]) if st else "--")
            cells.append(fmt(t[0]["time_ms"]) if t else "--")
            cells.append(f"{1000.0 * t[0]['time_ms'] / st[0]['param']:.1f}" if st and t and st[0]["param"] else "--")
        body.append(cells)
    table(os.path.join(tab, "division.tex"),
          ["термов $f$", "шагов", "мс", "мкс/шаг", "шагов", "мс", "мкс/шаг", "шагов", "мс", "мкс/шаг"], body,
          "|r|rrr|rrr|rrr|")


if __name__ == "__main__":
    main()
