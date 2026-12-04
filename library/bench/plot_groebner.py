"""Tables (LaTeX) and figures (PDF) of the Groebner basis experiments for the
diploma, from bench_groebner (two runs) and reference_groebner (two runs).

Usage: python plot_groebner.py <results_dir> <tex_dir>
Times: the minimum of the two runs (the CPU frequency drifts only downwards);
the counters of pairs are deterministic.
"""
import csv
import math
import os
import statistics
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#7a5cd6"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
INK = "#3a3a38"
GRID = "#d9d8d4"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "pdf.fonttype": 42, "font.size": 10,
    "axes.edgecolor": GRID, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "lines.linewidth": 2, "lines.markersize": 5,
})


def load(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            rows.append(r)
    return rows


def key(r):
    return (r["experiment"], r["variant"], r["system"], r["field"])


def min_of_runs(a, b):
    other = {key(r): r for r in b}
    out = []
    for r in a:
        r = dict(r)
        o = other.get(key(r))
        t = num(r["time_ms"])
        if o is not None and num(o["time_ms"]) is not None and (t is None or num(o["time_ms"]) < t):
            r["time_ms"] = o["time_ms"]
        if o is not None and "match" in r and o.get("match") == "1":
            r["match"] = "1"   # the comparison is deterministic: a run that reached it decides
        out.append(r)
    keys = {key(r) for r in a}
    out += [dict(r) for r in b if key(r) not in keys]
    return out


def num(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def get(rows, **f):
    for r in rows:
        if all(r[k] == v for k, v in f.items()):
            return r
    return None


def fmt(ms):
    if ms is None:
        return "--"
    if ms >= 100000:
        return f"{ms / 1000:.0f}\\,с"
    if ms >= 1000:
        return f"{ms / 1000:.1f}\\,с"
    if ms >= 100:
        return f"{ms:.0f}"
    if ms >= 10:
        return f"{ms:.1f}"
    if ms >= 1:
        return f"{ms:.2f}"
    return f"{ms:.3f}"


def t(rows, **f):
    r = get(rows, **f)
    return num(r["time_ms"]) if r else None


def table(path, header, body, colspec):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\\begin{tabular}{" + colspec + "}\n\\hline\n")
        f.write(" & ".join(header) + " \\\\\n\\hline\n")
        for row in body:
            f.write(" & ".join(row) + " \\\\\n")
        f.write("\\hline\n\\end{tabular}\n")


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(os.path.join(out, name))
    plt.close(fig)


def systems(rows, exp):
    seen = []
    for r in rows:
        if r["experiment"] == exp and r["system"] not in seen:
            seen.append(r["system"])
    return seen


def main():
    results, tex = sys.argv[1], sys.argv[2]
    img, tab = os.path.join(tex, "images"), os.path.join(tex, "tables")
    os.makedirs(img, exist_ok=True)
    os.makedirs(tab, exist_ok=True)
    run1 = load(os.path.join(results, "bench_groebner.csv"))
    rows = min_of_runs(run1, load(os.path.join(results, "bench_groebner_run2.csv")))
    ref = min_of_runs(load(os.path.join(results, "reference_groebner.csv")),
                      load(os.path.join(results, "reference_groebner_run2.csv")))
    base = min_of_runs(load(os.path.join(results, "baseline", "bench_groebner.csv")),
                       load(os.path.join(results, "baseline", "bench_groebner_run2.csv")))

    # ---- before/after the optimization work (the baseline: commit b20eaf4)
    if base:
        picks = [
            ("gbalg", "gm-sugar", "katsura-8", "Бухбергер ГМ+сахар, $GF(p)$"),
            ("gbalg", "gm-sugar", "cyclic-7", "Бухбергер ГМ+сахар, $GF(p)$"),
            ("gbalg", "f4", "katsura-8", "F4, $GF(p)$"),
            ("gbalg", "f4", "katsura-9", "F4, $GF(p)$"),
            ("gbalg", "f4", "cyclic-7", "F4, $GF(p)$"),
            ("gbq", "gm-sugar", "katsura-6", "точный над $\\mathbb{Q}$, ГМ+сахар"),
            ("gbq", "modular-noverify", "katsura-6", "модулярный без проверки"),
            ("gbq", "modular-noverify", "katsura-7", "модулярный без проверки"),
            ("gbq", "modular-noverify", "cyclic-6", "модулярный без проверки"),
            ("gbq", "modular-noverify", "cyclic-7", "модулярный без проверки"),
            ("gbq", "modular", "katsura-7", "модулярный с проверкой"),
        ]
        body = []
        for exp, v, sname, label in picks:
            told = t(base, experiment=exp, variant=v, system=sname)
            tnew = t(rows, experiment=exp, variant=v, system=sname)
            if told is None or tnew is None:
                continue
            body.append([label, sname, fmt(told), fmt(tnew), f"{told / tnew:.1f}"])
        table(os.path.join(tab, "gbopt.tex"),
              ["алгоритм", "система", "до, мс", "после, мс", "ускорение"], body, "|l|l|rr|r|")

    # ---- classic algorithm on small systems
    body = []
    for s in systems(rows, "gbclassic"):
        cells = [s]
        for v in ["classic", "all-normal", "gm-normal", "f4"]:
            r = get(rows, experiment="gbclassic", variant=v, system=s)
            cells += [r["pairs_reduced"] if r else "--", fmt(num(r["time_ms"]) if r else None)]
        body.append(cells)
    table(os.path.join(tab, "gbclassic.tex"),
          ["система", "пар", "мс", "пар", "мс", "пар", "мс", "пар", "мс"], body, "|l|rr|rr|rr|rr|")

    # ---- algorithms over GF(32003): times and pairs
    variants = ["all-normal", "crit-normal", "gm-normal", "ex-normal", "gm-sugar", "ex-sugar", "f4"]
    body_t, body_p = [], []
    for s in systems(rows, "gbalg"):
        f4r = get(rows, experiment="gbalg", variant="f4", system=s)
        size = f4r["basis"] if f4r else "--"
        body_t.append([s, size] + [fmt(t(rows, experiment="gbalg", variant=v, system=s)) for v in variants])
        cells = [s]
        for v in variants[:-1]:
            r = get(rows, experiment="gbalg", variant=v, system=s)
            cells.append(f"{r['pairs_reduced']}/{r['zero_reductions']}" if r else "--")
        if f4r:
            rows_total, maxcols = f4r["extra"].split("/")
            cells.append(f"{f4r['pairs_reduced']}; {rows_total}; {maxcols}")
        else:
            cells.append("--")
        body_p.append(cells)
    table(os.path.join(tab, "gbalg_time.tex"),
          ["система", "$|G|$", "все", "Бухб.", "ГМ", "Ex", "ГМ+s", "Ex+s", "F4"], body_t, "|l|r|rrrrrr|r|")
    table(os.path.join(tab, "gbalg_pairs.tex"),
          ["система", "все", "Бухб.", "ГМ", "Ex", "ГМ+s", "Ex+s", "F4: пар; строк; столбцов"], body_p,
          "|l|rrrrrr|r|")

    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.9))
    names = {"all-normal": "без критериев", "crit-normal": "критерии Бухбергера", "gm-normal": "Гебауэр--Мёллер",
             "ex-normal": "UpdateEx", "gm-sugar": "ГМ + сахар", "f4": "F4"}
    for ax, fam in zip(axes, ["katsura", "cyclic"]):
        ss = [s for s in systems(rows, "gbalg") if s.startswith(fam)]
        xs = [int(s.split("-")[1]) for s in ss]
        for i, v in enumerate(names):
            ys = [t(rows, experiment="gbalg", variant=v, system=s) for s in ss]
            pts = [(x, y) for x, y in zip(xs, ys) if y is not None]
            if pts:
                ax.plot([p[0] for p in pts], [p[1] for p in pts], color=COLORS[i], marker=MARKERS[i], label=names[v])
        ax.set_yscale("log")
        ax.set_xticks(xs)
        ax.set_xlabel(f"n в системе {fam}-n")
        ax.set_ylabel("время, мс")
        ax.set_title(f"{fam}-n над GF(32003)", color=INK)
    axes[0].legend(fontsize=8)
    save(fig, img, "gbalg.pdf")

    # ---- Agievich's experiment
    body = []
    ratios_by_n = {}
    for field, prefix in [("GF(2)", "gf2"), ("GF(32003)", "gfp")]:
        ns = sorted({int(r["system"].split("-")[1][1:]) for r in rows
                     if r["experiment"] == "agievich" and r["system"].startswith(prefix)})
        for n in ns:
            for strat in ["normal", "sugar"]:
                gm, ex, tg, te = [], [], 0.0, 0.0
                for r in rows:
                    if r["experiment"] != "agievich" or not r["system"].startswith(f"{prefix}-n{n}-"):
                        continue
                    if r["variant"] == f"gm-{strat}":
                        gm.append((r["system"], int(r["pairs_reduced"])))
                        tg += num(r["time_ms"]) or 0.0
                    if r["variant"] == f"ex-{strat}":
                        ex.append((r["system"], int(r["pairs_reduced"])))
                        te += num(r["time_ms"]) or 0.0
                gmd, exd = dict(gm), dict(ex)
                common = [s for s in gmd if s in exd]
                if not common:
                    continue
                rel = [exd[s] / gmd[s] - 1.0 for s in common if gmd[s] > 0]
                less = sum(1 for s in common if exd[s] < gmd[s])
                eq = sum(1 for s in common if exd[s] == gmd[s])
                more = len(common) - less - eq
                mg = statistics.mean(gmd[s] for s in common)
                me = statistics.mean(exd[s] for s in common)
                if strat == "normal":
                    ratios_by_n.setdefault(field, []).append((n, rel))
                body.append([field, str(n), "норм." if strat == "normal" else "сахар", str(len(common)),
                             f"{mg:.1f}", f"{me:.1f}", f"{100 * (me / mg - 1):+.1f}\\%",
                             f"{100 * statistics.median(rel):+.1f}\\%", f"{less}/{eq}/{more}",
                             f"{te / tg:.2f}" if tg > 0 else "--"])
    table(os.path.join(tab, "agievich.tex"),
          ["поле", "$n$", "стратегия", "систем", "ГМ", "UpdateEx", "разность", "медиана", "$<$/$=$/$>$",
           "время Ex/ГМ"],
          body, "|l|r|l|r|rr|rr|r|r|")
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    for i, (field, data) in enumerate(ratios_by_n.items()):
        xs = [n + (0.15 if i else -0.15) for n, rel in data for _ in rel]
        ys = [100 * x for n, rel in data for x in rel]
        ax.scatter(xs, ys, s=10, color=COLORS[i], alpha=0.5, label=f"{field}, отдельные системы")
        ax.plot([n for n, _ in data], [100 * statistics.mean(rel) for _, rel in data], color=COLORS[i],
                marker=MARKERS[i], label=f"{field}, среднее")
    ax.axhline(0, color=INK, linewidth=1)
    ax.set_xlabel("число переменных n")
    ax.set_ylabel("пар UpdateEx / пар ГМ - 1, %")
    ax.legend(fontsize=8)
    save(fig, img, "agievich.pdf")

    # ---- orders
    body = []
    for s in systems(rows, "gborder"):
        lex = get(rows, experiment="gborder", variant="lex-gm-normal", system=s)
        rev = get(rows, experiment="gborder", variant="grevlex-gm-normal", system=s)
        cells = [s, lex["basis"] if lex else "--"]
        cells += [fmt(t(rows, experiment="gborder", variant=v, system=s))
                  for v in ["lex-gm-normal", "lex-gm-sugar", "f4", "grevlex-f4-fglm"]]
        cells += [rev["basis"] if rev else "--"]
        cells += [fmt(t(rows, experiment="gborder", variant=v, system=s))
                  for v in ["grevlex-gm-normal", "grevlex-gm-sugar", "grevlex-f4"]]
        body.append(cells)
    table(os.path.join(tab, "gborder.tex"),
          ["система", "$|G|$", "норм.", "сахар", "F4", "F4+FGLM", "$|G|$", "норм.", "сахар", "F4"], body,
          "|l|r|rrrr|r|rrr|")

    # ---- over Q
    body = []
    for s in systems(rows, "gbq"):
        gm = t(rows, experiment="gbq", variant="gm-sugar", system=s)
        zi = t(rows, experiment="gbq", variant="gm-sugar-int", system=s)
        f4 = t(rows, experiment="gbq", variant="f4", system=s)
        mod = get(rows, experiment="gbq", variant="modular", system=s)
        nv = get(rows, experiment="gbq", variant="modular-noverify", system=s)
        t1 = t(rows, experiment="gbq", variant="modular-1t", system=s)
        primes = mod["extra"].split("/")[0] if mod else (nv["extra"].split("/")[0] if nv else "--")
        tm = num(mod["time_ms"]) if mod else None
        tn = num(nv["time_ms"]) if nv else None
        base = get(rows, experiment="gbq", system=s)
        body.append([s, base["basis"] if base else "--", fmt(gm), fmt(zi), fmt(f4), primes, fmt(tm), fmt(tn),
                     fmt(t1)])
    table(os.path.join(tab, "gbq.tex"),
          ["система", "$|G|$", "ГМ+сахар", "цел. страт.", "F4", "простых", "модул.", "модул. б/пров.",
           "модул. 1 поток"], body, "|l|r|rrr|r|rrr|")
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.6))
    names = {"gm-sugar": "точный, ГМ + сахар", "gm-sugar-int": "точный, целочисленный",
             "modular": "модулярный с проверкой", "modular-noverify": "модулярный без проверки"}
    for ax, fam in zip(axes, ["katsura", "cyclic"]):
        ss = [x for x in systems(rows, "gbq") if x.startswith(fam)]
        for i, v in enumerate(names):
            pts = [(int(x.split("-")[1]), t(rows, experiment="gbq", variant=v, system=x)) for x in ss]
            pts = [p for p in pts if p[1] is not None]
            if pts:
                ax.plot([p[0] for p in pts], [p[1] for p in pts], color=COLORS[i], marker=MARKERS[i], label=names[v])
        ax.set_yscale("log")
        ax.set_xticks([int(x.split("-")[1]) for x in ss])
        ax.set_xlabel(f"n в системе {fam}-n")
        ax.set_ylabel("время, мс")
        ax.set_title(f"{fam}-n над Q", color=INK)
    axes[0].legend(fontsize=8)
    save(fig, img, "gbq.pdf")

    # ---- monomial representations
    body = []
    for s in systems(rows, "gbmono"):
        g = lambda v: t(rows, experiment="gbmono", variant=v, system=s)
        a, b, c, d = g("dyn-gm-sugar"), g("packed-gm-sugar"), g("dyn-f4"), g("packed-f4")
        body.append([s, fmt(a), fmt(b), f"{a / b:.2f}" if a and b else "--", fmt(c), fmt(d),
                     f"{c / d:.2f}" if c and d else "--"])
    table(os.path.join(tab, "gbmono.tex"),
          ["система", "ГМ, Dyn", "ГМ, Packed", "уск.", "F4, Dyn", "F4, Packed", "уск."], body, "|l|rr|r|rr|r|")

    # ---- references: SymPy and FLINT
    body = []
    for field, ours_exp, ours_var in [("GF(32003)", "gbalg", "f4"), ("Q", "gbq", "modular-noverify")]:
        names_ = []
        for r in ref:
            if r["field"] == field and r["system"] not in names_:
                names_.append(r["system"])
        for s in names_:
            ours = t(rows, experiment=ours_exp, variant=ours_var, system=s)
            if field == "Q":
                zi = t(rows, experiment="gbq", variant="gm-sugar-int", system=s)
                ours = min((x for x in (ours, zi) if x is not None), default=None)
            cells = [s, "$GF(32003)$" if field != "Q" else "$\\mathbb{Q}$", fmt(ours)]
            matches = []
            for m in ["buchberger", "f5b", "flint-naive"]:
                r = get(ref, variant=m, system=s, field=field)
                if r is None:
                    cells.append("--" if not (field != "Q" and m == "flint-naive") else "")
                    continue
                if r["time_ms"] == "timeout":
                    cells.append(">300\\,с")
                else:
                    cells.append(fmt(num(r["time_ms"])))
                if r.get("match") in ("0", "1"):
                    matches.append(r["match"])
            cells.append("да" if matches and all(x == "1" for x in matches) else ("нет" if "0" in matches else "--"))
            body.append(cells)
    table(os.path.join(tab, "gbref.tex"),
          ["система", "поле", "библиотека", "SymPy (Бухб.)", "SymPy (F5B)", "FLINT", "совпадение"], body,
          "|l|l|r|rr|r|c|")
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
    series = [("ours", "библиотека"), ("buchberger", "SymPy, Бухбергер"), ("f5b", "SymPy, F5B"),
              ("flint-naive", "FLINT, buchberger_naive")]
    for ax, (field, ours_exp, ours_var, title) in zip(axes, [("GF(32003)", "gbalg", "f4", "над GF(32003)"),
                                                           ("Q", "gbq", "modular-noverify", "над Q")]):
        names_ = []
        for r in ref:
            if r["field"] == field and r["system"] not in names_:
                names_.append(r["system"])
        xs = list(range(len(names_)))
        for i, (m, label) in enumerate(series):
            pts = []
            for x, sname in zip(xs, names_):
                if m == "ours":
                    y = t(rows, experiment=ours_exp, variant=ours_var, system=sname)
                    if field == "Q":
                        zi = t(rows, experiment="gbq", variant="gm-sugar-int", system=sname)
                        y = min((v for v in (y, zi) if v is not None), default=None)
                else:
                    r = get(ref, variant=m, system=sname, field=field)
                    y = num(r["time_ms"]) if r else None
                if y is not None:
                    pts.append((x, y))
            if pts:
                ax.plot([p[0] for p in pts], [p[1] for p in pts], linestyle="none", color=COLORS[i],
                        marker=MARKERS[i], markersize=7, label=label)
        ax.axhline(300000, color=INK, linewidth=1, linestyle="--")
        ax.text(xs[0], 300000 * 1.4, "предел 300 с", fontsize=8, color=INK)
        ax.set_yscale("log")
        ax.set_xticks(xs)
        ax.set_xticklabels([n.replace("katsura-", "k").replace("cyclic-", "c") for n in names_])
        ax.set_ylabel("время, мс")
        ax.set_title(title, color=INK)
    handles = {}
    for ax in axes:
        for h, l in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(l, h)
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.24)
    fig.legend(handles.values(), handles.keys(), loc="lower center", ncol=4, fontsize=8)
    fig.savefig(os.path.join(img, "gbref.pdf"))
    plt.close(fig)

    # ---- structure of the F4 matrices
    body = []
    for s in systems(rows, "gbf4"):
        r = get(rows, experiment="gbf4", system=s)
        mats, nrows, red, cols, mrows, mcols, nnz, new = (int(x) for x in r["extra"].split("/"))
        body.append([s, r["basis"], r["pairs_reduced"], str(mats), str(nrows), f"{100 * red / nrows:.0f}\\%",
                     f"{mrows}$\\times${mcols}", f"{nnz / nrows:.1f}", f"{100 * nnz / nrows / (cols / mats):.1f}\\%",
                     str(new)])
    table(os.path.join(tab, "gbf4.tex"),
          ["система", "$|G|$", "пар", "матриц", "строк", "редукт.", "наиб. матрица", "ненул./стр.", "заполн.",
           "новых"], body, "|l|rrr|rr|r|rr|r|")

    # ---- sugar raised on the reduction steps or inherited from the pair
    body = []
    for s in systems(rows, "gbsugar"):
        base = get(rows, experiment="gbsugar", system=s)
        cells = [s, base["basis"] if base else "--"]
        for v in ["gm-normal", "gm-sugar", "gm-sugar-inherited"]:
            r = get(rows, experiment="gbsugar", variant=v, system=s)
            cells += [f"{r['pairs_reduced']}/{r['zero_reductions']}" if r else "--", fmt(num(r["time_ms"]) if r else None)]
        body.append(cells)
    table(os.path.join(tab, "gbsugar.tex"),
          ["система", "$|G|$", "норм.: пар", "мс", "сахар: пар", "мс", "насл. сахар: пар", "мс"], body,
          "|l|r|rr|rr|rr|")

    # ---- run-to-run spread: absolute times and ratios of the variants of one
    # system (measured interleaved, so the CPU frequency cancels out)
    run2 = load(os.path.join(results, "bench_groebner_run2.csv"))
    if run2:
        second = {key(r): num(r["time_ms"]) for r in run2}
        pairs = [(num(r["time_ms"]), second[key(r)]) for r in run1
                 if key(r) in second and second[key(r)] and num(r["time_ms"]) and num(r["time_ms"]) >= 1.0]
        rel = sorted(abs(b / a - 1.0) for a, b in pairs)
        signed = sorted(b / a for a, b in pairs)
        # ratio of every variant to the first variant of the same (experiment, system) in each run
        first1, first2 = {}, {}
        for r in run1:
            first1.setdefault((r["experiment"], r["system"]), r)
        for r in run2:
            first2.setdefault((r["experiment"], r["system"]), r)
        rrel = []
        for r in run1:
            g = (r["experiment"], r["system"])
            base1, base2 = first1[g], first2.get(g)
            if base2 is None or base1 is r or key(r) not in second:
                continue
            t1, b1, t2, b2 = num(r["time_ms"]), num(base1["time_ms"]), second[key(r)], num(base2["time_ms"])
            if None in (t1, b1, t2, b2) or min(t1, b1) < 1.0:
                continue
            rrel.append(abs((t2 / b2) / (t1 / b1) - 1.0))
        rrel.sort()
        if rel and rrel:
            q = lambda v, p: v[min(len(v) - 1, int(p * len(v)))]
            with open(os.path.join(tab, "gbnoise.tex"), "w", encoding="utf-8") as f:
                f.write("\\begin{tabular}{|l|r|r|}\n\\hline\n")
                f.write(" & времена & отношения вариантов \\\\\n\\hline\n")
                f.write(f"число сравнённых замеров (не короче 1 мс) & {len(rel)} & {len(rrel)} \\\\\n")
                f.write(f"медиана расхождения & {100 * q(rel, 0.5):.1f}\\% & {100 * q(rrel, 0.5):.1f}\\% \\\\\n")
                f.write(f"90-й процентиль & {100 * q(rel, 0.9):.1f}\\% & {100 * q(rrel, 0.9):.1f}\\% \\\\\n")
                f.write(f"максимум & {100 * rel[-1]:.1f}\\% & {100 * rrel[-1]:.1f}\\% \\\\\n")
                f.write(f"медиана отношения второго прогона к первому & {q(signed, 0.5):.3f} & -- \\\\\n")
                f.write("\\hline\n\\end{tabular}\n")
            print(f"gb noise: n={len(rel)} median={q(rel, 0.5):.3f} p90={q(rel, 0.9):.3f} max={rel[-1]:.3f} "
                  f"run2/run1={q(signed, 0.5):.3f}; ratios: n={len(rrel)} median={q(rrel, 0.5):.3f} "
                  f"p90={q(rrel, 0.9):.3f} max={rrel[-1]:.3f}")

if __name__ == "__main__":
    main()
