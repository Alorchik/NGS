"""Рисунки для отчёта. Входы — выгрузки bcftools query и таблицы hap.py."""
import csv
import gzip
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = Path(sys.argv[1])
before, after = sys.argv[2:4]
blue, green = "#38598c", "#008476"
ink = "#172f49"
plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#acc0ce", "pdf.fonttype": 42})


def panels(title):
    fig, axes = plt.subplots(1, 2, figsize=(11, 5))
    fig.subplots_adjust(left=.085, right=.97, top=.76, bottom=.22, wspace=.28)
    fig.text(.05, .91, title, size=17, weight="bold")
    for ax in axes:
        ax.grid(axis="y", color="#e1e9ee")
        ax.set_axisbelow(True)
    return fig, axes


def save(fig, name, note):
    fig.text(.05, .045, note, fontsize=9)
    fig.savefig(out / (name + ".png"), dpi=200)
    fig.savefig(out / (name + ".pdf"))
    plt.close(fig)


def empty(ax, msg):
    ax.text(.5, .5, msg, transform=ax.transAxes, ha="center", va="center",
            bbox=dict(facecolor="white", edgecolor="none"))


# Поддержка ALT. На обеих стадиях одинаковые границы столбцов.
fig, axes = panels("HG001   /   Поддержка альтернативного аллеля в мишенях")
for file, label, color in [("raw", "До фильтра", blue), ("filtered", "После фильтра", green)]:
    counts, fractions = [], []
    with (out / (file + ".tsv")).open() as stream:
        for _, ac, af in csv.reader(stream, delimiter="\t"):
            if ac != "." and af != ".":
                counts.append(min(30, int(ac)))
                fractions.append(float(af))
    for ax, data, bins in zip(axes, [counts, fractions], [np.arange(32)-.5, np.linspace(0, 1, 51)]):
        ax.hist(data, bins=bins, color=color, label=f"{label}  ·  {len(data):,}",
                histtype="step", lw=2)
        ax.legend(frameon=False, fontsize=9)
        ax.set_ylabel("Число записей VCF")
axes[0].set_xlabel("AC, число прочтений с ALT")
axes[0].set_xticks([0,5,10,15,20,25,30], ["0","5","10","15","20","25","≥30"])
axes[1].set_xlabel("AF, доля поддержки ALT")
save(fig, "01_nvc", "После нормализации и разделения ALT. Последний столбец AC объединяет значения от 30 включительно.")

# Штатные классы hap.py. Суммируем счётчики, а не проценты.
def rows(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as stream:
        for r in csv.DictReader(stream):
            if (r["Subset"], r["Filter"], r["Genotype"]) == ("*", "ALL", "*"):
                yield r


fig, axes = panels("HG001   /   Точность и полнота по длине инделов")
sizes = ["1_5", "6_15", "16_PLUS"]
with (out / "indel_counts.tsv").open("w") as stream:
    writer = csv.writer(stream, delimiter="\t")
    keys = ["TRUTH.TOTAL", "TRUTH.TP", "QUERY.TP", "QUERY.FP"]
    writer.writerow(["stage", "size"] + keys + ["precision", "recall"])
    for ax, prefix, stage in zip(axes, [before, after], ["До фильтра", "После фильтра"]):
        totals = {size: Counter() for size in sizes}
        for r in rows(prefix + ".extended.csv"):
            subtype = r["Subtype"]
            if r["Type"] == "INDEL" and subtype in [t+s for t in "ID" for s in sizes]:
                totals[subtype[1:]].update({k: int(r[k]) for k in keys})
        ax.set_title(stage)
        ticks = []
        has_data = False
        for i, size in enumerate(sizes):
            n, tp, qtp, fp = [totals[size][k] for k in keys]
            p = qtp/(qtp+fp) if qtp+fp else np.nan
            recall = tp/n if n else np.nan
            writer.writerow([stage, size, n, tp, qtp, fp, p, recall])
            ticks.append(["1–5", "6–15", "≥16"][i]+f" п. н.\nn = {n}")
            for j, (value, label, color) in enumerate([(p,"Точность",blue),(recall,"Полнота",green)]):
                x = i + (j-.5)*.36
                ax.bar(x, value, width=.33, color=color, label=label if not i else None)
                if np.isfinite(value):
                    has_data = True
                    ax.text(x, value+.023, f"{value:.2f}", ha="center", fontsize=9)
        ax.set_xticks(range(3), ticks)
        ax.set_ylim(0, 1.24)
        ax.set_yticks(np.linspace(0, 1, 6))
        ax.legend(ncol=2, loc="upper center", frameon=False)
        if not has_data:
            empty(ax, "Нет оценённых вставок и делеций")
save(fig, "02_indels", "Сумма классов I и D из hap.py без сложных замен C.  n — число эталонных инделов. Пропуск означает нулевой знаменатель.")

# Для ROC оцениваем классификацию уже вызванных кандидатов, сохраняя группы одинаковых AF.
decisions = {"SNP": Counter(), "INDEL": Counter()}
with (out / "decisions.tsv").open() as stream:
    for kind, decision, score in csv.reader(stream, delimiter="\t"):
        if kind in decisions and decision in ("TP", "FP") and score != ".":
            decisions[kind][float(score), decision] += 1

fig, (roc, pr) = panels("HG001   /   Ранжирование вызовов NVC по AF до фильтра")
roc.plot([0,1], [0,1], "--", color="#b4c2cc", lw=1)
roc.set(title="ROC среди кандидатов", xlabel="Доля принятых FP", ylabel="Доля принятых TP")
pr.set(title="Precision–recall по GIAB", xlabel="Полнота", ylabel="Точность")
with (out / "candidate_roc.tsv").open("w") as stream:
    writer = csv.writer(stream, delimiter="\t")
    writer.writerow(["type", "min_AF", "FPR", "TPR"])
    for kind, counts in decisions.items():
        scores = sorted({s for s, d in counts}, reverse=True)
        pos, neg = [sum(counts[s,d] for s in scores) for d in ("TP","FP")]
        if not pos or not neg:
            continue
        x, y = [0.], [0.]
        tp = fp = 0
        for s in scores:
            tp += counts[s,"TP"]
            fp += counts[s,"FP"]
            x.append(fp/neg)
            y.append(tp/pos)
            writer.writerow([kind,s,x[-1],y[-1]])
        auc = sum(np.diff(x)*(np.array(y[1:])+y[:-1])/2)
        roc.plot(x, y, lw=2, color=blue if kind=="SNP" else green, label=f"{kind}   AUC {auc:.3f}")

points = {"SNP": [], "INDEL": []}
for r in rows(before + ".roc.all.csv.gz"):
    if r["Type"] in points and r["Subtype"]=="*" and r["QQ"]!="*":
        if r["QQ.Field"] != "AF":
            raise ValueError("Для построения графика нужен результат hap.py --roc AF")
        try:
            points[r["Type"]].append(tuple(float(r[k]) for k in ("QQ","METRIC.Recall","METRIC.Precision")))
        except ValueError:
            continue
for kind, color in [("SNP",blue),("INDEL",green)]:
    if points[kind]:
        _, x, y = zip(*sorted(points[kind],reverse=True))
        pr.plot(x, y, lw=1.6, marker=".", ms=4, color=color, label=kind)
for ax in (roc, pr):
    ax.set(xlim=(-.02,1.02), ylim=(-.02,1.02))
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, loc="lower left" if ax==pr else "lower right")
    else:
        empty(ax, "Для ROC нужны и TP, и FP" if ax==roc else "Нет оценённых порогов")
save(fig, "03_roc_pr", "Слева — только кандидаты QUERY с решением TP или FP. Справа — пороги hap.py в уверенных регионах GIAB.\nТип без обеих групп TP и FP исключён из ROC. Порог AC в этих кривых не применяется.")
