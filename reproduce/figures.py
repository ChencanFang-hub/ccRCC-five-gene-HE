"""Draw each panel as its own PDF and recompute the statistics printed on it.

python -IB reproduce/figures.py results          every figure
python -IB reproduce/figures.py results 03 06    selected figures
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from scipy import stats
from scipy.ndimage import gaussian_filter

SRC = Path(__file__).resolve().parent / "source"
MM = 1 / 25.4
LARGE, SMALL = 7, 6
GENES = ["INTS3", "PPP2R5C", "RCAN1", "SQSTM1", "WDR26"]
TERTILES = ["Low", "Middle", "High"]
LEVEL = {"Low": "#3B7DB8", "Middle": "#8C8C8C", "High": "#C0392B"}
COHORT = {"TCGA": "#4C4C4C", "CPTAC": "#D98C2B"}
TITLE = {"TCGA": "TCGA-KIRC", "CPTAC": "CPTAC"}
RESPONDER, NONRESPONDER = "#2A9D8F", "#B8BDC4"
LOCAL = LinearSegmentedColormap.from_list(
    "local",
    ["#1F4E79", "#3B7DB8", "#A9C9E6", "#F4F4F4", "#EBA79E", "#C0392B", "#7B1A10"],
)
ENDPOINTS = {
    "TCGA overall survival": ("TCGA-KIRC", "Overall survival (%)", 120, 24),
    "CPTAC overall survival": ("CPTAC", "Overall survival (%)", 66, 12),
    "TCGA M0 progression-free interval": ("TCGA-KIRC, M0", "Progression-free (%)", 120, 24),
    "CPTAC stage I-III progression": ("CPTAC, stage I–III", "Progression-free (%)", 66, 12),
}
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": LARGE,
        "axes.titlesize": LARGE,
        "axes.labelsize": LARGE,
        "axes.titlelocation": "left",
        "axes.titlepad": 4,
        "axes.labelpad": 2.5,
        "xtick.labelsize": SMALL,
        "ytick.labelsize": SMALL,
        "legend.fontsize": SMALL,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "mathtext.fontset": "custom",
        "mathtext.rm": "sans",
        "mathtext.it": "sans:italic",
        "mathtext.bf": "sans:bold",
        "mathtext.cal": "sans",
        "pdf.fonttype": 42,
    }
)
RECORD = []


# Statistics


def note(figure, item, **values):
    RECORD.extend(dict(figure=figure, item=item, statistic=k, value=float(v)) for k, v in values.items())


def survival_curve(months, event):
    times = np.unique(months[event == 1])
    risk = np.array([(months >= t).sum() for t in times])
    died = np.array([((months == t) & (event == 1)).sum() for t in times])
    return times, np.cumprod(1 - died / risk)


def logrank(months, event, group):
    levels = np.unique(group)
    diff, var = np.zeros(len(levels)), np.zeros((len(levels), len(levels)))
    for t in np.unique(months[event == 1]):
        at, hit = months >= t, (months == t) & (event == 1)
        n, d = at.sum(), hit.sum()
        share = np.array([(at & (group == g)).sum() for g in levels]) / n
        diff += np.array([(hit & (group == g)).sum() for g in levels]) - d * share
        if n > 1:
            var += d * (n - d) / (n - 1) * (np.diag(share) - np.outer(share, share))
    chi2 = diff[1:] @ np.linalg.solve(var[1:, 1:], diff[1:])
    return stats.chi2.sf(chi2, len(levels) - 1)


def cox(months, event, x):
    """Univariable proportional hazards model, Efron ties."""
    x, beta = np.asarray(x, float), 0.0
    times = np.unique(months[event == 1])
    for _ in range(50):
        w, score, info = np.exp(beta * x), 0.0, 0.0
        moments = np.array([w, w * x, w * x * x])
        for t in times:
            hit = (months == t) & (event == 1)
            risk, tied = moments[:, months >= t].sum(1), moments[:, hit].sum(1)
            score += x[hit].sum()
            for f in np.arange(hit.sum()) / hit.sum():
                s0, s1, s2 = risk - f * tied
                score -= s1 / s0
                info += s2 / s0 - (s1 / s0) ** 2
        step = score / info
        beta += step
        if abs(step) < 1e-10:
            break
    se = info**-0.5
    low, high = beta - 1.959963985 * se, beta + 1.959963985 * se
    return np.exp(beta), np.exp(low), np.exp(high), 2 * stats.norm.sf(abs(beta / se))


# Drawing


def load(name):
    return pd.read_csv(next(SRC.glob(name + ".tsv*")), sep="\t")


def canvas(width, height, left, bottom, w, h):
    fig = plt.figure(figsize=(width * MM, height * MM))
    return fig, fig.add_axes([left / width, bottom / height, w / width, h / height])


def number(p):
    if p >= 0.1:
        return f"{p:.2f}"
    if p >= 0.001:
        return f"{p:.3f}"
    mantissa, power = f"{p:.1e}".split("e")
    return f"{mantissa} × 10$^{{−{abs(int(power))}}}$"


def pvalue(p):
    return f"$P$ = {number(p)}"


def stars(p):
    return " ***" if p < 0.001 else " **" if p < 0.01 else " *" if p < 0.05 else ""


def minus(text):
    return text.replace("-", "−")


def cell(ax, x, y, text, **kw):
    """Text of a table row beside the axes, on the baseline of the row at y."""
    text += "" if "$" in text else "$\\,$"  # one text engine for all cells keeps the baselines level
    ax.annotate(
        text,
        (x, y),
        xycoords=ax.get_yaxis_transform(),
        xytext=(0, -0.36 * SMALL),
        textcoords="offset points",
        va="baseline",
        fontsize=SMALL,
        annotation_clip=False,
        **kw,
    )


def head(ax, x, text):
    text += "" if "$" in text else "$\\,$"
    ax.annotate(
        text,
        (x, 1),
        xycoords="axes fraction",
        xytext=(0, 3),
        textcoords="offset points",
        va="baseline",
        fontsize=SMALL,
        annotation_clip=False,
    )


def save(fig, out, folder, name):
    (out / folder).mkdir(parents=True, exist_ok=True)
    fig.savefig(out / folder / f"{name}.pdf", transparent=True, metadata={"CreationDate": None})
    plt.close(fig)


def fig01(out):
    data = load("scores")
    for name, cohort, tail in (("a_TCGA", "TCGA", ", held-out folds"), ("b_CPTAC", "CPTAC", ", external")):
        d = data[data.cohort == cohort]
        rho, p = stats.spearmanr(d.RNA_score, d.HE_score)
        fig, ax = canvas(60, 54, 12, 10, 45, 38)
        ax.scatter(d.RNA_score, d.HE_score, s=5, color="#6E7B8B", alpha=0.6, lw=0)
        ends = np.array([d.RNA_score.min(), d.RNA_score.max()])
        ax.plot(ends, np.polyval(np.polyfit(d.RNA_score, d.HE_score, 1), ends), color="#222222", lw=0.9)
        ax.set_xlim(-0.85, 0.95)
        ax.set_ylim(-0.19, 0.32)
        ax.set_xticks([-0.5, 0, 0.5])
        ax.set_yticks([-0.1, 0, 0.1, 0.2, 0.3])
        ax.set_title(f"{TITLE[cohort]}{tail} ($n$ = {len(d)})")
        ax.set_xlabel("RNA five-gene score")
        ax.set_ylabel("H&E five-gene score")
        ax.text(
            0.03,
            0.985,
            f"Spearman $\\rho$ = {rho:.2f}\n{pvalue(p)}{stars(p)}",
            transform=ax.transAxes,
            va="top",
            fontsize=SMALL,
        )
        note("01", cohort, n=len(d), rho=rho, P=p)
        save(fig, out, "01_score_correlation", name)


def fig02(out):
    data = load("scores")
    fig, ax = canvas(84, 56, 14, 7, 68, 47)
    for shift, cohort, tail in ((-0.19, "TCGA", ", held-out folds"), (0.19, "CPTAC", ", external")):
        d = data[data.cohort == cohort]
        fit = [stats.spearmanr(d["RNA_" + g], d["HE_" + g]) for g in GENES]
        rho = np.array([f[0] for f in fit])
        x = np.arange(5) + shift
        ax.bar(x, rho, 0.36, color=COHORT[cohort], label=f"{TITLE[cohort]}{tail} ($n$ = {len(d)})")
        for a, r in zip(x, rho):
            ax.text(
                a,
                r + 0.012 * np.sign(r),
                minus(f"{r:.2f}"),
                ha="center",
                va="bottom" if r > 0 else "top",
                fontsize=SMALL,
            )
        for g, (r, p) in zip(GENES, fit):
            note("02", f"{cohort} {g}", n=len(d), rho=r, P=p)
    ax.axhline(0, color="#222222", lw=0.6)
    ax.set_xlim(-0.55, 4.55)
    ax.set_ylim(-0.2, 0.76)
    ax.set_yticks([-0.2, 0, 0.2, 0.4, 0.6])
    ax.set_xticks(range(5), GENES, fontstyle="italic", fontsize=LARGE)
    ax.set_ylabel("Spearman $\\rho$, predicted versus measured")
    ax.legend(loc="upper left", handlelength=1.1, handleheight=0.8, borderaxespad=0, labelspacing=0.35)
    save(fig, out, "02_gene_accuracy", "a_five_genes")


def kaplan_meier(figure, out, folder, name, endpoint, column, levels, text):
    d = load("survival").query("endpoint == @endpoint")
    title, label, end, step = ENDPOINTS[endpoint]
    low = 14.5 + 3.3 * len(levels)
    fig, ax = canvas(64, low + 45, 13, low, 48, 35)
    ticks, base, lines = np.arange(0, end + 1, step), -0.37, []
    for i, level in enumerate(levels):
        g = d[d[column] == level]
        months, event = g.months.to_numpy(), g.event.to_numpy()
        times, surv = survival_curve(months, event)
        lines += ax.step(
            np.r_[0, times, months.max()],
            100 * np.r_[1, surv, surv[-1]],
            where="post",
            color=LEVEL[level],
            lw=1.1,
        )
        censored = months[event == 0]
        ax.plot(
            censored,
            100 * np.r_[1, surv][np.searchsorted(times, censored, side="right")],
            "|",
            color=LEVEL[level],
            ms=3,
            mew=0.5,
            alpha=0.7,
        )
        ax.text(
            -0.09,
            base - 0.095 * i,
            level,
            transform=ax.transAxes,
            color=LEVEL[level],
            ha="right",
            va="center",
            fontsize=SMALL,
        )
        for t in ticks:
            ax.text(
                t,
                base - 0.095 * i,
                (months >= t).sum(),
                transform=ax.get_xaxis_transform(),
                color=LEVEL[level],
                ha="center",
                va="center",
                fontsize=SMALL,
            )
        note(figure, f"{endpoint}, {level}", n=len(g), events=event.sum())
    ax.text(-0.09, base + 0.09, "At risk", transform=ax.transAxes, ha="right", va="center", fontsize=SMALL)
    ax.text(0.03, 0.03, text(d), transform=ax.transAxes, va="bottom", fontsize=SMALL, linespacing=1.35)
    ax.set_xlim(0, end)
    ax.set_ylim(0, 102)
    ax.set_xticks(ticks)
    ax.set_yticks(range(0, 101, 20))
    ax.set_xlabel("Time (months)")
    ax.set_ylabel(label)
    ax.set_title(f"{title} ($n$ = {len(d)}, {d.event.sum()} events)", pad=13)
    ax.legend(
        lines,
        [f"{v} score" for v in levels],
        loc="lower left",
        bbox_to_anchor=(-0.02, 0.99),
        ncol=3,
        handlelength=1.3,
        handletextpad=0.5,
        columnspacing=1.2,
        borderaxespad=0.2,
    )
    save(fig, out, folder, name)


def tertile_panels(figure, out, folder, panels):
    scale = load("cutoffs_and_scales").set_index("cohort").HE_SD

    def text(d):
        endpoint, months, event = d.endpoint.iloc[0], d.months.to_numpy(), d.event.to_numpy()
        hr, low, high, p = cox(months, event, d.HE_score / scale[d.cohort.iloc[0]])
        q = logrank(months, event, d.tertile.to_numpy())
        note(
            figure,
            endpoint,
            n=len(d),
            events=event.sum(),
            HR_per_SD=hr,
            CI_low=low,
            CI_high=high,
            P=p,
            logrank_P=q,
        )
        return f"HR per SD = {hr:.2f} (95% CI {low:.2f}–{high:.2f})\nCox {pvalue(p)}; log-rank {pvalue(q)}"

    for name, endpoint in panels:
        kaplan_meier(figure, out, folder, name, endpoint, "tertile", TERTILES, text)


def two_group_panels(figure, out, folder, panels):
    adjusted = load("cutoffs_and_scales").set_index("cohort").adjusted_P["TCGA"]

    def text(d):
        endpoint, months, event = d.endpoint.iloc[0], d.months.to_numpy(), d.event.to_numpy()
        hr, low, high, _ = cox(months, event, d.group == "High")
        q = logrank(months, event, d.group.to_numpy())
        note(figure, endpoint, n=len(d), events=event.sum(), HR=hr, CI_low=low, CI_high=high, logrank_P=q)
        lines = f"HR = {hr:.2f} (95% CI {low:.2f}–{high:.2f})\nLog-rank {pvalue(q)}"
        return lines + (
            f"\nCut-point-adjusted {pvalue(adjusted)}" if endpoint == "TCGA overall survival" else ""
        )

    for name, endpoint in panels:
        kaplan_meier(figure, out, folder, name, endpoint, "group", ["Low", "High"], text)


OVERALL = [("a_TCGA", "TCGA overall survival"), ("b_CPTAC", "CPTAC overall survival")]
PROGRESSION = [
    ("a_TCGA_M0", "TCGA M0 progression-free interval"),
    ("b_CPTAC_stage_I_III", "CPTAC stage I-III progression"),
]


def fig03(out):
    tertile_panels("03", out, "03_survival_tertiles", OVERALL)


def fig04(out):
    tertile_panels("04", out, "04_progression_tertiles", PROGRESSION)


def fig05(out):
    data, scale = load("survival"), load("cutoffs_and_scales").set_index("cohort").HE_SD
    names = [
        "TCGA-KIRC, overall survival",
        "CPTAC, overall survival",
        "TCGA-KIRC M0, progression-free interval",
        "CPTAC stage I–III, progression",
    ]
    fig, ax = canvas(140, 62, 48, 15, 47, 41)
    for i, endpoint in enumerate(ENDPOINTS):
        d = data[data.endpoint == endpoint]
        months, event = d.months.to_numpy(), d.event.to_numpy()
        for y, label, x, marker, color, face in (
            (
                3 - i + 0.17,
                "H&E five-gene score",
                d.HE_score / scale[d.cohort.iloc[0]],
                "o",
                "#222222",
                "#222222",
            ),
            (3 - i - 0.17, "RNA five-gene score", d.RNA_score_per_SD, "s", "#555555", "white"),
        ):
            hr, low, high, p = cox(months, event, x)
            ax.plot([low, high], [y, y], color=color, lw=0.9)
            ax.plot(
                hr,
                y,
                marker,
                ms=4.2,
                mew=0.9,
                mfc=face,
                mec=color,
                ls="none",
                label=label if i == 0 else None,
            )
            cell(ax, 1.06, y, f"{hr:.2f} ({low:.2f}–{high:.2f})")
            cell(ax, 1.60, y, number(p))
            note(
                "05",
                f"{endpoint}, {label[:3]}",
                n=len(d),
                events=event.sum(),
                HR_per_SD=hr,
                CI_low=low,
                CI_high=high,
                P=p,
            )
        names[i] += f"\n$n$ = {len(d)}, {event.sum()} events"
    ax.axvline(1, color="#999999", lw=0.7, ls="--", zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(0.7, 2.8)
    ax.set_xticks([0.75, 1, 1.5, 2, 2.5], ["0.75", "1", "1.5", "2", "2.5"])
    ax.minorticks_off()
    ax.set_yticks(range(4), names[::-1])
    ax.set_ylim(-0.5, 3.5)
    ax.set_xlabel("Unadjusted hazard ratio per SD")
    head(ax, 1.06, "HR (95% CI)")
    head(ax, 1.60, "$P$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handletextpad=0.2, columnspacing=1.5)
    save(fig, out, "05_hazard_ratios", "a_HE_and_RNA")


def fig06(out):
    two_group_panels("06", out, "06_survival_two_groups", OVERALL)


def fig07(out):
    two_group_panels("07", out, "07_progression_two_groups", PROGRESSION)


def fig08(out):
    data = load("tide")
    for name, cohort, ylim in (("a_TCGA", "TCGA", (-3.1, 4.9)), ("b_CPTAC", "CPTAC", (-2.1, 3.7))):
        d = data[data.cohort == cohort]
        rho, p = stats.spearmanr(d.HE_score, d.TIDE)
        fig, ax = canvas(60, 60, 12, 16, 45, 38)
        for level, color in (("Non-responder", NONRESPONDER), ("Responder", RESPONDER)):
            g = d[d.TIDE_prediction == level]
            ax.scatter(
                g.HE_score, g.TIDE, s=5, color=color, alpha=0.75, lw=0, label=f"Predicted {level.lower()}"
            )
        ax.axhline(0, color="#777777", lw=0.6, ls="--", zorder=0)
        ax.set_ylim(*ylim)
        ax.set_xlim(-0.185, 0.245)
        ax.set_xticks([-0.1, 0, 0.1, 0.2])
        ax.set_title(f"{TITLE[cohort]} ($n$ = {len(d)})")
        ax.set_xlabel("H&E five-gene score")
        ax.set_ylabel("TIDE score")
        shown = f"{rho:.2f}" if abs(rho) >= 0.005 else f"{rho:.3f}"
        ax.text(
            0.98,
            0.985,
            f"Spearman $\\rho$ = {minus(shown)}\n{pvalue(p)}{stars(p)}",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=SMALL,
        )
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.42, -0.2),
            ncol=2,
            markerscale=1.6,
            handletextpad=-0.2,
            columnspacing=0.6,
        )
        note("08", cohort, n=len(d), rho=rho, P=p)
        save(fig, out, "08_TIDE_correlation", name)


def fig09(out):
    data, rng = load("tide"), np.random.default_rng(1)
    line = dict(color="#222222", lw=0.8)
    for name, cohort in (("a_TCGA", "TCGA"), ("b_CPTAC", "CPTAC")):
        d = data[data.cohort == cohort]
        groups = [d.HE_score[d.TIDE_prediction == v] for v in ("Non-responder", "Responder")]
        p = stats.mannwhitneyu(*groups).pvalue
        fig, ax = canvas(48, 60, 12, 14, 34, 41)
        for i, (g, color) in enumerate(zip(groups, (NONRESPONDER, RESPONDER))):
            ax.scatter(i + rng.uniform(-0.2, 0.2, len(g)), g, s=3, color=color, alpha=0.6, lw=0, zorder=1)
            ax.boxplot(
                [g],
                positions=[i],
                widths=0.5,
                showfliers=False,
                boxprops=line,
                whiskerprops=line,
                capprops=line,
                medianprops=dict(color="#222222", lw=1.2),
                zorder=2,
            )
        ax.plot([0, 0, 1, 1], [0.238, 0.248, 0.248, 0.238], **{**line, "lw": 0.7})
        ax.text(0.5, 0.254, pvalue(p), ha="center", va="bottom", fontsize=SMALL)
        ax.set_xlim(-0.55, 1.55)
        ax.set_ylim(-0.18, 0.29)
        ax.set_yticks([-0.1, 0, 0.1, 0.2])
        ax.set_xticks(
            [0, 1], [f"{v}\n$n$ = {len(g)}" for v, g in zip(("Non-responder", "Responder"), groups)]
        )
        ax.set_xlabel("TIDE prediction")
        ax.set_ylabel("H&E five-gene score")
        ax.set_title(TITLE[cohort])
        note(
            "09",
            cohort,
            n_nonresponder=len(groups[0]),
            n_responder=len(groups[1]),
            median_nonresponder=groups[0].median(),
            median_responder=groups[1].median(),
            P=p,
        )
        save(fig, out, "09_TIDE_prediction", name)


def stacked(figure, item, out, folder, name, counts, title, xlabel, colors, labels):
    """Share of patients by score tertile; counts has one row per tertile, responders first."""
    p = stats.chi2_contingency(counts, correction=False).pvalue
    total = counts.sum(1)
    share = 100 * counts[:, 0] / total
    fig, ax = canvas(50, 66, 11, 21, 37, 35)
    ax.bar(range(3), share, 0.62, color=colors[0], label=labels[0])
    ax.bar(range(3), 100 - share, 0.62, bottom=share, color=colors[1], label=labels[1])
    for i in range(3):
        ax.text(i, share[i] / 2, counts[i, 0], ha="center", va="center", color="white", fontsize=SMALL)
        ax.text(
            i, (share[i] + 100) / 2, counts[i, 1], ha="center", va="center", color="#222222", fontsize=SMALL
        )
        note(figure, f"{item}, {TERTILES[i]}", n=total[i], responders=counts[i, 0])
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(0, 100)
    ax.set_xticks(range(3), [f"{t}\n$n$ = {n}" for t, n in zip(TERTILES, total)])
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Patients (%)")
    ax.set_title(f"{title}\n$\\chi^2$ test, {pvalue(p)}")
    handles, names = ax.get_legend_handles_labels()
    ax.legend(
        handles[::-1],
        names[::-1],
        loc="upper left",
        bbox_to_anchor=(0, -0.33),
        handlelength=1.1,
        handleheight=0.8,
        labelspacing=0.35,
        borderaxespad=0,
    )
    note(figure, item, P=p)
    save(fig, out, folder, name)


def fig10(out):
    data = load("tide")
    for name, cohort in (("a_TCGA", "TCGA"), ("b_CPTAC", "CPTAC")):
        d = data[data.cohort == cohort]
        counts = (
            pd.crosstab(d.tertile, d.TIDE_prediction).loc[TERTILES, ["Responder", "Non-responder"]].to_numpy()
        )
        stacked(
            "10",
            cohort,
            out,
            "10_TIDE_response_by_tertile",
            name,
            counts,
            TITLE[cohort],
            "H&E five-gene score",
            (RESPONDER, NONRESPONDER),
            ("TIDE-predicted responder", "TIDE-predicted non-responder"),
        )


def fig11(out):
    d = load("nivolumab_response").pivot(index="tertile", columns="response", values="patients")
    counts = d.loc[TERTILES, ["CR or PR", "SD or PD"]].to_numpy()
    stacked(
        "11",
        "nivolumab",
        out,
        "11_nivolumab_response",
        "a_by_RNA_score",
        counts,
        f"Nivolumab-treated ($n$ = {counts.sum()})",
        "RNA five-gene score",
        ("#7B5EA7", NONRESPONDER),
        ("Complete or partial response", "Stable or progressive disease"),
    )


def fig12(out):
    d = load("trials")
    fig, ax = canvas(156, 70, 50, 10, 42, 55)
    y, places = 0.0, []
    for i, r in d.iterrows():
        if i % 2 == 0:
            y -= 1.0 if i == 0 else 2.0
            cell(ax, -1.17, y + 0.9, f"{r.trial}, {r.endpoint}", fontweight="bold")
            cell(ax, 2.06, y - 0.5, number(r.interaction_P))
            note(
                "12",
                f"{r.trial}, {r.endpoint}",
                interaction_HR=r.interaction_HR,
                interaction_P=r.interaction_P,
            )
        else:
            y -= 1.0
        color = "#B2452F" if r.immunotherapy else "#555555"
        ax.plot([r.CI_low, r.CI_high], [y, y], color=color, lw=0.9)
        ax.plot(
            r.HR,
            y,
            "o" if r.immunotherapy else "s",
            ms=4.2,
            mew=0.9,
            mfc=color if r.immunotherapy else "white",
            mec=color,
        )
        cell(ax, -0.04, y, f"{r.arm} ($n$ = {r.patients}, {r.events} events)", ha="right")
        cell(ax, 1.06, y, f"{r.HR:.2f} ({r.CI_low:.2f}–{r.CI_high:.2f})")
        cell(ax, 1.64, y, number(r.P))
        places.append(y)
        note(
            "12",
            f"{r.trial}, {r.endpoint}, {r.arm}",
            n=r.patients,
            events=r.events,
            HR_per_SD=r.HR,
            CI_low=r.CI_low,
            CI_high=r.CI_high,
            P=r.P,
        )
    ax.axvline(1, color="#999999", lw=0.7, ls="--", zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(0.65, 2.1)
    ax.set_xticks([0.75, 1, 1.5, 2], ["0.75", "1", "1.5", "2"])
    ax.minorticks_off()
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylim(min(places) - 0.6, 0.5)
    ax.set_xlabel("Unadjusted hazard ratio per SD of RNA five-gene score")
    head(ax, 1.06, "HR (95% CI)")
    head(ax, 1.64, "$P$")
    head(ax, 2.06, "$P$ for interaction")
    save(fig, out, "12_trial_hazard_ratios", "a_trial_arms")


def local_map(d, smooth_mm=0.2, fine=8):
    """Smooth the scored tiles for display, sigma 0.2 mm. Returns the image and its extent in mm."""
    size = d.size_mm.iloc[0]
    col, row = (np.rint(v / size).astype(int) for v in (d.x_mm - d.x_mm.min(), d.y_mm - d.y_mm.min()))
    grid = np.full((row.max() + 1, col.max() + 1), np.nan)
    grid[row, col] = d.local_score
    dense = np.kron(grid, np.ones((fine, fine)))
    kept, sigma = np.isfinite(dense), fine * smooth_mm / size
    blur = gaussian_filter(np.where(kept, dense, 0), sigma) / np.maximum(
        gaussian_filter(kept.astype(float), sigma), 1e-6
    )
    tissue = np.zeros(grid.shape, bool)
    tissue[row, col] = (d.tissue != "background").to_numpy()
    return (
        np.where(kept, blur, np.nan),
        np.kron(tissue, np.ones((fine, fine), bool)) & ~kept,
        size * grid.shape[1],
        size * grid.shape[0],
    )


def fig13(out):
    folder, tiles = "13_local_scores", load("local_scores")
    for name, slide in (
        ("a_TCGA_high", "TCGA high"),
        ("b_TCGA_low", "TCGA low"),
        ("c_CPTAC_high", "CPTAC high"),
        ("d_CPTAC_low", "CPTAC low"),
    ):
        d = tiles[tiles.slide == slide].reset_index(drop=True)
        score, rest, w, h = local_map(d)
        scale = 42 / max(w, h)
        fig, ax = canvas(w * scale + 4, h * scale + 9, 2, 5, w * scale, h * scale)
        rgba = LOCAL(Normalize(-0.2, 0.2)(np.nan_to_num(score)))
        rgba[rest] = matplotlib.colors.to_rgba("#D0D0D0")
        rgba[~rest & np.isnan(score)] = 0
        ax.imshow(rgba, extent=(0, w, h, 0), interpolation="none")
        s = d[d.shown.notna()]
        half = d.size_mm.iloc[0] / 2
        ax.plot(
            s.x_mm - d.x_mm.min() + half,
            s.y_mm - d.y_mm.min() + half,
            "s",
            ms=3.2,
            mfc="none",
            mec="black",
            mew=0.8,
            clip_on=False,
        )
        bar = 5 if w > 16 else 2
        ax.plot([0, bar], [h * 1.03] * 2, color="black", lw=1.2, solid_capstyle="butt", clip_on=False)
        ax.text(bar + 0.02 * w, h * 1.03, f"{bar} mm", va="center", fontsize=SMALL)
        ax.set_xlim(0, w)
        ax.set_ylim(h, 0)
        ax.axis("off")
        ax.set_title(slide.replace("high", "high score").replace("low", "low score"))
        note("13", slide, tiles=len(d), scored=d.local_score.notna().sum(), median=d.local_score.median())
        save(fig, out, folder, name)
    colour_key(out, folder)
    composition(out, folder)
    by_tissue(out, folder)


def colour_key(out, folder):
    fig, ax = canvas(74, 12, 6, 6, 26, 2)
    edges = np.linspace(-0.2, 0.2, 65)
    for low, high in zip(edges[:-1], edges[1:]):  # overlapping spans leave no seams
        ax.axvspan(low, 0.2, color=LOCAL((low + high) / 2 / 0.4 + 0.5), lw=0)
    ax.set_xlim(-0.2, 0.2)
    ax.set_yticks([])
    ax.set_xticks([-0.2, 0, 0.2], ["−0.2", "0", "0.2"])
    ax.spines[:].set_visible(False)
    ax.set_title("Local five-gene score", fontsize=SMALL, pad=2)
    key = fig.add_axes([38 / 74, 0, 36 / 74, 1])
    key.set_xlim(0, 36)
    key.set_ylim(0, 12)
    key.axis("off")
    key.add_patch(plt.Rectangle((0, 6), 3, 2, color="#D0D0D0", lw=0))
    key.text(4, 7, "Not scored", va="center", fontsize=SMALL)
    key.plot(19, 7, "s", ms=3.2, mfc="none", mec="black", mew=0.8)
    key.text(21, 7, "Tile shown", va="center", fontsize=SMALL)
    save(fig, out, folder, "e_colour_key")


def composition(out, folder):
    data, rng = load("eosinophilic_fraction"), np.random.default_rng(20261210)
    fig, ax = canvas(52, 56, 11, 10, 32, 38)
    for cohort, shift, marker in (("CPTAC", 0.05, "s"), ("TCGA", -0.05, "o")):
        d, rows = data[data.cohort == cohort], []
        for level in TERTILES:
            v = 100 * d.eosinophilic_fraction[d.tertile == level].to_numpy()
            draws = rng.choice(v, (4000, len(v))).mean(1)
            rows.append((v.mean(), *np.quantile(draws, [0.025, 0.975])))
            note(
                "13",
                f"eosinophilic tiles, {cohort} {level}",
                n=len(v),
                mean_percent=v.mean(),
                CI_low=rows[-1][1],
                CI_high=rows[-1][2],
            )
        mean, low, high = np.array(rows).T
        ax.errorbar(
            np.arange(3) + shift,
            mean,
            [mean - low, high - mean],
            color=COHORT[cohort],
            marker=marker,
            ms=3.6,
            lw=1.1,
            elinewidth=0.8,
            clip_on=False,
            zorder=3,
        )
        ax.text(2.2, mean[2], cohort, color=COHORT[cohort], va="center", fontsize=SMALL)
        rho, p = stats.spearmanr(d.HE_score, d.eosinophilic_fraction)
        note("13", f"score and eosinophilic share, {cohort}", n=len(d), rho=rho, P=p)
    ax.set_xlim(-0.3, 2.5)
    ax.set_ylim(0, 52)
    ax.set_xticks(range(3), TERTILES)
    ax.set_yticks(range(0, 51, 10))
    ax.set_xlabel("H&E five-gene score")
    ax.set_ylabel("Eosinophilic tiles (%)")
    ax.set_title("More eosinophilic tiles\nin high-score tumours")
    save(fig, out, folder, "f_eosinophilic_by_tertile")


def by_tissue(out, folder):
    data = load("scores_by_tissue")
    fig, ax = canvas(52, 56, 12, 10, 38, 38)
    for cohort, marker, alpha in (("TCGA", "o", 0.6), ("CPTAC", "s", 0.9)):
        d = data[data.cohort == cohort]
        ax.scatter(
            d.clear_cell_score,
            d.eosinophilic_score,
            s=7,
            marker=marker,
            color=COHORT[cohort],
            alpha=alpha,
            lw=0,
            label=cohort,
        )
        gap = d.eosinophilic_score - d.clear_cell_score
        note(
            "13",
            f"score by tissue, {cohort}",
            n=len(d),
            eosinophilic_higher=(gap > 0).sum(),
            median_difference=gap.median(),
        )
    ax.plot([-0.2, 0.28], [-0.2, 0.28], color="#999999", lw=0.7, ls="--", zorder=0)
    ax.set_xlim(-0.2, 0.28)
    ax.set_ylim(-0.2, 0.28)
    ax.set_xticks([-0.2, 0, 0.2], ["−0.2", "0", "0.2"])
    ax.set_yticks([-0.2, 0, 0.2], ["−0.2", "0", "0.2"])
    ax.set_xlabel("Score in clear-cell tiles")
    ax.set_ylabel("Score in eosinophilic tiles")
    ax.legend(loc="lower right", handletextpad=0, markerscale=1.4, borderaxespad=0.2, labelspacing=0.3)
    ax.set_title("Eosinophilic tiles score\nhigher within a tumour")
    save(fig, out, folder, "g_score_by_tissue")


FIGURES = {f"{i:02d}": globals()[f"fig{i:02d}"] for i in range(1, 14)}


def main():
    if len(sys.argv) < 2 or not set(sys.argv[2:]) <= set(FIGURES):
        sys.exit(__doc__)
    out = Path(sys.argv[1])
    for key in sys.argv[2:] or FIGURES:
        FIGURES[key](out)
    pd.DataFrame(RECORD).to_csv(out / "statistics.tsv", sep="\t", index=False)
    print(f"{len(RECORD)} statistics written to {out / 'statistics.tsv'}")


if __name__ == "__main__":
    main()
