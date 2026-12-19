"""Figures 1-6 of the manuscript from saved outputs only. Figures 1-4 follow src/p5i_figures.py with revised annotations; Figures 5-6 present the exploratory investigation (investigation/results).
Run: python -I final/final_figures.py   (palette: #0072B2 no-light history, #D55E00 previous light, #009E73 thalamus, #CC79A7 ALM)"""
import os, sys, json
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
R = os.path.join(HERE, "..", "results"); INV = os.path.join(HERE, "..", "investigation", "results"); FIG = os.path.join(HERE, "figures"); os.makedirs(FIG, exist_ok=True)
BLUE, VERM, GRAY, LGRAY, INK = "#0072B2", "#D55E00", "#6B6B6B", "#D9D9D9", "#222222"
THAL, ALMC = "#009E73", "#CC79A7"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 7.5, "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "pdf.fonttype": 42})
def jl(p): return json.load(open(os.path.join(R, p)))
def tsv(p): return pd.read_csv(os.path.join(R, p), sep="\t")
def letter(ax, s): ax.text(-0.02, 1.06, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
def save(fig, name):
    kw = dict(bbox_inches="tight", pad_inches=0.08); fig.savefig(os.path.join(FIG, name + ".pdf"), **kw); fig.savefig(os.path.join(FIG, name + ".png"), dpi=300, **kw); plt.close(fig)

animals = sorted(tsv("pairs/pair_counts_by_animal.tsv").subject_id.tolist()); lab = {a: f"A{i+1}" for i, a in enumerate(animals)}
json.dump(lab, open(os.path.join(R, "animal_labels.json"), "w"), indent=1)

# ============================================================ Figure 1
def fig1():
    fig = plt.figure(figsize=(7.2, 5.4)); gs = fig.add_gridspec(2, 2, height_ratios=[0.75, 1.25], width_ratios=[1.0, 1.25], hspace=0.22, wspace=0.12)
    ax = fig.add_subplot(gs[0, :]); letter(ax, "A"); ax.set_xlim(-1.9, 2.9); ax.set_ylim(-0.1, 2.2); ax.axis("off")
    def trial(y, light, title, nc=False, target=False):
        ax.add_patch(Rectangle((-1.3, y), 1.3, 0.34, fc="#EDEDED", ec="none")); ax.add_patch(Rectangle((0, y), 1.3, 0.34, fc="#CFE3F1", ec="none"))
        ax.add_patch(Rectangle((1.3, y), 0.1, 0.34, fc=GRAY, ec="none")); ax.add_patch(Rectangle((1.4, y), 1.2, 0.34, fc="#F2F2F2", ec="none"))
        ax.text(-0.65, y + 0.17, "sample", ha="center", va="center", fontsize=7); ax.text(0.65, y + 0.17, "delay", ha="center", va="center", fontsize=7); ax.text(2.0, y + 0.17, "response", ha="center", va="center", fontsize=7)
        ax.text(-1.4, y + 0.17, title, ha="right", va="center", fontsize=7.5, fontweight="bold")
        if light:
            ax.add_patch(Rectangle((0, y + 0.40), 1.3, 0.12, fc=VERM, ec="none")); ax.text(0.65, y + 0.58, "left-ALM light (nominal onset: pole withdrawal)", ha="center", fontsize=6.5, color=INK)
        if nc: ax.add_patch(Rectangle((-1.0, y - 0.10), 0.9, 0.07, fc=GRAY, ec="none")); ax.text(-0.55, y - 0.24, "negative-control window", ha="center", fontsize=6.3, color=INK)
        if target: ax.add_patch(Rectangle((0.65, y - 0.10), 0.6, 0.07, fc=BLUE, ec="none")); ax.text(0.95, y - 0.24, "measurement window W1", ha="center", fontsize=6.3, color=INK)
    trial(1.45, True, "trial t\u22121", nc=True); trial(0.45, False, "trial t (target)", target=True)
    ax.annotate("", xy=(2.8, 0.62), xytext=(2.8, 1.62), arrowprops=dict(arrowstyle="->", lw=0.7, color=GRAY)); ax.text(2.82, 1.12, "next\ntrial", fontsize=6.5, va="center", color=INK)
    ax.text(-1.3, -0.05, "Interval between trials not drawn to scale. Dark segment: go cue (about 1.3 s after pole withdrawal).", fontsize=6.3, color=GRAY, ha="left", va="top")
    ax = fig.add_subplot(gs[1, 0]); letter(ax, "B"); ax.set_xlim(0, 10); ax.set_ylim(0, 6); ax.axis("off")
    def sq(x, y, kind):
        fc = {"L": VERM, "N": "white", "T": "white"}[kind]; ec = {"L": VERM, "N": GRAY, "T": BLUE}[kind]
        ax.add_patch(Rectangle((x, y), 0.9, 0.9, fc=fc, ec=ec, lw=1.4)); ax.text(x + 0.45, y + 0.45, {"L": "L", "N": "N", "T": "N"}[kind], ha="center", va="center", fontsize=8, color="white" if kind == "L" else INK)
    ax.text(0.0, 5.55, "History classes (trials t\u22122, t\u22121, t)", fontsize=8, fontweight="bold")
    for name, k2, k1, y in (("PL\nprevious light", "N", "L", 3.9), ("PN\nprevious no-light", "N", "N", 2.5)):
        ax.text(0.0, y + 0.45, name, va="center", fontsize=7.2, color=VERM if k1 == "L" else BLUE, fontweight="bold", linespacing=1.15)
        sq(4.7, y, k2); sq(5.9, y, k1); sq(7.1, y, "T")
    ax.text(5.15, 2.15, "t\u22122", fontsize=6.8, ha="center"); ax.text(6.35, 2.15, "t\u22121", fontsize=6.8, ha="center"); ax.text(7.55, 2.15, "t", fontsize=6.8, ha="center")
    ax.text(0.0, 0.9, "L, light; N, no light. Trials are consecutive and performed.\nLight never follows light; light trials are almost\nalways 3\u20136 trials apart.", fontsize=6.6, va="center", color=INK)
    ax = fig.add_subplot(gs[1, 1]); letter(ax, "C"); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(-0.4, 10.2)
    def box(x, y, w, h, a, b):
        ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.15", fc="#F7F7F7", ec=GRAY, lw=0.6))
        ax.text(x + 0.2, y + h / 2 - 0.32, a, fontsize=6.3, va="center", fontweight="bold", linespacing=1.15)
        ax.text(x + 0.2, y + h / 2 - 0.62, b, fontsize=5.9, va="top", color=GRAY, linespacing=1.2)
    top = [("137 extracellular files, 24 animals", "DANDI 000009, version 0.220126.1903"), ("72 files, 13 animals: left-thalamus recording", "789 units"),
           ("40 sessions, 7 animals: left-ALM light (Ai32 \u00d7 PV-Cre)", "451 units (390 wide-spiking)")]
    for i, (a_, b_) in enumerate(top):
        y = 9.55 - i * 1.5; box(0.1, y, 9.8, 1.15, a_, b_)
        ax.annotate("", xy=(5, y - 0.93), xytext=(5, y - 0.58), arrowprops=dict(arrowstyle="->", lw=0.6, color=GRAY))
    ax.plot([1.65, 8.35], [5.75, 5.75], color=GRAY, lw=0.6); ax.plot([5, 5], [6.0, 5.75], color=GRAY, lw=0.6)
    for xc in (1.65, 5.0, 8.35): ax.annotate("", xy=(xc, 5.45), xytext=(xc, 5.75), arrowprops=dict(arrowstyle="->", lw=0.6, color=GRAY))
    box(0.1, 4.2, 3.1, 2.5, "5,825 history triples", "all 40 sessions\n2,033 previous light,\n3,792 no light")
    box(3.45, 4.2, 3.1, 2.5, "38 sessions scored", "\u22653 units with\n\u22651 spike/s in window\n(375 units)\n4,847 targets")
    box(6.8, 4.2, 3.1, 2.5, "Next-row analysis", "next scheduled row,\nincluding rows not\nperformed")
    for xc in (1.65, 5.0): ax.annotate("", xy=(xc, 2.3), xytext=(xc, 2.93), arrowprops=dict(arrowstyle="->", lw=0.6, color=GRAY))
    box(0.1, 1.05, 3.1, 2.5, "Behaviour, balance", "all 5,825 triples")
    box(3.45, 1.05, 3.1, 2.5, "Primary contrast", "37 sessions;\n1,664 PL, 3,161 PN\ntargets")
    save(fig, "Fig1_design_cohort")

# ============================================================ Figure 2
def fig2():
    tc = tsv("benchmark/same_trial_timecourse.tsv"); U = tsv("benchmark/same_trial_units_20_120ms.tsv"); beh = tsv("benchmark/same_trial_behaviour_animals.tsv"); pc = tsv("pairs/pair_counts_by_animal.tsv")
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.4)); plt.subplots_adjust(hspace=0.5, wspace=0.34)
    ax = axs[0, 0]; letter(ax, "A")
    for a in animals: ax.plot(tc.t, tc[f"ratio_{a}"], color=LGRAY, lw=0.7)
    se = tc.ratio_se.values; ax.fill_between(tc.t, tc.ratio_mean - 2.447 * se, tc.ratio_mean + 2.447 * se, color=VERM, alpha=0.15, lw=0); ax.plot(tc.t, tc.ratio_mean, color=VERM, lw=1.6)
    ax.axhline(1, color=GRAY, lw=0.5, ls=":"); ax.axvline(0, color=INK, lw=0.5); ax.axhline(0.25, color=GRAY, lw=0.8, ls="--"); ax.text(1.28, 0.27, "source: 0.25 of control, 20\u2013120 ms after the actual\nphotostimulus onset (units near the centre)", ha="right", va="bottom", fontsize=6.0, color=GRAY)
    ax.text(0.22, 1.57, "analysis window: 20\u2013120 ms after nominal onset", fontsize=6.0, color=VERM, ha="left", va="top"); ax.text(0.22, 1.43, "exploratory window shifted by 72 ms\n(onset delay seen in one intracellular file)", fontsize=6.0, color=BLUE, ha="left", va="top")
    ax.axvspan(0.02, 0.12, color=VERM, alpha=0.18, lw=0); ax.axvspan(0.092, 0.192, color=BLUE, alpha=0.10, lw=0); ax.set_ylim(0, 1.6); ax.set_xlim(-0.3, 1.3); ax.set_xlabel("Time from nominal onset (pole withdrawal, s)"); ax.set_ylabel("Rate on light / no-light trials")
    ax = axs[0, 1]; letter(ax, "B")
    r = (U.rate_L / U.rate_N)[U.rate_N > 0].clip(upper=2.5); ax.hist(r, bins=np.arange(0, 2.55, 0.1), color=VERM, alpha=0.75, edgecolor="white", lw=0.4)
    ax.axvline(1, color=GRAY, lw=0.6, ls=":"); ax.axvline(0.25, color=GRAY, lw=0.8, ls="--"); ax.text(0.27, ax.get_ylim()[1] * 0.97, "0.25", fontsize=6.2, color=GRAY, va="top"); ax.set_xlabel("Unit rate ratio, light / no-light [20\u2013120 ms]"); ax.set_ylabel("Wide-spiking units")
    n_lower, n = int((U.rate_L < U.rate_N).sum()), len(U); sig = int(((U.p < 0.05) & (U.rate_L < U.rate_N)).sum())
    ax.text(2.45, ax.get_ylim()[1] * 0.92, f"{n_lower}/{n} units lower\n{sig}/{n} nominally lower (Welch)\nratio of means {U.rate_L.mean()/U.rate_N.mean():.2f}\nagreement criterion (\u226585% lower): not met", ha="right", va="top", fontsize=6.4, color=INK, bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    ax = axs[1, 0]; letter(ax, "C")
    for k, (ins, name) in enumerate((("L", "ipsilateral\n(lick left)"), ("R", "contralateral\n(lick right)"))):
        d = beh[beh.instr == ins]
        for _, row in d.iterrows(): ax.plot([k - 0.15, k + 0.15], [row.N, row.L], color=LGRAY, lw=0.7, marker="o", ms=2.5, mfc=LGRAY, mec=LGRAY)
        ax.plot([k - 0.15, k + 0.15], [d.N.mean(), d.L.mean()], color=VERM, lw=1.8, marker="o", ms=4, mfc=VERM, mec=VERM)
        ax.text(k, 0.02, name, ha="center", va="bottom", fontsize=6.5)
    ax.set_xlim(-0.5, 1.5); ax.set_ylim(0, 1); ax.set_xticks([-0.15, 0.15, 0.85, 1.15]); ax.set_xticklabels(["N", "L", "N", "L"]); ax.set_ylabel("Performance"); ax.tick_params(axis="x", length=0)
    ax = axs[1, 1]; letter(ax, "D")
    ys = np.arange(len(animals))[::-1]
    for y, a in zip(ys, animals):
        row = pc[pc.subject_id == a].iloc[0]; ax.barh(y + 0.18, row.PL, height=0.32, color=VERM); ax.barh(y - 0.18, row.PN, height=0.32, color=BLUE)
        ax.text(row.PL + 10, y + 0.18, f"{int(row.PL)}", va="center", fontsize=6.2); ax.text(row.PN + 10, y - 0.18, f"{int(row.PN)}", va="center", fontsize=6.2)
    ax.set_yticks(ys); ax.set_yticklabels([f"{lab[a]} ({int(pc[pc.subject_id==a].sessions.iloc[0])} sess.)" for a in animals]); ax.set_xlabel("Valid history triples"); ax.set_xlim(0, 1050)
    ax.text(1040, ys[0] + 0.55, "previous light", color=VERM, ha="right", fontsize=6.8, fontweight="bold"); ax.text(1040, ys[0] + 0.05, "previous no-light", color=BLUE, ha="right", fontsize=6.8, fontweight="bold")
    save(fig, "Fig2_benchmark_counts")

# ============================================================ Figure 3
def forest(ax, labels, est, lo, hi, color=INK, ypos=None, ms=3.2):
    ypos = np.arange(len(labels))[::-1] if ypos is None else ypos
    for y, e, l, h in zip(ypos, est, lo, hi):
        ax.plot([l, h], [y, y], color=color, lw=1.0); ax.plot(e, y, "o", color=color, ms=ms)
    ax.set_yticks(ypos); ax.set_yticklabels(labels)
def contrast_panel(ax, dfa, boot, cohort, color, title, sep):
    labs = [lab[a] for a in dfa.subject_id] + ["Cohort"]; est = list(dfa.delta) + [cohort["mean"]]; lo = list(boot.boot_lo) + [cohort["lo"]]; hi = list(boot.boot_hi) + [cohort["hi"]]
    y = np.arange(len(labs))[::-1]
    forest(ax, labs[:-1], est[:-1], lo[:-1], hi[:-1], GRAY, y[:-1]); ax.plot([lo[-1], hi[-1]], [y[-1], y[-1]], color=color, lw=2.0); ax.plot(est[-1], y[-1], "D", color=color, ms=4.5)
    ax.set_yticks(y); ax.set_yticklabels(labs); ax.axvline(0, color=INK, lw=0.6); ax.axvline(sep, color=GRAY, lw=0.8, ls="--"); ax.axvline(-sep, color=GRAY, lw=0.8, ls="--")
    ax.set_xlim(-0.8, 1.0); ax.set_xlabel("Previous light minus previous no-light:\ninstruction separation (training SD)"); ax.set_title(title, fontsize=6.8, loc="left", pad=4, color=INK)
    for yy, h in [(yy, h) for yy, h in zip(y[:-1], hi[:-1]) if h > 1.0]: ax.annotate("%.2f \u2192" % h, xy=(1.0, yy), xytext=(0.99, yy + 0.32), ha="right", fontsize=6.0, color=GRAY)
    ax.set_ylim(-0.7, len(labs) - 0.3)
def fig3():
    ps = jl("endpoint/primary_summary.json"); ab = tsv("endpoint/primary_animal_bootstrap.tsv"); ncs = jl("endpoint/negcontrol_summary.json")["scaled"]; nca = tsv("endpoint/negcontrol_animals.tsv")
    sens = tsv("endpoint/sensitivity_set.tsv"); e1 = ps["E1_scaled_SD"]
    V = tsv("respecified/variant_summary.tsv").set_index("variant").loc["cover_train_screen"]; ca = tsv("respecified/cover_train_screen_animals.tsv")
    BT = tsv("respecified/bootstrap_sensitivity.tsv"); bt = BT[(BT.label == "respecified_all") & (BT.block == 10)].set_index("subject_id").loc[ca.subject_id].reset_index()
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.4), gridspec_kw=dict(hspace=0.62, wspace=0.78, width_ratios=[1.1, 1.0]))
    ax = axs[0, 0]; letter(ax, "A"); contrast_panel(ax, ab.assign(delta=ab.delta), ab, dict(mean=e1["mean"], lo=e1["ci95_lo"], hi=e1["ci95_hi"]), VERM, "Primary analysis (prespecified)", e1["D_PN_mean"])
    ax.axvspan(-0.10, 0.10, color=BLUE, alpha=0.10, lw=0)
    ax = axs[0, 1]; letter(ax, "B"); contrast_panel(ax, ca, bt, dict(mean=V.E1_mean, lo=V.E1_ci95_lo, hi=V.E1_ci95_hi), "#8F8F8F", "Observed-window, training-only unit selection (post hoc, exploratory)", V.D_PN_mean)
    ax.axvspan(-0.10, 0.10, color=BLUE, alpha=0.10, lw=0)
    ax = axs[1, 0]; letter(ax, "C")
    labs2 = [lab[a] for a in nca.subject_id] + ["Cohort mean"]
    ax.plot(nca.delta, np.arange(len(nca))[::-1] + 1, "o", color=GRAY, ms=3.2); ax.axvspan(-0.10, 0.10, color=BLUE, alpha=0.10, lw=0); ax.plot([ncs["ci95_lo"], ncs["ci95_hi"]], [0, 0], color=BLUE, lw=2.0); ax.plot(ncs["mean"], 0, "D", color=BLUE, ms=4.5)
    ax.set_yticks(np.arange(len(labs2))[::-1]); ax.set_yticklabels(labs2); ax.axvline(0, color=INK, lw=0.6); ax.set_xlim(-1.0, 1.0)
    ax.set_xlabel("Same contrast in the sample epoch of t\u22121\n(before the light; own axis)"); ax.set_title("Negative control", fontsize=6.8, loc="left", pad=4)
    ax = axs[1, 1]; letter(ax, "D")
    S = sens.copy(); S = S[S.label.notna()].copy()
    NM = {"primary": "Primary (0.65\u20131.25 s)", "S1": "1. Window 0.30\u20131.25 s", "S2": "2. Window 0\u20130.6 s", "S3": "3. Window 0\u20131.25 s", "S4": "4. Wide units, no rate floor", "S5": "5. All spike-width classes", "S6": "6. Axis from all no-light trials",
          "S7": "7. Axis from correct trials", "S8": "8. Correct targets only", "S9": "9. Targets without early lick", "S10": "10. One-back class", "S11": "11. 10 temporal blocks", "S12": "12. Unshrunk axis", "S13": "13. Block-stratified",
          "S14": "14. Position-adjusted", "S15": "15. Sessions with \u22656 units", "S16": "16. Equal session weights"}
    S["k"] = S.label.str.split("_").str[0]; S["o"] = S.k.map(lambda k: 0 if k == "primary" else int(k[1:])); S = S.sort_values("o").reset_index(drop=True); names = [NM[k] for k in S.k]
    yy = np.arange(len(S))[::-1]; forest(ax, names, S["mean"], S.ci95_lo, S.ci95_hi, GRAY, yy, ms=2.8)
    ax.plot(S["mean"][0], yy[0], "o", color=VERM, ms=3.6); ax.plot([S.ci95_lo[0], S.ci95_hi[0]], [yy[0], yy[0]], color=VERM, lw=1.2)
    ax.axvline(0, color=INK, lw=0.6); ax.axvspan(-0.10, 0.10, color=BLUE, alpha=0.10, lw=0); ax.set_xlim(-0.6, 0.6); ax.set_xlabel("Cohort mean contrast (training SD), 95% t-interval"); ax.tick_params(axis="y", labelsize=6.2)
    ax.set_title("Protocol sensitivity analyses", fontsize=6.8, loc="left", pad=4)
    save(fig, "Fig3_coding_contrast")

# ============================================================ Figure 4
def fig_rate():
    nt = tsv("pairs/next_trial_timecourse.tsv"); cs = jl("pairs/checks_summary.json"); _rs = jl("respecified/respecified_summary.json"); e4a = pd.read_csv(os.path.join(R, "pairs/E4_animals_W1.tsv"), sep="\t")
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.8)); plt.subplots_adjust(hspace=0.5, wspace=0.62)
    ax = axs[0, 0]; letter(ax, "A")
    for a in animals: ax.plot(nt.t, nt[f"diff_{a}"], color=LGRAY, lw=0.7)
    ax.fill_between(nt.t, nt.diff_lo, nt.diff_hi, color=VERM, alpha=0.15, lw=0); ax.plot(nt.t, nt.diff_mean, color=VERM, lw=1.6); ax.axhline(0, color=INK, lw=0.5)
    ax.axvspan(0.65, 1.25, color=BLUE, alpha=0.10, lw=0, zorder=0); ax.set_xlabel("Time from pole withdrawal of trial t (s)"); ax.set_ylabel("Rate difference (spikes/s)"); ax.set_xlim(-0.3, 1.3)
    ax.text(0.95, ax.get_ylim()[0] * 0.92, "W1\n(measurement\nwindow)", color=BLUE, ha="center", fontsize=6.0); ax.set_title("prespecified rate calculation", fontsize=6.3, loc="left", pad=3, color=GRAY)
    ax = axs[0, 1]; letter(ax, "B")
    e4 = cs["E4"]; wins = [("W1_late_delay_0.65-1.25", "W1 (measurement\nwindow) 0.65-1.25 s"), ("S1_0.30-1.25", "0.30-1.25 s"), ("S2_early_0-0.6", "early delay\n0-0.6 s"), ("pre_trial_baseline_0.5s_before_pole_in_(after_intervention)", "0.5 s before\npole entry")]
    for k, (key, nm) in enumerate(wins):
        o = e4[key]; each = list(o["each"].values()); x = len(wins) - 1 - k
        ax.plot(np.full(len(each), x) + np.linspace(-0.12, 0.12, len(each)), each, "o", color=LGRAY, ms=2.6)
        ax.plot([o["diff_spikes_per_s"]["lo"], o["diff_spikes_per_s"]["hi"]], [x, x], lw=0, color=VERM)  # placeholder to keep legend order
    ax.cla(); letter(ax, "B")
    for k, (key, nm) in enumerate(wins):
        o = e4[key]; each = list(o["each"].values()); y = len(wins) - 1 - k; d = o["diff_spikes_per_s"]
        ax.plot(each, np.full(len(each), y) + np.linspace(-0.15, 0.15, len(each)), "o", color=LGRAY, ms=2.6); ax.plot([d["lo"], d["hi"]], [y, y], color=VERM, lw=2.0); ax.plot(d["mean"], y, "D", color=VERM, ms=4.2)
        ck = {"W1_late_delay_0.65-1.25": "cover_W1", "S1_0.30-1.25": "cover_w030_125", "S2_early_0-0.6": "cover_w0_06", "pre_trial_baseline_0.5s_before_pole_in_(after_intervention)": "cover_pre_pole"}[key]; dd = _rs["E4"][ck]["diff"]
        ax.plot([dd["lo"], dd["hi"]], [y - 0.24, y - 0.24], color=VERM, lw=1.0); ax.plot(dd["mean"], y - 0.24, "D", mfc="white", mec=VERM, color=VERM, ms=3.6)
    ax.set_title("filled: prespecified calculation; open: 5.25 s observation horizon", fontsize=5.6, loc="right", pad=3, color=GRAY)
    ax.axvline(0, color=INK, lw=0.6); ax.set_yticks(np.arange(len(wins))[::-1]); ax.set_yticklabels([w[1] for w in wins]); ax.set_xlabel("Rate difference, previous light minus no-light\n(spikes/s; animals grey, 95% t-interval)")
    ax = axs[1, 0]; letter(ax, "C")
    e5 = cs["E5"]; items = [("perf", "Accuracy, responded\ntrials (instr.-averaged)"), ("early", "Early-lick fraction"), ("noresp", "No-response fraction")]
    for k, (m, nm) in enumerate(items):
        y = len(items) - 1 - k; d = e5[m]["diff"]; each = list(e5[m]["each"].values())
        ax.plot(each, np.full(len(each), y) + np.linspace(-0.15, 0.15, len(each)), "o", color=LGRAY, ms=2.6); ax.plot([d["lo"], d["hi"]], [y, y], color=VERM, lw=2.0); ax.plot(d["mean"], y, "D", color=VERM, ms=4.2)
    ax.axvline(0, color=INK, lw=0.6); ax.set_yticks(np.arange(len(items))[::-1]); ax.set_yticklabels([i[1] for i in items]); ax.set_xlabel("Target trial, previous light minus no-light\n(animals grey, 95% t-interval)")
    ax.set_xlim(-0.12, 0.12)
    sel = cs["selection"]["p_next_row_performed"]; ax.set_title(f"Next no-light row performed: {sel['PL']:.3f} vs {sel['PN']:.3f}", fontsize=6.5, loc="left", pad=3)
    ax.set_ylim(-0.6, 2.6)
    ax = axs[1, 1]; letter(ax, "D")
    bal = cs["balance"]; rows = [("Trial position (fraction)", "frac_position", GRAY), ("t instruction = R", "target_instr_R_share", GRAY), ("t-1 instruction = R", "prev_instr_R_share", GRAY), ("t-2 early lick", "prev2_early_lick_share", GRAY),
                                 ("t-2 correct", "prev2_correct_share", GRAY), ("t-1 correct", "prev_correct_share_postlight", VERM), ("t-1 incorrect", "prev_incorrect_share_postlight", VERM), ("t-1 early lick", "prev_early_share_postlight", VERM)]
    for k, (nm, key, c) in enumerate(rows):
        y = len(rows) - 1 - k; d = bal[key]; unk = key == "target_instr_R_share"
        ax.plot([d["lo"], d["hi"]], [y, y], color=c, lw=1.6, ls="--" if unk else "-"); ax.plot(d["mean"], y, "o", color=c, ms=3.6, mfc="white" if unk else c)
    ax.axvline(0, color=INK, lw=0.6); ax.set_yticks(np.arange(len(rows))[::-1]); ax.set_yticklabels([r[0] for r in rows]); ax.set_xlabel("Difference, previous light minus no-light (share)")
    ax.text(0.21, 4.55, "solid grey: precede\nthe light", color=GRAY, fontsize=6.3, ha="right", va="center"); ax.text(0.21, 6.0, "dashed:\nassignment time\nunknown", color=GRAY, fontsize=6.3, ha="right", va="center"); ax.text(0.21, 2.45, "t-1 outcome status:\ntiming vs light not\nestablished;\ndescriptive", color=VERM, fontsize=6.3, ha="right", va="center"); ax.set_xlim(-0.22, 0.22)
    save(fig, "Fig6_rate_behaviour_selection")

# ============================================================ Figure 5 (exploratory investigation of the readout)
WORD = {"SMP1": "S1", "SMP2": "S2", "SMP3": "S3", "DLY1": "D1", "DLY2": "D2", "DLY3": "D3", "W1": "W1", "SMP_ALL": "S0\u20131.2", "DLY_ALL": "D0\u20131.2"}
ORDER = ["SMP1", "SMP2", "SMP3", "DLY1", "DLY2", "DLY3", "W1", "SMP_ALL", "DLY_ALL"]
def icsv(name): return pd.read_csv(os.path.join(INV, "summary", name), sep="\t")
def fig_readout():
    C = icsv("decoder_cohort.tsv"); A = icsv("decoder_animals.tsv"); CH = icsv("choice_cohort.tsv"); CHA = icsv("choice_cohort_alm.tsv")
    sel = lambda cohort, d, w: C[(C.cohort == cohort) & (C.evalset == "PN") & (C.support == "common") & (C.decoder == d) & (C.window == w)].iloc[0]
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.0)); plt.subplots_adjust(hspace=0.55, wspace=0.32)
    ax = axs[0, 0]; letter(ax, "A"); x = np.arange(len(ORDER))
    for cohort, col, off, nm in (("thal", THAL, -0.12, "thalamus"), ("alm", ALMC, 0.12, "left ALM")):
        m = [sel(cohort, "D0", w) for w in ORDER]
        ax.errorbar(x + off, [r["mean"] for r in m], yerr=[[r["mean"] - r.lo for r in m], [r.hi - r["mean"] for r in m]], fmt="o", color=col, ms=3.4, lw=1.0, capsize=1.5, label=nm)
    ax.axhline(0.5, color=INK, lw=0.5); ax.axhline(0.60, color=GRAY, lw=0.8, ls="--", label="stability criterion (0.60)")
    ax.set_xticks(x); ax.set_xticklabels([WORD[w] for w in ORDER], fontsize=6.0, rotation=45, ha="right"); ax.set_ylabel("Held-out AUC (instruction)"); ax.set_ylim(0.40, 0.72); ax.legend(frameon=False, loc="upper left", fontsize=5.8, ncol=3, columnspacing=1.0, handletextpad=0.4)
    ax.set_title("Projection (D0) across windows", fontsize=6.8, loc="left", pad=4)
    ax = axs[0, 1]; letter(ax, "B"); xs = {"D0": 0, "D1": 1, "D2": 2}
    for cohort, col, off in (("thal", THAL, -0.16), ("alm", ALMC, 0.16)):
        for d in ("D0", "D1", "D2"):
            a = A[(A.cohort == cohort) & (A.evalset == "PN") & (A.support == "common") & (A.window == "W1") & (A.decoder == d)]
            ax.plot(np.full(len(a), xs[d] + off) + np.linspace(-0.05, 0.05, len(a)), a.auc, "o", color=col, alpha=0.35, ms=2.3)
            r = sel(cohort, d, "W1"); ax.plot([xs[d] + off] * 2, [r.lo, r.hi], color=col, lw=2.0); ax.plot(xs[d] + off, r["mean"], "D", color=col, ms=4.2)
    ax.axhline(0.5, color=INK, lw=0.5); ax.axhline(0.60, color=GRAY, lw=0.8, ls="--"); ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["projection\n(D0)", "logistic\n(D1)", "shrinkage LDA\n(D2)"]); ax.set_ylim(0.40, 0.72); ax.set_ylabel("Held-out AUC in W1"); ax.set_title("Decoders in W1 (animals as points)", fontsize=6.8, loc="left", pad=4)
    ax = axs[1, 0]; letter(ax, "C")
    pos = {"3": 0, "5": 1, "8": 2, "full": 3}; plotted = False
    for cohort, col, off in (("thal", THAL, -0.08), ("alm", ALMC, 0.08)):
        p = os.path.join(INV, "summary", f"size_curve_{cohort}.tsv")
        if not os.path.exists(p): continue
        Z0 = pd.read_csv(p, sep="\t"); Z0 = Z0[Z0.window == "W1"]
        for d, ls, mk in (("D0", "-", "o"), ("D1", "--", "s"), ("D2", ":", "^")):
            Z = Z0[Z0.decoder == d]
            if not len(Z): continue
            Z = Z.assign(x=Z.level.astype(str).map(pos)).sort_values("x"); ax.plot(Z.x + off, Z["mean"], ls=ls, marker=mk, color=col, ms=3.2, lw=1.0); plotted = True
    ax.axhline(0.5, color=INK, lw=0.5); ax.set_xticks([0, 1, 2, 3]); ax.set_xticklabels(["3", "5", "8", "all"]); ax.set_xlabel("Units used (random subsets within session)"); ax.set_ylabel("Held-out AUC"); ax.set_ylim(0.40, 0.72)
    ax.set_title("Population size in W1 (D0 solid, D1 dashed, D2 dotted)", fontsize=6.8, loc="left", pad=4)
    ax = axs[1, 1]; letter(ax, "D")
    for cohort, df, col, off in (("thal", CH, THAL, -0.14), ("alm", CHA, ALMC, 0.14)):
        for k, (q, nm) in enumerate((("ii", "instruction-trained,\ninstruction label"), ("ic", "instruction-trained,\nchoice label"), ("cc", "choice-trained,\nchoice label"), ("ci", "choice-trained,\ninstruction label"))):
            r = df[(df.window == "W1") & (df.decoder == "D0") & (df.quantity == q)].iloc[0]; ax.plot([k + off] * 2, [r.lo, r.hi], color=col, lw=2.0); ax.plot(k + off, r["mean"], "D", color=col, ms=4.2)
    ax.axhline(0.5, color=INK, lw=0.5); ax.set_xticks(range(4)); ax.set_xticklabels(["instruction-trained,\ninstruction label", "instruction-trained,\nchoice label", "choice-trained,\nchoice label", "choice-trained,\ninstruction label"], fontsize=5.6)
    ax.set_ylim(0.40, 0.72); ax.set_ylabel("Held-out AUC in W1"); ax.set_title("Instruction and choice (correct and incorrect trials)", fontsize=6.8, loc="left", pad=4)
    save(fig, "Fig4_readout_investigation")

# ============================================================ Figure 6 (synthetic signal injection)
def fig_detect():
    I = pd.read_csv(os.path.join(INV, "injection", "injection_summary.tsv"), sep="\t"); sep = 0.139
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9)); plt.subplots_adjust(wspace=0.32)
    ax = axs[0]; letter(ax, "A")
    ax.plot(I.delta, 100 * I.p_ci95_excludes_zero, "-o", color=VERM, ms=3.6, lw=1.2, label="95% interval excludes zero"); ax.plot(I.delta, 100 * I.p_equivalence_90_in_pm010, "-s", color=BLUE, ms=3.2, lw=1.2, label="90% interval inside \u00b10.10")
    ax.axvline(sep, color=GRAY, lw=0.8, ls="--"); ax.text(sep + 0.005, 55, "history-blind\nseparation", fontsize=6.0, color=GRAY, va="center"); ax.axhline(80, color=GRAY, lw=0.5, ls=":"); ax.set_ylim(0, 100)
    ax.set_xlabel("Injected loss of separation (training SD)"); ax.set_ylabel("Synthetic datasets (%)"); ax.legend(frameon=False, fontsize=6.2, loc="upper left", bbox_to_anchor=(0.50, 1.0)); ax.set_title("Detectability", fontsize=6.8, loc="left", pad=4)
    ax = axs[1]; letter(ax, "B")
    ax.fill_between(I.delta, I.mean_estimate - I.mean_half95, I.mean_estimate + I.mean_half95, color=VERM, alpha=0.15, lw=0); ax.plot(I.delta, I.mean_estimate, "-o", color=VERM, ms=3.6, lw=1.2)
    ax.axhline(0, color=INK, lw=0.5); ax.plot(I.delta, -I.delta, color=GRAY, lw=0.8, ls="--")   # injected effect (a loss, so negative); the estimate at zero loss is offset by the mean contrast of the permuted scores
    ax.set_xlabel("Injected loss of separation (training SD)"); ax.set_ylabel("Estimated contrast (training SD)"); ax.set_title("Mean estimate and mean 95% half-width", fontsize=6.8, loc="left", pad=4)
    save(fig, "Fig5_synthetic_detectability")


if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig_readout, fig_detect, fig_rate):   # file numbers follow the order of the figures in the article
        f(); print("ok", f.__name__)
