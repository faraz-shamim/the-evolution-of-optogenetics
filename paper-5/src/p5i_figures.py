"""Figures 1-4 from saved outputs only. Run: python -I src/p5i_figures.py   (palette validated: #0072B2 no-light history, #D55E00 previous light)"""
import os, sys, json
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
R = os.path.join(HERE, "..", "results"); FIG = os.path.join(HERE, "..", "figures"); os.makedirs(FIG, exist_ok=True)
BLUE, VERM, GRAY, LGRAY, INK = "#0072B2", "#D55E00", "#6B6B6B", "#D9D9D9", "#222222"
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
    fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 2, height_ratios=[0.8, 1.2], width_ratios=[1.0, 1.25], hspace=0.26, wspace=0.12)
    ax = fig.add_subplot(gs[0, :]); letter(ax, "A"); ax.set_xlim(-1.5, 2.9); ax.set_ylim(-0.3, 2.3); ax.axis("off")
    def trial(y, light, title, nc=False, target=False):
        ax.add_patch(Rectangle((-1.3, y), 1.3, 0.34, fc="#EDEDED", ec="none")); ax.add_patch(Rectangle((0, y), 1.3, 0.34, fc="#CFE3F1", ec="none"))
        ax.add_patch(Rectangle((1.3, y), 0.1, 0.34, fc=GRAY, ec="none")); ax.add_patch(Rectangle((1.4, y), 1.2, 0.34, fc="#F2F2F2", ec="none"))
        ax.text(-0.65, y + 0.17, "sample", ha="center", va="center", fontsize=7); ax.text(0.65, y + 0.17, "delay", ha="center", va="center", fontsize=7); ax.text(2.0, y + 0.17, "response", ha="center", va="center", fontsize=7)
        ax.text(-1.5, y + 0.17, title, ha="right", va="center", fontsize=7.5, fontweight="bold")
        if light:
            ax.add_patch(Rectangle((0, y + 0.40), 1.3, 0.12, fc=VERM, ec="none")); ax.text(0.65, y + 0.58, "left-ALM light, 1.5 mW (onset nominal at pole withdrawal)", ha="center", fontsize=6.5, color=INK)
        if nc: ax.add_patch(Rectangle((-1.0, y - 0.10), 0.9, 0.07, fc=GRAY, ec="none")); ax.text(-0.55, y - 0.22, "negative-control window", ha="center", fontsize=6.3, color=INK)
        if target: ax.add_patch(Rectangle((0.65, y - 0.10), 0.6, 0.07, fc=BLUE, ec="none")); ax.text(0.95, y - 0.22, "readout window W1 (0.65-1.25 s after pole withdrawal)", ha="center", fontsize=6.3, color=INK)
        ax.plot([-1.3, -1.3], [y, y + 0.34], color=INK, lw=0.8); ax.text(-1.3, y + 0.38 if not light else y + 0.38, "", fontsize=6)
    trial(1.45, True, "trial t-1", nc=True); trial(0.45, False, "trial t (target)", target=True)
    ax.annotate("", xy=(2.8, 0.62), xytext=(2.8, 1.62), arrowprops=dict(arrowstyle="->", lw=0.7, color=GRAY)); ax.text(2.82, 1.12, "next scheduled\ntrial", fontsize=6.5, va="center", color=INK)
    ax.text(-1.3, -0.02, "time from pole entry (sample start) in each trial; interval between trials not drawn to scale\ngo cue about 1.3 s after pole withdrawal (recorded 1.300\u20131.310 s in trials without an early lick)", fontsize=6.3, color=GRAY, ha="left", va="top", linespacing=1.3)
    ax = fig.add_subplot(gs[1, 0]); letter(ax, "B"); ax.set_xlim(0, 10); ax.set_ylim(0, 6); ax.axis("off")
    def sq(x, y, kind):
        fc = {"L": VERM, "N": "white", "T": "white"}[kind]; ec = {"L": VERM, "N": GRAY, "T": BLUE}[kind]
        ax.add_patch(Rectangle((x, y), 0.9, 0.9, fc=fc, ec=ec, lw=1.4)); ax.text(x + 0.45, y + 0.45, {"L": "L", "N": "N", "T": "N"}[kind], ha="center", va="center", fontsize=8, color="white" if kind == "L" else INK)
    ax.text(0.0, 5.55, "Matched history triples (t-2, t-1, t)", fontsize=8, fontweight="bold")
    for row, (name, k2, k1, y) in enumerate((("PL\nprevious light", "N", "L", 3.9), ("PN\nprevious no-light", "N", "N", 2.5))):
        ax.text(0.0, y + 0.45, name, va="center", fontsize=7.2, color=VERM if k1 == "L" else BLUE, fontweight="bold", linespacing=1.15)
        sq(4.7, y, k2); sq(5.9, y, k1); sq(7.1, y, "T")
    ax.text(5.15, 2.15, "t-2", fontsize=6.8, ha="center"); ax.text(6.35, 2.15, "t-1", fontsize=6.8, ha="center"); ax.text(7.55, 2.15, "t", fontsize=6.8, ha="center")
    ax.text(0.0, 0.9, "All three trials performed, consecutive, \u226430 s start to start.\nLight never follows light, so t-2 is no-light in both classes;\nlight trials are almost always 3\u20136 trials apart,\nso t-3 and t-4 differ by class.\nTarget t is a no-light trial of any outcome; readout = instruction\n(pole position) axis trained on other blocks of the session.", fontsize=6.4, va="center", color=INK)
    ax = fig.add_subplot(gs[1, 1]); letter(ax, "C"); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(-0.4, 10.2)
    def box(x, y, w, h, a, b, arrow_from=None):
        ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.15", fc="#F7F7F7", ec=GRAY, lw=0.6))
        ax.text(x + 0.2, y + h / 2 - 0.32, a, fontsize=6.3, va="center", fontweight="bold", linespacing=1.15)
        ax.text(x + 0.2, y + h / 2 - 0.62, b, fontsize=5.9, va="top", color=GRAY, linespacing=1.2)
    top = [("137 extracellular files, 24 animals", "DANDI 000009, version 0.220126.1903"), ("72 files, 13 animals: left-thalamus recording", "789 units"),
           ("40 sessions, 7 animals: left-ALM light (Ai32 \u00d7 PV-Cre)", "451 units (390 wide-spiking); 13,417 trial rows")]
    for i, (a, b) in enumerate(top):
        y = 9.55 - i * 1.5; box(0.1, y, 9.8, 1.15, a, b)
        ax.annotate("", xy=(5, y - 0.93), xytext=(5, y - 0.58), arrowprops=dict(arrowstyle="->", lw=0.6, color=GRAY))
    ax.plot([1.65, 8.35], [5.75, 5.75], color=GRAY, lw=0.6); ax.plot([5, 5], [6.0, 5.75], color=GRAY, lw=0.6)
    for xc in (1.65, 5.0, 8.35): ax.annotate("", xy=(xc, 5.45), xytext=(xc, 5.75), arrowprops=dict(arrowstyle="->", lw=0.6, color=GRAY))
    _sel = json.load(open(os.path.join(HERE, "..", "results", "pairs", "checks_summary.json")))["selection"]["p_next_row_performed"]
    box(0.1, 4.2, 3.1, 2.5, "5,825 valid triples", "all 40 sessions\n2,033 previous light,\n3,792 no light")
    box(3.45, 4.2, 3.1, 2.5, "38 sessions scored", "\u22653 wide units with\n\u22651 spike/s in window\n(375 units)\n4,847 targets")
    box(6.8, 4.2, 3.1, 2.5, "Selection check", "next scheduled row;\nrisk set: %s PL,\n%s PN pairs\n(incl. unperformed)" % (format(_sel["n_rows_PL"], ","), format(_sel["n_rows_PN"], ",")))
    for xc in (1.65, 5.0): ax.annotate("", xy=(xc, 2.3), xytext=(xc, 2.93), arrowprops=dict(arrowstyle="->", lw=0.6, color=GRAY))
    box(0.1, 1.05, 3.1, 2.5, "Behaviour, balance", "all 5,825 triples:\nresponse, balance")
    box(3.45, 1.05, 3.1, 2.5, "Coding contrast", "37 sessions; \u22653\ntargets per class\u00d7\ninstruction cell:\n1,664 PL, 3,161 PN")
    save(fig, "Fig1_design_cohort")

# ============================================================ Figure 2
def fig2():
    tc = tsv("benchmark/same_trial_timecourse.tsv"); U = tsv("benchmark/same_trial_units_20_120ms.tsv"); beh = tsv("benchmark/same_trial_behaviour_animals.tsv"); pc = tsv("pairs/pair_counts_by_animal.tsv")
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.4)); plt.subplots_adjust(hspace=0.5, wspace=0.34)
    ax = axs[0, 0]; letter(ax, "A")
    for a in animals: ax.plot(tc.t, tc[f"ratio_{a}"], color=LGRAY, lw=0.7)
    se = tc.ratio_se.values; ax.fill_between(tc.t, tc.ratio_mean - 2.447 * se, tc.ratio_mean + 2.447 * se, color=VERM, alpha=0.15, lw=0); ax.plot(tc.t, tc.ratio_mean, color=VERM, lw=1.6)
    ax.axhline(1, color=GRAY, lw=0.5, ls=":"); ax.axvline(0, color=INK, lw=0.5); ax.axhline(0.25, color=GRAY, lw=0.8, ls="--"); ax.text(1.28, 0.27, "source: 0.25 of control, 20\u2013120 ms\nafter photostimulus onset\n(units near the centre)", ha="right", va="bottom", fontsize=6.2, color=GRAY)
    ax.axvspan(0.02, 0.12, color=VERM, alpha=0.10, lw=0); ax.set_ylim(0, 1.6); ax.set_xlim(-0.3, 1.3); ax.set_xlabel("Time from pole withdrawal (s)"); ax.set_ylabel("Rate on light / no-light trials")
    ax.text(1.28, 1.45, "grey: animals; orange: cohort mean, 95% interval", fontsize=6.2, color=INK, ha="right", va="center")
    ax = axs[0, 1]; letter(ax, "B")
    r = (U.rate_L / U.rate_N)[U.rate_N > 0].clip(upper=2.5); ax.hist(r, bins=np.arange(0, 2.55, 0.1), color=VERM, alpha=0.75, edgecolor="white", lw=0.4)
    ax.axvline(1, color=GRAY, lw=0.6, ls=":"); ax.axvline(0.25, color=GRAY, lw=0.8, ls="--"); ax.text(0.27, ax.get_ylim()[1] * 0.97, "0.25", fontsize=6.2, color=GRAY, va="top"); ax.set_xlabel("Unit rate ratio, light / no-light [20\u2013120 ms]"); ax.set_ylabel("Wide-spiking units")
    n_lower, n = int((U.rate_L < U.rate_N).sum()), len(U); sig = int(((U.p < 0.05) & (U.rate_L < U.rate_N)).sum())
    ax.text(2.45, ax.get_ylim()[1] * 0.92, f"{n_lower}/{n} units lower\n{sig}/{n} nominally lower (Welch)\nratio of means {U.rate_L.mean()/U.rate_N.mean():.2f}\n(frozen spike counter)", ha="right", va="top", fontsize=6.4, color=INK, bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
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
def fig3():
    ps = jl("endpoint/primary_summary.json"); ab = tsv("endpoint/primary_animal_bootstrap.tsv"); ncs = jl("endpoint/negcontrol_summary.json")["scaled"]; nca = tsv("endpoint/negcontrol_animals.tsv")
    sens = tsv("endpoint/sensitivity_set.tsv"); pl = np.load(os.path.join(R, "endpoint/placebo_null_draws.npz")); ar = tsv("endpoint/stageA_animal_readout.tsv"); e1 = ps["E1_scaled_SD"]
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.2), gridspec_kw=dict(hspace=0.55, wspace=0.75, width_ratios=[1.1, 1.0]))
    ax = axs[0, 0]; letter(ax, "A")
    labs = [lab[a] for a in ab.subject_id] + ["Cohort"]; est = list(ab.delta) + [e1["mean"]]; lo = list(ab.boot_lo) + [e1["ci95_lo"]]; hi = list(ab.boot_hi) + [e1["ci95_hi"]]
    y = np.arange(len(labs))[::-1]
    forest(ax, labs[:-1], est[:-1], lo[:-1], hi[:-1], GRAY, y[:-1]); ax.plot([lo[-1], hi[-1]], [y[-1], y[-1]], color=VERM, lw=2.0); ax.plot(est[-1], y[-1], "D", color=VERM, ms=4.5)
    ax.set_yticks(y); ax.set_yticklabels(labs); ax.axvline(0, color=INK, lw=0.6); ax.axvspan(-0.10, 0.10, color=BLUE, alpha=0.10, lw=0)
    iD = ps["E1_scaled_SD"]["D_PN_mean"]; ax.axvline(iD, color=GRAY, lw=0.8, ls="--"); ax.axvline(-iD, color=GRAY, lw=0.8, ls="--")
    ax.set_xlim(-0.8, 1.0); ax.set_xlabel("Previous light minus previous no-light:\ninstruction separation (training SD)")
    hi_clip = [(yy, h) for yy, h in zip(y[:-1], hi[:-1]) if h > 1.0]
    for yy, h in hi_clip: ax.annotate("%.2f \u2192" % h, xy=(1.0, yy), xytext=(0.99, yy + 0.32), ha="right", fontsize=6.0, color=GRAY)
    ax.set_ylim(-0.7, len(labs) - 0.3)
    ax = axs[0, 1]; letter(ax, "B")
    labs2 = [lab[a] for a in nca.subject_id] + ["Cohort mean"]
    ax.plot(nca.delta, np.arange(len(nca))[::-1] + 1, "o", color=GRAY, ms=3.2); ax.axvspan(-0.10, 0.10, color=BLUE, alpha=0.10, lw=0); ax.plot([ncs["ci95_lo"], ncs["ci95_hi"]], [0, 0], color=BLUE, lw=2.0); ax.plot(ncs["mean"], 0, "D", color=BLUE, ms=4.5)
    ax.set_yticks(np.arange(len(labs2))[::-1]); ax.set_yticklabels(labs2); ax.axvline(0, color=INK, lw=0.6); ax.set_xlim(-1.0, 1.0)
    ax.set_xlabel("Same contrast in the sample epoch of t-1\n(before the light; own axis)"); ax.text(0.98, len(labs2) - 0.95, "mean separation after\nno-light history: %.2f" % ncs["D_PN_mean"], ha="right", fontsize=6.0, va="top")
    ax = axs[1, 0]; letter(ax, "C")
    S = sens.copy(); S = S[S.label.notna()].copy()
    NM = {"primary": "Primary (0.65\u20131.25 s)", "S1": "Window 0.30\u20131.25 s", "S2": "Window 0\u20130.6 s", "S3": "Window 0\u20131.25 s", "S4": "Wide units, no rate floor", "S5": "All spike-width classes", "S6": "Axis from all no-light trials",
          "S7": "Axis from correct reference trials", "S8": "Correct targets only", "S9": "Targets without early lick", "S10": "One-back class; t-2 still required", "S11": "10 temporal blocks", "S12": "Unshrunk axis", "S13": "Block-stratified",
          "S14": "Position-adjusted", "S15": "Sessions with \u22656 units", "S16": "Equal session weights"}
    S["k"] = S.label.str.split("_").str[0]; S["o"] = S.k.map(lambda k: 0 if k == "primary" else int(k[1:])); S = S.sort_values("o").reset_index(drop=True); names = [NM[k] for k in S.k]
    yy = np.arange(len(S))[::-1]; forest(ax, names, S["mean"], S.ci95_lo, S.ci95_hi, GRAY, yy, ms=2.8)
    ax.plot(S["mean"][0], yy[0], "o", color=VERM, ms=3.6); ax.plot([S.ci95_lo[0], S.ci95_hi[0]], [yy[0], yy[0]], color=VERM, lw=1.2)
    ax.axvline(0, color=INK, lw=0.6); ax.axvspan(-0.10, 0.10, color=BLUE, alpha=0.10, lw=0); ax.set_xlim(-0.6, 0.6); ax.set_xlabel("Cohort mean contrast (training SD), 95% t-interval"); ax.tick_params(axis="y", labelsize=6.2)
    ax = axs[1, 1]; letter(ax, "D")
    ax.hist(pl["label_permutation"], bins=40, color=LGRAY, edgecolor="white", lw=0.3); ax.axvline(e1["mean"], color=VERM, lw=1.6)
    ax.axvspan(-0.10, 0.10, color=BLUE, alpha=0.10, lw=0); yl = ax.get_ylim(); ax.set_ylim(0, yl[1] * 1.15)
    ax.text(e1["mean"] - 0.012, yl[1] * 1.12, "observed %.3f" % e1["mean"], color=VERM, fontsize=6.5, ha="right", va="top")
    ax.set_xlabel("Cohort mean with artificial class labels\n(noise floor; not the realised schedule)"); ax.set_ylabel("Label permutations (of 2,000)")

    save(fig, "Fig3_coding_contrast")

# ============================================================ Figure 4
def fig4():
    nt = tsv("pairs/next_trial_timecourse.tsv"); cs = jl("pairs/checks_summary.json"); _rs = jl("respecified/respecified_summary.json"); e4a = pd.read_csv(os.path.join(R, "pairs/E4_animals_W1.tsv"), sep="\t")
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.8)); plt.subplots_adjust(hspace=0.5, wspace=0.62)
    ax = axs[0, 0]; letter(ax, "A")
    for a in animals: ax.plot(nt.t, nt[f"diff_{a}"], color=LGRAY, lw=0.7)
    ax.fill_between(nt.t, nt.diff_lo, nt.diff_hi, color=VERM, alpha=0.15, lw=0); ax.plot(nt.t, nt.diff_mean, color=VERM, lw=1.6); ax.axhline(0, color=INK, lw=0.5)
    ax.axvspan(0.65, 1.25, color=BLUE, alpha=0.10, lw=0, zorder=0); ax.set_xlabel("Time from pole withdrawal of trial t (s)"); ax.set_ylabel("Rate difference (spikes/s)"); ax.set_xlim(-0.3, 1.3)
    ax.text(0.95, ax.get_ylim()[0] * 0.92, "W1", color=BLUE, ha="center", fontsize=6.5); ax.set_title("frozen spike counter", fontsize=6.3, loc="left", pad=3, color=GRAY)
    ax = axs[0, 1]; letter(ax, "B")
    e4 = cs["E4"]; wins = [("W1_late_delay_0.65-1.25", "W1 late delay\n(primary)"), ("S1_0.30-1.25", "0.30-1.25 s"), ("S2_early_0-0.6", "early delay\n0-0.6 s"), ("pre_trial_baseline_0.5s_before_pole_in_(after_intervention)", "0.5 s before\npole entry")]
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
    ax.set_title("grey, filled: frozen counter; open: 5.25 s coverage rule", fontsize=5.6, loc="right", pad=3, color=GRAY)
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
    save(fig, "Fig4_rate_behaviour_selection")

if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4):
        f(); print("ok", f.__name__)
