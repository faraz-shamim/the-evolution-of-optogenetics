"""Population size (plan section 4). Reads pred_<cohort>_size_<m>_<window> and pred_<cohort>_main_<window>; diag_*main for kept-unit counts. Usage: python -I src/inv_size.py <cohort>"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from scipy import stats
import inv_core as ic, inv_summarise as sm
cohort = sys.argv[1]
SUM = sm.SUM; DEC = sm.DEC
LEVELS = (3, 5, 8); WINS = ("W1", "SMP_ALL", "DLY_ALL")
def sess_auc_table(P):
    """session AUC (instr) per (session, decoder, rep) from predictions"""
    out = []
    for (s, d, r), g in P.groupby(["session", "decoder", "rep"]):
        v, n = ic.session_auc(g, 5, "instr"); out.append(dict(session=s, subject_id=g.subject_id.iloc[0], decoder=d, rep=r, auc=v, n=n))
    return pd.DataFrame(out)
rows, curve_rows, slope_rows, corr_rows = [], [], [], []
for w in WINS:
    full = sm.load(cohort, "main", w)
    if full is None: continue
    full = full[full.hist_class == "PN"] if cohort == "thal" else full
    F = sess_auc_table(full.assign(rep=0)).rename(columns={"auc": "auc_full", "n": "n_full"}).drop(columns="rep")
    dg = pd.read_csv(os.path.join(DEC, f"diag_{cohort}_main_{w}.tsv"), sep="\t")
    dg["median_kept"] = [np.median(json.loads(k)) if isinstance(k, str) and k != "[]" else np.nan for k in dg.kept]
    lev = {}
    for m in LEVELS:
        P = sm.load(cohort, f"size_{m}", w)
        if P is None or not len(P): continue
        P = P[P.hist_class == "PN"] if cohort == "thal" else P
        dgm = pd.read_csv(os.path.join(DEC, f"diag_{cohort}_size_{m}_{w}.tsv"), sep="\t")
        short = set(dgm[dgm.get("short", False) == True].session) if "short" in dgm else set()
        Tdraw = sess_auc_table(P[~P.session.isin(short)])          # one AUC per session, decoder and draw (NaN when a class has fewer than five targets)
        T = Tdraw.groupby(["session", "subject_id", "decoder"]).agg(auc=("auc", "mean"), n=("n", "mean"), reps=("rep", "nunique")).reset_index()
        lev[m] = T
        # attempted: sessions decoded at this size; short: sessions that could not supply m units in every scored fold; usable: sessions with at least one valid session-draw AUC (D0);
        # valid_draws / possible_draws: session-draw AUCs that are finite, over 20 draws for each usable session (D0). A session's AUC is the mean over its valid draws.
        d0 = Tdraw[Tdraw.decoder == "D0"]; usable = d0.dropna(subset=["auc"]).session.nunique()
        rows.append(dict(window=w, level=m, sessions_attempted=int(dgm.session.nunique()), sessions_short=len(short), sessions_usable=int(usable),
                         valid_draws_D0=int(d0.auc.notna().sum()), possible_draws_D0=int(20 * usable)))
    if len(lev) < 3: continue
    for d in ic.DECODERS:
        el = set.intersection(*[set(lev[m][lev[m].decoder == d].dropna(subset=["auc"]).session) for m in LEVELS]) & set(F[F.decoder == d].dropna(subset=["auc_full"]).session)
        if not el: continue
        tab = {m: lev[m][(lev[m].decoder == d) & lev[m].session.isin(el)].set_index("session").auc for m in LEVELS}
        tab["full"] = F[(F.decoder == d) & F.session.isin(el)].set_index("session").auc_full
        subj = F[F.decoder == d].drop_duplicates("session").set_index("session").subject_id
        # animal-level curve on the common eligible sessions
        for key in (3, 5, 8, "full"):
            s = tab[key]; ser = pd.DataFrame({"auc": s, "subject": subj[s.index]}).groupby("subject").auc.mean()
            st = ic.cohort_stats(ser.values, 0.5); st.update(window=w, decoder=d, level=str(key), n_sessions=len(el)); curve_rows.append(st)
        # within-session slope on log2(m) (m = 3, 5, 8)
        sl = {}
        for s in el:
            y = np.array([tab[m][s] for m in LEVELS]); sl[s] = np.polyfit(np.log2(LEVELS), y, 1)[0]
        sl = pd.Series(sl); an = pd.DataFrame({"slope": sl, "subject": subj[sl.index]}).groupby("subject").slope.mean()
        st = ic.cohort_stats(an.values, 0.0); st.update(window=w, decoder=d, n_sessions=len(el), n_sessions_pos_slope=int((sl > 0).sum())); slope_rows.append(st)
    # between-session / between-animal: full AUC against median number of kept units
    for d in ic.DECODERS:
        X = F[F.decoder == d].dropna(subset=["auc_full"]).merge(dg[["session", "median_kept"]], on="session").dropna(subset=["median_kept"])
        if len(X) < 8: continue
        rho_all = stats.spearmanr(X.median_kept, X.auc_full).statistic
        Xc = X.assign(u=X.median_kept - X.groupby("subject_id").median_kept.transform("mean"), a=X.auc_full - X.groupby("subject_id").auc_full.transform("mean"))
        rho_within = stats.spearmanr(Xc.u, Xc.a).statistic
        M = X.groupby("subject_id")[["median_kept", "auc_full"]].mean(); rho_between = stats.spearmanr(M.median_kept, M.auc_full).statistic
        rng = ic.seed_rng("sizeboot", w, d); subs = X.subject_id.unique(); ba, bw = [], []
        for _ in range(2000):
            pick = rng.choice(subs, len(subs), replace=True); Z = pd.concat([Xc[Xc.subject_id == p] for p in pick])
            if Z.median_kept.nunique() > 2: ba.append(stats.spearmanr(Z.median_kept, Z.auc_full).statistic); bw.append(stats.spearmanr(Z.u, Z.a).statistic)
        corr_rows.append(dict(window=w, decoder=d, n_sessions=len(X), n_animals=len(subs), rho_sessions=rho_all, rho_sessions_lo=np.nanquantile(ba, .025), rho_sessions_hi=np.nanquantile(ba, .975),
                              rho_within_animal=rho_within, rho_within_lo=np.nanquantile(bw, .025), rho_within_hi=np.nanquantile(bw, .975), rho_between_animals=rho_between,
                              units_min=float(X.median_kept.min()), units_max=float(X.median_kept.max())))
pd.DataFrame(rows).to_csv(os.path.join(SUM, f"size_eligibility_{cohort}.tsv"), sep="\t", index=False)
pd.DataFrame(curve_rows).to_csv(os.path.join(SUM, f"size_curve_{cohort}.tsv"), sep="\t", index=False)
pd.DataFrame(slope_rows).to_csv(os.path.join(SUM, f"size_slope_{cohort}.tsv"), sep="\t", index=False)
pd.DataFrame(corr_rows).to_csv(os.path.join(SUM, f"size_between_{cohort}.tsv"), sep="\t", index=False)
pd.set_option("display.width", 220)
print(pd.DataFrame(curve_rows)[["window", "decoder", "level", "n_sessions", "mean", "lo", "hi"]].round(3).to_string())
print(pd.DataFrame(slope_rows)[["window", "decoder", "n_sessions", "mean", "lo", "hi", "n_sessions_pos_slope"]].round(4).to_string())
print(pd.DataFrame(corr_rows).round(3).to_string())
