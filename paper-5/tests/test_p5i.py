"""Unit tests on synthetic fixtures (test data only; never used in any reported result) and consistency checks on saved outputs.
Run: python -I tests/test_p5i.py"""
import os, sys, json, unittest
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.abspath(os.path.join(HERE, "..")); sys.path.insert(0, os.path.join(P, "src"))
import numpy as np, pandas as pd
import p5i_pipeline as pp
from p5i_config import MIN_CELL

def mk(status, status_m1, status_m2, **kw):
    d = dict(id=10, id_m1=9, id_m2=8, status=status, status_m1=status_m1, status_m2=status_m2, performed=True, active=True, act_m1=True, act_m2=True, perf_m1=True, perf_m2=True, d1=5.0, d2=5.0)
    d.update(kw); return d

class TestHistory(unittest.TestCase):
    def test_classes(self):
        t = pd.DataFrame([mk("N", "L", "N"), mk("N", "N", "N"), mk("L", "N", "N"), mk("N", "L", "L"), mk("N", "O", "N"), mk("N", "N", "N", id_m1=7), mk("N", "N", "N", perf_m1=False), mk("N", "N", "N", d2=31.0), mk("N", "L", "N", active=False)])
        c = pp.history_class(t).tolist()
        self.assertEqual(c, ["PL", "PN", "", "", "", "", "", "", ""])
    def test_oneback_allows_light_two_back(self):
        t = pd.DataFrame([mk("N", "L", "L")]); self.assertEqual(pp.history_class(t, "oneback").tolist(), ["PL"])

class TestAxis(unittest.TestCase):
    def test_recovers_planted_direction(self):
        rng = np.random.default_rng(1); n, p = 200, 10; y = np.repeat([0, 1], n // 2); Z = rng.normal(size=(n, p)); Z[y == 1, :3] += 1.0
        w = pp.shrunk_axis(Z, y); self.assertAlmostEqual(float(np.linalg.norm(w)), 1.0, 6)
        self.assertGreater(w[:3].sum(), 5 * abs(w[3:]).max()); self.assertTrue(np.all(w[:3] > 0))
    def test_negative_t_is_kept(self):
        rng = np.random.default_rng(2); n, p = 400, 6; y = np.repeat([0, 1], n // 2); Z = rng.normal(size=(n, p)); Z[y == 1, 0] -= 1.5
        w = pp.shrunk_axis(Z, y); self.assertLess(w[0], -0.9)   # the bug fixed before any result: negative t used to be zeroed
    def test_null_gives_small_separation(self):
        rng = np.random.default_rng(3); n, p = 400, 8; y = np.repeat([0, 1], n // 2); Z = rng.normal(size=(n, p)); w = pp.shrunk_axis(Z, y)
        if w is not None: s = Z @ w; self.assertLess(abs(s[y == 1].mean() - s[y == 0].mean()), 0.5)

class TestContrast(unittest.TestCase):
    def test_planted_difference(self):
        rng = np.random.default_rng(4); rows = []
        for c, sep in (("PL", 0.6), ("PN", 1.0)):
            for ins, sgn in (("R", 0.5), ("L", -0.5)):
                for _ in range(40): rows.append(dict(session="s", subject_id="a", hist_class=c, instr=ins, s_scaled=sgn * sep + rng.normal(0, 0.05)))
        r = pp.session_contrast(pd.DataFrame(rows), "s_scaled"); self.assertAlmostEqual(r["D_PL"], 0.6, 1); self.assertAlmostEqual(r["delta"], -0.4, 1); self.assertAlmostEqual(r["neff"], 10.0, 6)
    def test_small_cell_excluded(self):
        rows = [dict(session="s", subject_id="a", hist_class=c, instr=i, s_scaled=0.0) for c in ("PL", "PN") for i in ("R", "L") for _ in range(MIN_CELL)]
        self.assertIsNotNone(pp.session_contrast(pd.DataFrame(rows), "s_scaled")); self.assertIsNone(pp.session_contrast(pd.DataFrame(rows[1:]), "s_scaled"))
    def test_cohort_summary_exact_signflip(self):
        v = np.array([0.5, 0.4, 0.6, 0.45, 0.55, 0.52, 0.48]); r = pp.cohort_summary(v); self.assertAlmostEqual(r["p_signflip"], 2 / 2 ** 7, 6)
        self.assertAlmostEqual(r["ci95_hi"] - r["mean"], 2.4469 * v.std(ddof=1) / np.sqrt(7), 3)
        self.assertTrue(pp.cohort_summary(np.array([0.01, -0.02, 0.0, 0.015, -0.01, 0.005, -0.005]))["equivalent"])

class TestSavedOutputs(unittest.TestCase):
    def test_light_never_follows_light(self):
        ts = pd.read_csv(os.path.join(P, "results/pairs/trials_status.tsv.gz"), sep="\t")
        ts = ts.sort_values(["session", "id"]); nxt = ts.groupby("session").status.shift(-1)
        self.assertEqual(int(((ts.status == "L") & (nxt == "L")).sum()), 0)
    def test_pair_counts_add_up(self):
        s = json.load(open(os.path.join(P, "results/pairs/stage0_summary.json"))); c = pd.read_csv(os.path.join(P, "results/pairs/pair_counts_by_animal.tsv"), sep="\t")
        self.assertEqual(int(c.PL.sum()), s["pairs_PL"]); self.assertEqual(int(c.PN.sum()), s["pairs_PN"]); self.assertEqual(s["pairs_PL"] + s["pairs_PN"], s["drop_reasons"]["eligible"])
    def test_pairs_follow_rules(self):
        pr = pd.read_csv(os.path.join(P, "results/pairs/trials_status.tsv.gz"), sep="\t"); e = pr[pr.hist_class.isin(["PL", "PN"])]
        self.assertTrue((e.status == "N").all() and (e.status_m2 == "N").all() and e.performed.all() and e.perf_m1.all() and e.perf_m2.all())
        self.assertTrue((e.id - e.id_m1 == 1).all() and (e.d1 <= 30).all() and (e.d2 <= 30).all())
    def test_no_equivalence_at_displayed_margins(self):
        ps = json.load(open(os.path.join(P, "results/endpoint/primary_summary.json")))["E1_scaled_SD"]
        for mg in (0.05, 0.10, 0.20): self.assertFalse(ps["ci90_lo"] > -mg and ps["ci90_hi"] < mg)
    def test_registry_current(self):
        sys.path.insert(0, os.path.abspath(os.path.join(P, "..", "..", "shared", "methods"))); sys.path.insert(0, os.path.join(P, "tools")); import result_registry as rr
        class A: paper_dir = P
        self.assertEqual(rr.cmd_check(A), 0)

class TestBootstrapStart(unittest.TestCase):
    def test_last_full_block_start_is_drawn(self):
        import p5i_stageB as sb
        rng = np.random.default_rng(5); m, block = 57, 10
        draws = np.concatenate([sb.block_starts(rng, m, block, 6) for _ in range(4000)])
        self.assertEqual(int(draws.max()), m - block); self.assertEqual(int(draws.min()), 0)          # endpoint inclusive (review round 1 fix)
    def test_short_series_does_not_crash(self):
        import p5i_stageB as sb
        self.assertEqual(int(sb.block_starts(np.random.default_rng(6), 4, 10, 3).max()), 0)

class TestRevisionOutputs(unittest.TestCase):
    def setUp(self): self.rv = json.load(open(os.path.join(P, "results/revision_r1/revision_r1_summary.json")))
    def test_successor_flow_rows_add_up(self):
        for c, d in self.rv["successor_flow"].items():
            if c in ("PL", "PN"): self.assertEqual(d["total"], d["L"] + d["O"] + d["N_performed"] + d["N_not_performed"])
        s = json.load(open(os.path.join(P, "results/pairs/stage0_summary.json")))
        self.assertEqual(self.rv["successor_flow"]["PL"]["N_performed"], s["pairs_PL"]); self.assertEqual(self.rv["successor_flow"]["PN"]["N_performed"], s["pairs_PN"])
        self.assertEqual(self.rv["successor_flow"]["PL"]["L"] + self.rv["successor_flow"]["PL"]["O"], 0)
    def test_history_tables_add_up(self):
        s = json.load(open(os.path.join(P, "results/pairs/stage0_summary.json")))
        self.assertEqual(sum(self.rv["hist_t3"]["PL"].values()), s["pairs_PL"]); self.assertEqual(sum(self.rv["hist_t3"]["PN"].values()), s["pairs_PN"])
        self.assertEqual(self.rv["hist_t3"]["PL"]["L"], 0)                       # spacing rule: no PL target has light at t-3
    def test_lag_matched_primary_equals_saved_primary(self):
        ps = json.load(open(os.path.join(P, "results/endpoint/primary_summary.json")))["E1_scaled_SD"]
        self.assertAlmostEqual(self.rv["E1_t3_matched"]["all"]["mean"], ps["mean"], 9)
    def test_light_spacing_minimum_three(self):
        self.assertGreaterEqual(self.rv["light_spacing"]["min_gap"], 3)
    def test_target_response_counts_match_primary(self):
        ps = json.load(open(os.path.join(P, "results/endpoint/primary_summary.json")))["E1_scaled_SD"]
        self.assertEqual(self.rv["target_responses_E1"]["PL"]["total"], ps["n_pairs_PL"]); self.assertEqual(self.rv["target_responses_E1"]["PN"]["total"], ps["n_pairs_PN"])

def synth_session(seed=3, n=400):
    """synthetic session: 6 wide units, one (unit 0) just below the 1 spike/s floor with a small instruction preference; N trials with every 5th trial light"""
    rng = np.random.default_rng(seed)
    pos = np.arange(n); status = np.where(pos % 5 == 2, "L", "N")
    t = pd.DataFrame(dict(session="synthetic", subject_id="anmS", pos=pos, id=pos.astype(float), status=status, performed=True, active=True,
                          instr=np.where(rng.random(n) < 0.5, "R", "L"), response="correct", d1=9.0, d2=9.0))
    for k in (1, 2):
        t[f"status_m{k}"] = t.status.shift(k); t[f"perf_m{k}"] = t.performed.shift(k); t[f"act_m{k}"] = t.active.shift(k); t[f"id_m{k}"] = t.id.shift(k)
    t["start_time"] = 10.0 * pos; t["pole_in_time"] = t.start_time + 0.57; t["pole_out_time"] = t.start_time + 1.87
    u = pd.DataFrame(dict(id=np.arange(6), cell_type="Wide width spiking"))
    spikes = []
    for j in range(6):
        sp = []
        for i in range(n):
            w1 = (t.pole_out_time[i] + 0.65, t.pole_out_time[i] + 1.25)
            pref = 1.0 if t.instr[i] == "R" else -1.0
            r_w = (0.35 + 0.2 * pref) if j == 0 else 5.0 + 2.0 * pref * (1 if j % 2 else -1)
            sp += list(t.start_time[i] + np.sort(rng.uniform(0, 5.3, rng.poisson((0.2 if j == 0 else 3.0) * 5.3))))
            sp += list(rng.uniform(*w1, rng.poisson(r_w * 0.6)))
        spikes.append(np.sort(np.array(sp)))
    return t, u, spikes

class TestObsMaskAndScreen(unittest.TestCase):
    def test_obs_mask(self):
        t = pd.DataFrame(dict(start_time=[0.0, 10.0, 20.0, 30.0]))
        anchors = np.array([1.87, 15.0, 20.0 + 3.9, np.nan])        # window 0.65-1.25: ends at 3.12 (in), 16.25-10=6.25 (out), 20+3.9+1.25-20=5.15 (in), NaN (out)
        self.assertEqual(list(pp.obs_mask(t, anchors, 0.65, 1.25)), [True, False, True, False])
        self.assertFalse(pp.obs_mask(t, np.array([0.5, 0, 0, 0]), -1.0, 0.0)[0])   # starts before the trial start
    def _score(self, t, u, spikes, spec):
        pp._cache["synthetic"] = (t, u, spikes)
        sc, dg = pp.score_session("synthetic", {**dict(window=(0.65, 1.25), units="wide_rate1", train="ref", target="all", hist="twoback", K=5, shrink=True), **spec})
        return sc
    def test_train_screen_ignores_held_out_counts_but_frozen_rule_does_not(self):
        t, u, sp = synth_session()
        base_f = self._score(t, u, [x.copy() for x in sp], {}); base_t = self._score(t, u, [x.copy() for x in sp], dict(screen="train"))
        blk = base_f[base_f.block == 2]; touched = set(blk.pos[blk.pos % 2 == 0]); keep = blk[blk.pos % 2 == 1].pos.values
        sp2 = [x.copy() for x in sp]; add = []
        for i in t.index[(t.pos >= blk.pos.min() - 10) & (t.pos <= blk.pos.max() + 10)]:
            if t.pos[i] % 2 == 0 and t.pos[i] in touched or (t.pos[i] % 2 == 0 and blk.pos.min() <= t.pos[i] <= blk.pos.max()): add += list(t.pole_out_time[i] + np.linspace(0.66, 1.24, 10))
        sp2[0] = np.sort(np.concatenate([sp2[0], np.array(add)]))      # extra spikes in test-block trials of unit 0 only
        new_f = self._score(t, u, sp2, {}); new_t = self._score(t, u, sp2, dict(screen="train"))
        f = lambda S: S[S.pos.isin(keep) & (S.block == 2)].sort_values("pos").s_scaled.values
        self.assertTrue(np.allclose(f(base_t), f(new_t)))             # training-only screen: untouched held-out targets unchanged
        self.assertFalse(np.allclose(f(base_f), f(new_f)))            # frozen rule: the session-wide mask moves with held-out counts
    def test_cover_makes_unrecorded_window_missing(self):
        t, u, sp = synth_session()
        i = int(t.index[(t.pos == 203)][0]); t2 = t.copy(); t2.loc[i, "pole_out_time"] = t2.start_time[i] + 4.9      # W1 would end 6.15 s after trial start
        a = self._score(t2, u, sp, {}); b = self._score(t2, u, sp, dict(cover=True))
        self.assertIn(203, set(a.pos)); self.assertNotIn(203, set(b.pos))

class TestHorizonVariant(unittest.TestCase):
    def test_obs_mask_explicit_horizon(self):
        t = pd.DataFrame(dict(start_time=[0.0, 10.0]))
        anchors = np.array([3.8, 13.8])                               # W1 ends 5.05 s after the trial start
        self.assertEqual(list(pp.obs_mask(t, anchors, 0.65, 1.25)), [True, True])                  # default horizon 5.25 s
        self.assertEqual(list(pp.obs_mask(t, anchors, 0.65, 1.25, horizon=4.98)), [False, False])  # stricter horizon
    def test_stricter_horizon_removes_window_between_cutoffs(self):
        t, u, sp = synth_session()
        i = int(t.index[(t.pos == 203)][0]); t2 = t.copy(); t2.loc[i, "pole_out_time"] = t2.start_time[i] + 3.8
        pp._cache["synthetic"] = (t2, u, sp)
        base = dict(window=(0.65, 1.25), units="wide_rate1", train="ref", target="all", hist="twoback", K=5, shrink=True)
        a, _ = pp.score_session("synthetic", {**base, "cover": True}); b, _ = pp.score_session("synthetic", {**base, "cover": True, "horizon": 4.98})
        self.assertIn(203, set(a.pos)); self.assertNotIn(203, set(b.pos))

class TestRespecifiedOutputs(unittest.TestCase):
    def setUp(self): self.rs = json.load(open(os.path.join(P, "results/respecified/respecified_summary.json")))
    def test_frozen_variant_equals_saved_primary(self):
        ps = json.load(open(os.path.join(P, "results/endpoint/primary_summary.json")))["E1_scaled_SD"]; v = self.rs["variants"]["frozen"]
        self.assertAlmostEqual(v["E1_mean"], ps["mean"], 9); self.assertEqual(v["n_PL"], ps["n_pairs_PL"]); self.assertEqual(v["n_PN"], ps["n_pairs_PN"])
    def test_unobserved_windows_are_early_lick_and_bounded(self):
        for w, d in self.rs["coverage"].items():
            for sset, r in d.items():
                self.assertLessEqual(r["all"]["n_unobserved"], r["all"]["n"]); self.assertEqual(r["all"]["n_unobserved"], r["early_lick"]["n_unobserved"])
    def test_same_row_fold_count_matches_cell_table(self):
        f = pd.read_csv(os.path.join(P, "results/respecified/fold_cell_counts_primary.tsv"), sep="\t")
        self.assertEqual(int(f.valid_cells.sum()), self.rs["same_rows_S13"]["folds"])
        self.assertEqual(int(f[f.valid_cells][["PL_R", "PL_L", "PN_R", "PN_L"]].sum().sum()), self.rs["same_rows_S13"]["targets"])
    def test_support_counts_reconcile(self):
        v, sp = self.rs["variants"], self.rs["support_vs_frozen"]
        for k, d in sp.items():
            self.assertEqual(d["targets_shared"] + d["targets_dropped"], v["frozen"]["targets_scored"])
            self.assertEqual(d["targets_shared"] + d["targets_added"], v[k]["targets_scored"])
    def test_every_variant_reports_instruction_offset(self):
        for k, d in self.rs["variants"].items(): self.assertLess(d["E3_lo"], d["E3_hi"]); self.assertEqual(d["E3_n"], 7)
    def test_coverage_rule_only_removes_targets(self):
        self.assertLessEqual(self.rs["variants"]["cover"]["targets_scored"], self.rs["variants"]["frozen"]["targets_scored"])

if __name__ == "__main__":
    unittest.main(verbosity=2)
