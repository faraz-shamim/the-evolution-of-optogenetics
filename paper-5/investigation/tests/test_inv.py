"""Tests of the exploratory investigation code on synthetic fixtures (test data only; never used in a reported result) and consistency checks on saved outputs.
Run: python -I tests/test_inv.py"""
import os, sys, json, unittest
HERE = os.path.dirname(os.path.abspath(__file__)); INV = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(INV, "src"))
import numpy as np, pandas as pd
import inv_core as ic

def synth(n=320, seed=0, signal=3.0, n_units=8):
    rng = np.random.default_rng(seed)
    pos = np.arange(n); start = pos * 8.0
    instr = rng.choice(["L", "R"], n)
    tr = pd.DataFrame(dict(session="syn", subject_id="a0", id=pos + 1, is_good=1, type=np.where(instr == "R", "lick right", "lick left"), pole_in_time=start + 0.57, pole_out_time=start + 1.87,
                           cue_start_time=start + 3.17, response="correct", start_time=start, stim_present=0, pos=pos))
    t = ic.build_status_alm(tr)
    spikes = []
    for u in range(n_units):
        st = []
        for i in range(n):
            base = 5.0 + (signal * (1 if instr[i] == "R" else 0) if u < n_units // 2 else 0.0)
            k = rng.poisson(base * 5.3); st.append(start[i] + np.sort(rng.uniform(0, 5.3, k)))
        spikes.append(np.sort(np.concatenate(st)))
    units = pd.DataFrame(dict(id=np.arange(n_units), cell_type=["Wide width spiking"] * n_units))
    return (t, units, spikes), instr

class TestDecoders(unittest.TestCase):
    def test_planted_signal_recovered(self):
        S, _ = synth(); P, d = ic.decode_session(S, "syn", "W1")
        for dec in ic.DECODERS:
            a, _n = ic.session_auc(P[P.decoder == dec]); self.assertGreater(a, 0.8, dec)
    def test_null_is_near_chance(self):
        S, _ = synth(signal=0.0, seed=3); P, d = ic.decode_session(S, "syn", "W1")
        for dec in ic.DECODERS:
            a, _n = ic.session_auc(P[P.decoder == dec]); self.assertLess(abs(a - 0.5), 0.09, dec)
    def test_logistic_selects_grid_value_and_positive_direction(self):
        rng = np.random.default_rng(1); n = 160; y = np.repeat([0, 1], n // 2); X = rng.normal(5, 1, (n, 5)); X[y == 1, :2] += 1.0
        mu, sd = X.mean(0), X.std(0, ddof=1); Z = (X - mu) / sd
        fn, info = ic.fit_d1(Z, y, X, np.arange(n), dict(raw_all=X, sess="syn", win="W1", subsample=None, rep=0, block=0))
        self.assertIn(info["C"], ic.LR_GRID); s = fn(Z); self.assertGreater(s[y == 1].mean(), s[y == 0].mean())
    def test_d1_inner_screen_and_draw_use_inner_training_rows_only(self):
        rng = np.random.default_rng(5); n = 200; X = rng.normal(6, 1, (n, 7)); X[:, 3] = 7.0
        te = np.zeros(n, bool); te[60:100] = True; tr = ~te
        X[te, 3] = rng.normal(7, 1, te.sum())                 # unit 3 is constant in the inner training rows and varies only in the holdout
        for m in (None, 3):
            ctx = dict(raw_all=X, sess="syn", win="W1", subsample=m, rep=2, block=1)
            c0, mu0, sd0 = ic.inner_features(X, tr, ctx, 0)
            self.assertNotIn(3, list(c0))                     # screened out from the training rows alone
            X2 = X.copy(); X2[te] = rng.normal(0, 50, (te.sum(), X.shape[1]))   # change the rates in the inner holdout only
            ctx2 = dict(ctx, raw_all=X2)
            c1, mu1, sd1 = ic.inner_features(X2, tr, ctx2, 0)
            self.assertTrue(np.array_equal(c0, c1) and np.allclose(mu0, mu1) and np.allclose(sd0, sd1))
            if m: self.assertEqual(len(c0), m)
    def test_d1_choice_of_C_ignores_inner_holdout_screen(self):
        rng = np.random.default_rng(6); n = 200; y = np.repeat([0, 1], n // 2); rng.shuffle(y); X = rng.normal(6, 1, (n, 6)); X[y == 1, :2] += 0.8
        mu, sd = X.mean(0), X.std(0, ddof=1); Z = (X - mu) / sd
        ctx = dict(raw_all=X, sess="syn", win="W1", subsample=None, rep=0, block=0)
        _, info = ic.fit_d1(Z, y, X, np.arange(n), ctx)
        self.assertIn(info["C"], ic.LR_GRID); self.assertGreater(info["inner_folds"], 0)
    def test_held_out_labels_do_not_enter_scores(self):
        """scores of the targets of a block must not change when the instruction labels of that block (and nothing else used in its fold) are changed"""
        S, instr = synth(seed=5); t = S[0]
        P0, _ = ic.decode_session(S, "syn", "W1", decoders=("D0", "D2"))
        b = P0.block.iloc[0]; tb = P0[P0.block == b]
        t2 = t.copy(); inb = t2.pos.isin(tb.pos.unique()); t2.loc[inb, "instr"] = np.where(t2.loc[inb, "instr"] == "R", "L", "R")
        P1, _ = ic.decode_session((t2, S[1], S[2]), "syn", "W1", decoders=("D0", "D2"))
        a = P0[P0.block == b].sort_values(["decoder", "pos"]).score.values; c = P1[P1.block == b].sort_values(["decoder", "pos"]).score.values
        self.assertTrue(np.allclose(a, c, atol=1e-12))
    def test_purge_zone_does_not_enter_scores(self):
        S, _ = synth(seed=6); t = S[0]
        P0, _ = ic.decode_session(S, "syn", "W1", decoders=("D0", "D1", "D2"))
        b = int(P0.block.iloc[len(P0) // 2]); pb = t.pos[P0[P0.block == b].pos.unique()]
        lo, hi = P0[P0.block == b].pos.min(), P0[P0.block == b].pos.max()
        # corrupt the labels of the two trials just outside the first and the last target position of the block only if they lie outside the block
        edges = np.linspace(t.pos[t.active].min(), t.pos[t.active].max() + 1, 6); lo_b, hi_b = edges[b], edges[b + 1] - 1
        zone = t.pos.isin([lo_b - 2, lo_b - 1, hi_b + 1, hi_b + 2]) & ((t.pos < lo_b) | (t.pos > hi_b))
        t2 = t.copy(); t2.loc[zone, "instr"] = np.where(t2.loc[zone, "instr"] == "R", "L", "R")
        P1, _ = ic.decode_session((t2, S[1], S[2]), "syn", "W1", decoders=("D0", "D1", "D2"))
        a = P0[P0.block == b].sort_values(["decoder", "pos"]).score.values; c = P1[P1.block == b].sort_values(["decoder", "pos"]).score.values
        self.assertTrue(np.allclose(a, c, atol=1e-12))
    def test_subsampling_uses_requested_size_and_is_deterministic(self):
        S, _ = synth(n_units=10, seed=7)
        P, d = ic.decode_session(S, "syn", "W1", decoders=("D0", "D2"), subsample=3, reps=4); P2, _ = ic.decode_session(S, "syn", "W1", decoders=("D0", "D2"), subsample=3, reps=4)
        self.assertTrue((P.n_units == 3).all()); self.assertTrue(np.allclose(P.score.values, P2.score.values)); self.assertEqual(P.rep.nunique(), 4)

class TestSavedOutputs(unittest.TestCase):
    def test_d0_reproduces_saved_readout(self):
        r = json.load(open(os.path.join(INV, "results", "verification", "d0_reproduction.json")))
        self.assertEqual(r["n_new"], r["n_ref"]); self.assertEqual(r["only_new"], 0); self.assertEqual(r["only_ref"], 0); self.assertLess(r["max_abs_diff_scaled"], 1e-9)
    def test_injection_shift_is_exact(self):
        r = json.load(open(os.path.join(INV, "results", "injection", "exactness_check.json")))
        self.assertTrue(all(x["abs_err"] < 1e-9 for x in r["exactness"]))
    def test_injection_null_rate_is_plausible(self):
        R = pd.read_csv(os.path.join(INV, "results", "injection", "injection_summary.tsv"), sep="\t")
        self.assertLess(abs(R.p_ci95_excludes_zero.iloc[0] - 0.05), 0.03); self.assertTrue((np.diff(R.p_ci95_excludes_zero.values) > 0).all())

if __name__ == "__main__":
    unittest.main(verbosity=2)
