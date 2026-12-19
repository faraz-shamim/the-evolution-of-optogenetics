"""Run the exploratory investigation end to end. Usage: P5I_RAW=<dir with the DANDI:000009 .nwb files> python -I src/inv_run_all.py [--from-predictions]
Default: decoding from the raw files (thalamus and ALM; main, choice and population-size modes; about 2.5 h on 2 CPU cores, the population-size mode dominates) followed by the summaries.
--from-predictions: skip decoding (and the raw-file D0 reproduction check) and regenerate every summary, the decision readings, the injection analysis and the registry from the saved predictions in results/decoding (minutes).
Every step must exit 0 or the run stops. Seeds are fixed in inv_core (SEED2 = 20261217)."""
import os, sys, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__)); INV = os.path.abspath(os.path.join(HERE, ".."))
os.makedirs(os.path.join(INV, "logs"), exist_ok=True)
py = [sys.executable, "-I"]
DECODE = [("inv_run.py", [c, m]) for c in ("thal", "alm") for m in ("main", "choice", "size")]
SUMMARISE = [("verify_d0.py", []), ("inv_summarise.py", []), ("inv_decision.py", []), ("inv_choice.py", ["thal"]), ("inv_choice.py", ["alm"]), ("inv_size.py", ["thal"]), ("inv_size.py", ["alm"]), ("inv_support.py", []), ("inv_inject.py", []), ("inv_register.py", []), (os.path.join("..", "tests", "test_inv.py"), [])]
FROM_PRED = "--from-predictions" in sys.argv
# verify_d0.py re-decodes from the raw files, so it is skipped with --from-predictions (its saved result is results/verification/d0_reproduction.json)
steps = ([] if FROM_PRED else DECODE) + [x for x in SUMMARISE if not (FROM_PRED and x[0] == "verify_d0.py")]
for scr, args in steps:
    t = time.time(); r = subprocess.run(py + [os.path.join(HERE, scr)] + args, capture_output=True, text=True, encoding="utf-8", errors="replace")
    open(os.path.join(INV, "logs", f"all_{os.path.basename(scr)}_{'_'.join(args)}.log"), "w", encoding="utf-8").write(r.stdout + "\n--stderr--\n" + r.stderr)
    print(f"{scr} {' '.join(args)}: exit {r.returncode}, {time.time()-t:.0f}s", flush=True)
    if r.returncode: sys.exit(r.returncode)
print("done")
