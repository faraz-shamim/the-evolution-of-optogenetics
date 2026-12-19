"""Run the full chain from the raw NWB files. Usage: P5I_RAW=<dir with the 137 .nwb files> python -I src/p5i_run_all.py [--full]
Writes into ../results and ../figures relative to this file (copy src/, tests/, protocol/ and manuscript/ (source files) to a fresh directory for a clean re-run; the pinned
results/data_manifest/nwb_assets_manifest.tsv and manuscript/refs.bib are inputs and must be copied too).
Without --full only the analysis steps run. With --full the figures, registry, tables and manuscript build (needs TECTONIC=<tectonic executable>) and the unit tests follow.
Every step must exit 0; the first failure stops the run with its exit code."""
import os, sys, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.abspath(os.path.join(HERE, ".."))
for d in ("results/inventory", "results/pairs", "results/benchmark", "results/endpoint", "results/revision_r1", "results/respecified", "results/data_manifest", "figures", "logs"): os.makedirs(os.path.join(P, d), exist_ok=True)
STEPS = [("p5i_inventory.py", []), ("p5i_pairs.py", []), ("p5i_stageA.py", []), ("p5i_stageB.py", ["all"]), ("p5i_checks.py", []), ("p5i_psth.py", []), ("p5i_e4_sens.py", []), ("p5i_revision_r1.py", []), ("p5i_coverage_check.py", []), ("p5i_timing_check.py", []), ("p5i_respecified.py", []), ("p5i_manifest.py", ["verify", os.environ.get("P5I_RAW", "")])]
if "--full" in sys.argv: STEPS += [("p5i_figures.py", []), ("p5i_build.py", []), (os.path.join("..", "tests", "test_p5i.py"), [])]
for scr, args in STEPS:
    t = time.time(); r = subprocess.run([sys.executable, "-I", os.path.join(HERE, scr)] + args, capture_output=True, text=True, encoding="utf-8", errors="replace")
    open(os.path.join(P, "logs", os.path.basename(scr) + ".log"), "w", encoding="utf-8").write(r.stdout + "\n--stderr--\n" + r.stderr)
    print(f"{scr}: exit {r.returncode}, {time.time()-t:.0f}s", flush=True)
    if r.returncode: sys.exit(r.returncode)
print("done")
