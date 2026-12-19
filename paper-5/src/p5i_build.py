"""Build the manuscript: tables, numbers, references.tex, then tectonic (two passes). python -I src/p5i_build.py"""
import os, re, sys, subprocess
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.abspath(os.path.join(HERE, "..")); M = os.path.join(P, "manuscript")
PY = sys.executable
for scr in ("p5i_register.py", "p5i_tables.py"):
    r = subprocess.run([PY, "-I", os.path.join(HERE, scr)], capture_output=True, text=True, encoding="utf-8"); print(scr, r.returncode, (r.stdout or "")[-120:].strip(), (r.stderr or "")[-300:])
    if r.returncode: sys.exit(r.returncode)
tex = open(os.path.join(M, "main.tex"), encoding="utf-8").read()
order = []
for m in re.finditer(r"\\cite\{([^}]*)\}", tex):
    for k in m.group(1).split(","):
        k = k.strip()
        if k not in order: order.append(k)
bib = {}
txt = open(os.path.join(M, "refs.bib"), encoding="utf-8").read()
for chunk in re.split(r"(?m)^@article\{", txt)[1:]:
    key, body = chunk.split(",", 1)
    bib[key.strip()] = dict(re.findall(r"(\w+)\s*=\s*\{((?:[^{}]|\{[^{}]*\})*)\}", body))
def fmt_auth(a):
    names = [x.strip() for x in a.split(" and ")]
    out = []
    for n in names:
        if n == "others": out.append("et al."); continue
        last, first = [x.strip() for x in n.split(",")]; ini = "".join(w[0] for w in re.split(r"[ .\-]+", first) if w)
        out.append(f"{last} {ini}")
    if len(out) > 6: out = out[:6] + ["et al."]
    return ", ".join(out)
ABBR = {"Nature": "Nature", "Neuron": "Neuron", "Cell": "Cell", "Neuroscience Bulletin": "Neurosci Bull", "Nature Neuroscience": "Nat Neurosci", "PLoS Biology": "PLoS Biol", "eLife": "eLife",
        "Journal of Pharmacokinetics and Biopharmaceutics": "J Pharmacokinet Biopharm", "Social Psychological and Personality Science": "Soc Psychol Personal Sci", "The Annals of Statistics": "Ann Stat", "Ecography": "Ecography", "The Journal of Neuroscience": "J Neurosci", "Cell Reports": "Cell Rep"}
lines = []
for k in order:
    b = bib[k]; pages = b.get("pages", "").replace("--", "--")
    lines.append(f"\\bibitem{{{k}}} {fmt_auth(b['author']).rstrip('.')}. {b['title']}. {ABBR[b['journal']]}. {b['year']};{b['volume']}:{pages}. doi: \\url{{{b['doi']}}}".replace("{\\\"u}", "\\\"u").replace("&", "\\&"))
open(os.path.join(M, "references.tex"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("refs", len(order), "uncited in bib:", sorted(set(bib) - set(order)))
TECT = os.environ.get("TECTONIC", "tectonic")  # path to the tectonic executable
for i in range(2):
    r = subprocess.run([TECT, "--only-cached", "-X", "compile", "main.tex"] if False else [TECT, "--only-cached", "main.tex"], cwd=M, capture_output=True, text=True, encoding="utf-8", errors="replace")
    print("tectonic pass", i + 1, r.returncode)
    if r.returncode: print(r.stderr[-1500:]); sys.exit(r.returncode)
ok = os.path.exists(os.path.join(M, "main.pdf")); print(ok); sys.exit(0 if ok else 1)
