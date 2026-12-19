"""Fill INVESTIGATION_REPORT.template.md from registered values.
{{key}}   -> text of key in investigation/results/registry/result_registry_investigation.tsv
{{P:key}} -> value of the primary registry key as written in manuscript/numbers.tex (comment '% key <-')
@@NAME@@  -> contents of investigation/report_parts/NAME.md (also filled)
Missing keys are listed and abort the build (exit 1) so that no number is ever typed by hand.
Usage: python -I src/inv_report.py"""
import os, re, sys
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); INV = os.path.dirname(HERE); P5 = os.path.dirname(INV)
reg = {}
with open(f"{INV}/results/registry/result_registry_investigation.tsv", encoding="utf-8") as f:
    next(f)
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 4: reg[p[0]] = p[3]
prim = {}
with open(f"{P5}/manuscript/numbers.tex", encoding="utf-8") as f:
    for line in f:
        m = re.match(r"\\newcommand\{\\Num\w+\}\{(.*?)\}\s*%\s*(\S+)\s*<-", line)
        if m: prim[m.group(2)] = m.group(1)
def plain(s):
    return s.replace("$-$", "\u2212").replace("$+$", "+").replace("$", "").replace("\\%", "%")
missing = []
def sub(txt):
    def rep(m):
        k = m.group(1)
        if k.startswith("P:"):
            v = prim.get(k[2:])
        else:
            v = reg.get(k)
        if v is None: missing.append(k); return m.group(0)
        return plain(v)
    return re.sub(r"\{\{([^{}]+)\}\}", rep, txt)
tpl = open(f"{INV}/INVESTIGATION_REPORT.template.md", encoding="utf-8").read()
def part(m):
    p = f"{INV}/report_parts/{m.group(1).lower()}.md"
    if not os.path.exists(p): missing.append("@@" + m.group(1) + "@@"); return m.group(0)
    return open(p, encoding="utf-8").read().strip()
tpl = re.sub(r"@@([A-Z]+)@@", part, tpl)
out = sub(tpl)
if missing:
    print("MISSING:", sorted(set(missing))); sys.exit(1)
open(f"{INV}/INVESTIGATION_REPORT.md", "w", encoding="utf-8").write(out)
print("wrote INVESTIGATION_REPORT.md", len(out.split()), "words")
