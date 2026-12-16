"""Label adjudication for protocol/selectivity_transfer.md (as amended by Amendment 1).

Inputs : Kaggle output of optoevolution-selectivity-labels (candidate_labels.tsv, snippets.tsv, source_retrieval.tsv)
Output : decisions_pairs.tsv (protein x source), verified_labels.tsv (protein level), adjudication_summary.json

IMPORTANT: this is an AI-assisted reading of retrieved source text by the analyst. The per-source rules below record
what was read and why. No independent human reviewer has checked them. Every rule cites the paragraph index in the
retrieved text (fulltext/*.txt.gz) so a human can recheck it.

Categories per protein x source pair
  E  source text names the protein and reports its own ion-dependence / reversal-potential / permeability measurement
     that supports the catalogue class (abstract-level statements of own measurements count when the abstract states it)
  S  source text names the protein and states its broad class, without describing an own measurement in the retrieved text
  G  source (retrieved text) states a measured class for a named set that the catalogue assigns the protein to, but the
     protein itself is not named in the retrieved text (figure/supplement-only)
  X  source contradicts the catalogue class
  N  nothing usable (not named and no group statement, review article, thesis/unpublished, text not retrievable)
Usage: python -X utf8 -I adjudicate_labels.py <labels_dir> <out_dir>
"""
import csv, json, re, sys
from collections import Counter, defaultdict
from pathlib import Path

src, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
rd = lambda p: list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
cands = rd(src / "candidate_labels.tsv"); snips = rd(src / "snippets.tsv"); retr = {r["doi"]: r for r in rd(src / "source_retrieval.tsv")}
named = {(s["id"], s["doi"]): int(s["n_alias_paragraphs"]) > 0 for s in snips}

# rule kinds: 'E' named->E else G ; 'E_N' named->E else N ; 'S' named->S else N ; 'G' all G ; 'N' all N
R = {
 "10.1038/srep43358": ("E_N", "Er shift on Cl- to Asp- replacement reported for all tested ACR homologs (p7); Table 1 (p48-p50 rows) lists tested homologs; 'all exhibited anion selectivity' (p3)"),
 "10.1128/mBio.01656-21": ("E", "prasinophyte CCRs: Erev under varied H+/Na+/K+/Ca2+/Cl- (p17), H+-selective; stramenopile ACR group 'exclusively anion permeability' (p25); cryptophyte R3ACR1 anion permeability by APC (p30). Proteins not named in text but in the tested sets of Fig. 3/4 are G"),
 "10.1038/nmeth.2836": ("N", "proteins named, selectivity solutions described in Methods (p28) but no class statement or result in retrievable text"),
 "10.1038/s41467-019-11322-6": ("E", "Erev with Cl- depletion for the MerMAIDs (p9), 'MerMAIDs selectively conduct anions' (p20); MerMAIDs not individually named in text are G"),
 "10.1128/mbio.03039-22": ("E_N", "HcCCR and KCR homologs: bi-ionic Na+/K+ and NMDG+ Vrev (p6, p26, p30)"),
 "10.1523/ENEURO.0174-18.2018": ("S", "Er shift on Asp- substitution method (p23, p36, Table 1); only RapACR is a main subject"),
 "10.1101/2023.06.09.544329": ("E", "[Cl-]ex->Asp- and [Na+]ex->NMDG+ replacement, Erev near E_Cl for all tested ChRs (p20)"),
 "10.1101/2025.02.24.639930": ("E_N", "Asp- replacement shifts Vr (p5, Fig.1-supp 2) and Vr values (p8); NlCCR does not conduct anions, Na+ permeable (p23)"),
 "10.1128/mBio.00657-20": ("E_N", "Na+/NMG+ and Cl-/Asp- Erev shifts for four BCCRs (p41)"),
 "10.1016/j.cub.2020.09.056": ("G", "abstract only: viral and green algal ChRs act as ACRs when expressed in cultured cells; members not named in retrievable text"),
 "10.1016/j.bpj.2016.05.001": ("G", "abstract only: cryptophyte proteins are cation-conducting (Na+, H+); members not named in retrievable text"),
 "NO_DOI_PARSED": ("N", "thesis or unpublished source; not retrievable"),
 "10.1073/pnas.2005981117": ("G", "abstract/fragment only: new ACR families; members not named in retrievable text"),
 "10.1126/science.aaa7484": ("E_N", "IE curves and ion substitution for GtACR1/2 (p5)"),
 "10.1038/s41598-023-34687-7": ("S", "GtCCRs described as cation ChRs (p2); own selectivity values not located in retrieved text"),
 "10.1038/s41467-022-35373-4": ("E_N", "CoChR Ca2+/Na+/H+ permeation (p10); TsChR listed as CCR in Ca2+ imaging screen (p4)"),
 "10.1111/j.1751-1097.2011.01027.x": ("E_N", "Vr and pH dependence tested for CaChR1/CyChR1 vs proton-selective CrChR1 (p22)"),
 "10.1016/j.bpj.2013.01.002": ("N", "abstract on Schiff-base proton transfer; no selectivity statement"),
 "10.1101/2021.09.17.460684": ("E_N", "Erev and PX/PK ratios under physiological and ion-substitution conditions (p11-p12)"),
 "10.1126/sciadv.add7729": ("E_N", "K+ / Na+ / NMG+ photocurrents and Erev shifts for WiChR and B1ChR2 (Fig. 3, p15, p19)"),
 "10.2142/biophysico.14.0_57": ("S", "GtCCR4 reported as DTD cation channelrhodopsin (p0, p4); selectivity values not located"),
 "10.1126/science.aaw5202": ("E_N", "ChRmine reversal potential (p12)"),
 "10.1016/j.cell.2011.12.004": ("N", "review/primer, no primary measurement"),
 "10.1104/pp.109.143297": ("N", "abstract: expression and spectroscopy, no selectivity statement"),
 "10.1073/pnas.1936192100": ("E_N", "abstract: ChR2 is a cation-selective channel, permeability for monovalent and divalent cations (own functional expression)"),
 "10.1038/nn.2120": ("S", "abstract: VChR1 described as cation-conducting channelrhodopsin"),
 "10.1073/pnas.122243399": ("N", "abstract: in vivo currents in alga, no heterologous selectivity statement"),
 "10.1126/science.1072068": ("E_N", "abstract: expressed in oocytes, channel selectively permeable for protons"),
 "10.1074/jbc.M113.505495": ("E_N", "abstract: PsChR relative permeability for Na+ higher than CrChR2 (own measurement)"),
 "10.1128/mBio.00115-11": ("G", "MvChR1 not named in retrieved text; paper states algal ChRs function as cation channels (generic)"),
 "10.1038/s42003-021-01755-5": ("E_N", "Na+ replaced with other cations, permeability ratios (p14, p19)"),
 "10.1038/s41598-023-34125-8": ("E_N", "Cl- replaced with Br-, NO3-, SO4 2-; reversal at ~0 mV (p8-p9)"),
 "10.3389/fnmol.2022.976910": ("E_N", "Erev vs pH and Na/K permeability for HcCCR (p27, p34)"),
 "10.1016/j.jmb.2024.168844": ("S", "abstract: HulaCCR1 a novel BCCR (cation channelrhodopsin)"),
}
OVERRIDE = {  # (id, doi) -> (category, note)
 ("CHR01110", "10.1101/2025.02.24.639930"): ("X", "catalogue symbol NlACR labelled anion; source names this Nutomonas longa protein NlCCR and states it does not conduct anions and is Na+ permeable (p5, p23)"),
 ("CHR00070", "10.1523/ENEURO.0174-18.2018"): ("E", "RapACR/RsACR_665 is the main subject: Er shift on Asp- substitution"),
 ("CHR00441", "10.1038/s41467-022-35373-4"): ("S", "TsChR listed among CCRs in Ca2+-imaging screen (p4)"),
 ("CHR00174", "10.1128/mBio.00657-20"): ("S", "ChRmine/RlCCR1 named; not among the four BCCRs with Erev shifts (p41)"),
}
K_NOTE = "potassium";

def broad(r):
    return "anion" if r["currents"] == "anion channel" else "cation"

pairs = []
for c in cands:
    dois = c["refs"].split(";") if c["refs"] else ["NO_DOI_PARSED"]
    for d in dois:
        kind, note = R[d]
        nm = named.get((c["id"], d), False)
        if (c["id"], d) in OVERRIDE: cat, n2 = OVERRIDE[(c["id"], d)]; note2 = n2
        else:
            note2 = note
            if kind == "E": cat = "E" if nm else "G"
            elif kind == "E_N": cat = "E" if nm else "N"
            elif kind == "S": cat = "S" if nm else "N"
            elif kind == "G": cat = "G"
            else: cat = "N"
        if d != "NO_DOI_PARSED" and retr[d]["status"] in ("abstract_only", "fragment_only") and cat in ("E", "S") and not nm and kind in ("E_N", "S"):
            pass
        pairs.append(dict(id=c["id"], symbol=c["symbol"], catalogue_class=c["currents"], broad_class=broad(c), doi=d, category=cat, named_in_text=int(nm),
                          source_text=retr[d]["status"] if d in retr else "none", note=note2))
# abstract-level exception: sources whose retrieved text is only the abstract and whose abstract names a single protein
# (Nagel02/03, JBC13, nn.2120) are handled by the 'E_N'/'S' rule with alias presence; those with no alias hit in the
# abstract fall back below.
ABSTRACT_NAMED = {("CHR00340", "10.1073/pnas.1936192100"), ("CHR00351", "10.1126/science.1072068"), ("CHR00445", "10.1074/jbc.M113.505495"),
                  ("CHR00348", "10.1038/nn.2120"), ("CHR01087", "10.1016/j.jmb.2024.168844")}
for p in pairs:
    if (p["id"], p["doi"]) in ABSTRACT_NAMED and p["category"] == "N":
        kind = R[p["doi"]][0]; p["category"] = "E" if kind == "E_N" else "S"; p["named_in_text"] = 1
        p["note"] += " [abstract of the cited paper concerns this protein]"

by = defaultdict(list)
for p in pairs: by[p["id"]].append(p)
ENG = re.compile(r"mutant|chimera|chimeric|engineered|point mutation", re.I)  # Amendment 1 A8: "variant of" removed after reading B1ChR2 comment
vl = []
for c in cands:
    ps = by[c["id"]]; cats = Counter(p["category"] for p in ps)
    sup = [p for p in ps if p["category"] in ("E", "S")]
    if cats["X"] and sup: st = "contested"
    elif cats["X"]: st = "contradicted"
    elif cats["E"]: st = "verified_E"
    elif cats["S"]: st = "verified_S"
    elif cats["G"]: st = "group_level"
    else: st = "unverified"
    eng = int(bool(ENG.search(c["constructs"] + " " + c["other_comments"])))
    vl.append(dict(id=c["id"], symbol=c["symbol"], species=c["species"], taxonomic_group=c["taxonomic_group"], catalogue_class=c["currents"], label=broad(c),
                   cation_selectivity_field=c["cation_selectivity"], is_potassium=int(c["currents"] == "potassium channel"),
                   is_proton=int("proton" in c["cation_selectivity"].lower()), status=st, engineered=eng,
                   verified_studies=";".join(sorted({p["doi"] for p in sup})), n_E=cats["E"], n_S=cats["S"], n_G=cats["G"], n_X=cats["X"], n_N=cats["N"],
                   domain_sha256=c["domain_sha256"], all_sources=c["refs"],
                   evidence="; ".join(f"{p['category']}:{p['doi']}" for p in ps)))
# rule-development proteins (frozen definition + Amendment 1): proteins whose wild type is characterised in the main text
# of Wietek 2014, Berndt 2014, Kim 2018 or Govorunova 2017 (the sources of rules M1, M2, M2b)
DEV_SYMBOLS = {"GtACR1", "GtACR2", "CrChR2", "PsuACR1"}
gov17 = {p["id"] for p in pairs if p["doi"] == "10.1038/srep43358"}
for v in vl:
    first = re.split(r"[,\[]", v["symbol"])[0].strip()
    v["rule_development"] = int(first in DEV_SYMBOLS or v["id"] in gov17)

def tsv(name, rows):
    with (out / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
tsv("decisions_pairs.tsv", pairs); tsv("verified_labels.tsv", vl)
summ = dict(n_candidates=len(vl), status=dict(Counter(v["status"] for v in vl)),
            status_by_class={f"{s}|{l}": n for (s, l), n in Counter((v["status"], v["label"]) for v in vl).items()},
            P_n=sum(v["status"] in ("verified_E", "verified_S") and not v["engineered"] for v in vl),
            P_by_class=dict(Counter(v["label"] for v in vl if v["status"] in ("verified_E", "verified_S"))),
            P_potassium=sum(v["status"] in ("verified_E", "verified_S") and v["is_potassium"] for v in vl),
            P_proton=sum(v["status"] in ("verified_E", "verified_S") and v["is_proton"] for v in vl),
            engineered_flagged=[v["id"] for v in vl if v["engineered"]],
            n_dev_in_P=sum(v["rule_development"] and v["status"] in ("verified_E", "verified_S") for v in vl),
            pair_categories=dict(Counter(p["category"] for p in pairs)))
(out / "adjudication_summary.json").write_text(json.dumps(summ, indent=1))
print(json.dumps(summ, indent=1))
