import sys, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
rec, out = sys.argv[1], sys.argv[2]
t = pd.read_csv(f"{rec}/resumen_MOTUs.tsv", sep="\t")
inf = {"16S": ["bPTP"], "28Sa": [], "28Sb": ["bPTP", "GMYC"], "COI": ["bPTP", "ASAP"]}
t["lab"] = [f"{m} {x}" + ("" if x in inf[m] else " *") for m, x in zip(t.marcador, t.metodo)]
t = t.iloc[::-1]
cats = [("congruentes", "Congruent", "#3f9d5a"), ("splitting", "Splitting", "#2a6fb0"),
        ("lumping", "Lumping", "#e0882b"), ("lumping_y_splitting", "Lumping + splitting", "#8a63b5")]
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 5), gridspec_kw={"width_ratios": [1.2, 1]})
left = [0]*len(t)
for c, n, col in cats:
    a.barh(t.lab, t[c], left=left, color=col, label=n, height=0.65); left = [l+v for l, v in zip(left, t[c])]
a.set_xlabel("Nominal species (count)"); a.set_title("Status of each nominal species", fontsize=11, loc="left")
a.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0, -0.13), ncol=4); a.spines[["top", "right"]].set_visible(False)
y = range(len(t))
b.scatter(t.especies_nominales, y, color="#555", label="Nominal species", zorder=3)
b.scatter(t.MOTUs_ingroup, y, color="#c4453c", label="MOTUs", zorder=3)
for i, (s, m) in enumerate(zip(t.especies_nominales, t.MOTUs_ingroup)): b.plot([s, m], [i, i], color="#bbb", zorder=1)
b.set_yticks(list(y)); b.set_yticklabels([]); b.set_xscale("log"); b.set_xlabel("Count (log scale)")
b.set_title("MOTUs vs nominal species", fontsize=11, loc="left"); b.legend(frameon=False, fontsize=8)
b.spines[["top", "right"]].set_visible(False)
fig.text(0.01, 0.01, "Binomial level, ingroup only. * = degenerate method for that marker (MOTUs < 0.5 x nominal species), not used in the catalogue. "
         "ASAP not reported for 16S (241 groups / 317 sequences).\nCOI bPTP from the 500,000-generation run (ESS 141; a 2,000,000-generation run is in progress).", fontsize=7.5)
fig.tight_layout(rect=(0, 0.09, 1, 1))
for e in ("pdf", "png"): fig.savefig(f"{out}/esquema_resumen_metodos.{e}", dpi=200)
