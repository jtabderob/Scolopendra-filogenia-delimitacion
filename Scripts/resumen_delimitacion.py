"""Deliverable 2.3: resumen_delimitacion.csv / .xlsx from the v4 results."""
import sys, re, glob, os, pandas as pd
S, out = sys.argv[1], sys.argv[2]
rec = f"{S}/reconciliacion_v4_binomial"
inf = {"16S": ["bPTP"], "28Sa": [], "28Sb": ["bPTP", "GMYC"], "COI": ["bPTP", "ASAP"]}
t = pd.read_csv(f"{rec}/resumen_MOTUs.tsv", sep="\t")
conv = pd.read_csv(sys.argv[3], sep="\t")
conv["marcador"] = conv.corrida.str.replace("resultados_bPTP_", "").str.replace("_2M", "")
mod, size = {}, {}
for m in ["16S", "28Sa", "28Sb", "COI"]:
    txt = open(f"{S}/arboles/{m}_trim.fasta.iqtree").read()
    mod[m] = re.search(r"Best-fit model according to BIC: (\S+)", txt).group(1)
    a = re.search(r"Input data: (\d+) sequences with (\d+)", txt); size[m] = f"{a.group(1)} x {a.group(2)}"
rand = {}
for m in inf:
    c = pd.read_csv(f"{rec}/{m}_concordancia_metodos.tsv", sep="\t")
    for _, r in c.iterrows():
        rand.setdefault((m, r.metodo_A), []).append(f"{r.metodo_B} {r.indice_Rand:.3f}")
        rand.setdefault((m, r.metodo_B), []).append(f"{r.metodo_A} {r.indice_Rand:.3f}")
rows = []
for _, r in t.iterrows():
    m, x = r.marcador, r.metodo
    d = dict(marker=m, method=x, used_in_catalogue="yes" if x in inf[m] else "no (degenerate)",
             ingroup_sequences=r.secuencias_asignadas_ingroup, MOTUs=r.MOTUs_ingroup,
             nominal_species=r.especies_nominales, MOTUs_per_species=round(r.MOTUs_ingroup / r.especies_nominales, 2),
             congruent=r.congruentes, splitting=r.splitting, lumping=r.lumping, lumping_and_splitting=r.lumping_y_splitting,
             Rand_index_vs=", ".join(rand.get((m, x), [])) or "NA",
             alignment_seqs_x_sites=size[m], ML_model_BIC=mod[m])
    if x == "bPTP":
        c = conv[conv.marcador == m].iloc[0]
        d.update(bPTP_generations="2,000,000" if m=="COI" else "500,000", bPTP_ESS=round(c.ESS, 1), bPTP_Geweke_z=c.Geweke_z, bPTP_convergence="converged" if c.veredicto == "converge" else "check (ESS<200)")
    rows.append(d)
rows.append(dict(marker="16S", method="ASAP", used_in_catalogue="no (over-split)", MOTUs=241, ingroup_sequences=317, nominal_species=30, MOTUs_per_species=round(241/30, 2),
                 Rand_index_vs="NA", alignment_seqs_x_sites=size["16S"], ML_model_BIC=mod["16S"]))
R = pd.DataFrame(rows)
for c in ["nominal_species","congruent","splitting","lumping","lumping_and_splitting"]: R[c] = R[c].astype("Int64")
R = R.sort_values(["marker","method"], key=lambda c: c.map({"bPTP":0,"ASAP":1,"GMYC":2}).fillna(c) if c.name=="method" else c).reset_index(drop=True)
R.to_csv(f"{out}/resumen_delimitacion.csv", index=False)
# per species, wide
L = []
for f in sorted(glob.glob(f"{rec}/*_estado_por_especie.tsv")):
    m = os.path.basename(f).split("_")[0]; e = pd.read_csv(f, sep="\t"); e["col"] = m + " " + e.metodo; L.append(e)
E = pd.concat(L)
W1 = E.pivot_table(index="especie_nominal", columns="col", values="estado", aggfunc="first")
W2 = E.pivot_table(index="especie_nominal", columns="col", values="n_MOTUs", aggfunc="first").add_suffix(" MOTUs")
W = pd.concat([W1, W2], axis=1); W = W[sorted(W.columns)].reset_index().rename(columns={"especie_nominal": "species"})
notes = pd.DataFrame({"note": [
 "Scolopendra v4 reanalysis (GenBank download of 18 Dec 2026). Binomial level; ingroup only.",
 "used_in_catalogue: only methods whose MOTU count is at least half the number of nominal species are used for deliverable 1.2.",
 "16S: ASAP best partition gave 241 groups for 317 sequences (intraspecific 16S distances 8-19%); 16S lineages = bPTP only.",
 "28Sa: both methods lump most species (4 and 2 MOTUs for 14 species); not used for species limits.",
 "bPTP: 500,000 generations for 16S, 28Sa and 28Sb; 2,000,000 for COI (the 500,000 run gave ESS 141). Both COI runs give the same ML partition (162 groups incl. outgroup and excluded sequences), so the MOTUs are unchanged.",
 "Rand index: pairwise agreement between the partitions of two methods over the same sequences (1 = identical).",
 "States: Congruente = 1 MOTU = 1 species; Splitting = species split into several MOTUs; Lumping = MOTU shared with other species; both = Lumping y splitting.",
 "Re-identifications applied before delimitation: see scripts/equivalencias_nombres_binomial.tsv (e.g. JF700178-179 as S. mutilans following Han et al. 2018; S. cf. amazonica as S. morsitans)."]})
with pd.ExcelWriter(f"{out}/resumen_delimitacion.xlsx", engine="openpyxl") as w:
    R.to_excel(w, "summary_by_marker_method", index=False)
    W.to_excel(w, "status_by_species", index=False)
    pd.concat([pd.read_csv(f"{rec}/{m}_concordancia_metodos.tsv", sep="\t").assign(marker=m) for m in inf]).to_excel(w, "method_concordance", index=False)
    notes.to_excel(w, "notes", index=False)
    for ws in w.book.worksheets:
        ws.freeze_panes = "B2"
        for col in ws.columns:
            ws.column_dimensions[col[0].column_letter].width = min(48, max(10, max(len(str(c.value or "")) for c in col) + 2))
print(R.to_string())
