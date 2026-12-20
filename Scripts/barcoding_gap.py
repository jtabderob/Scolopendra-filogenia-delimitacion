#!/usr/bin/env python3
"""
barcoding_gap.py — Barcoding gap por especie nominal y por linaje (MOTU de consenso bPTP∩ASAP).

Uso:
  python3 barcoding_gap.py --alineamiento COI_v2_trim.fasta \
      --motus reconciliacion_armonizada_binomial/COI_MOTUs_por_secuencia.tsv \
      --marcador COI --salida barcoding_gap

  --alineamiento  FASTA ALINEADO y recortado (el mismo que usó para el árbol). El outgroup se descarta.
  --motus         <m>_MOTUs_por_secuencia.tsv de reconciliar_motus.py (columnas clave, etiqueta,
                  especie_nominal, bPTP, ASAP...). De aquí salen los nombres ya armonizados.
  --excluir       (opcional) secuencias_mal_identificadas.txt
  --distancia     k2p (def.) o p
  --metodos       columnas que definen el linaje (def. bPTP,ASAP). El linaje es la intersección:
                  dos secuencias son del mismo linaje sólo si TODOS los métodos las agrupan juntas.

Distancias por pares con eliminación por pares (gaps y ambigüedades se ignoran en cada par);
pares con < --min-sitios sitios comparables quedan como NA.

Salidas en <salida>/:
  <m>_gap_especies.tsv    por especie: n, intra máx/media, vecino más cercano (NN), dist. NN, gap, estado
  <m>_gap_linajes.tsv     lo mismo por linaje, con las especies nominales que contiene
  <m>_resumen_gap.txt     conteos y umbral sugerido (mínimo de la distribución de distancias)
  <m>_gap_{especies,linajes}.{png,pdf,svg}   histograma intra vs inter + gráfico de Meier (intra máx vs NN)
"""
import argparse, collections, os, re, sys
import numpy as np

RE_ACC = re.compile(r"^([A-Z]{1,2})[-_]?(\d{5,8})")


def clave(e):
    e = e.strip().strip("'\"").lstrip(">").split()[0]
    if re.search(r"outgroup", e, re.I):
        return "OUTGROUP"
    m = re.match(r"^([A-Z])-(\d{5,8})", e)
    if m:
        return f"{m.group(1)}N{m.group(2)}"
    m = RE_ACC.match(e)
    return f"{m.group(1)}{m.group(2)}" if m else e


def leer_fasta(ruta):
    seqs, k = collections.OrderedDict(), None
    for ln in open(ruta, encoding="utf-8", errors="replace"):
        ln = ln.strip()
        if ln.startswith(">"):
            k = ln[1:]; seqs[k] = []
        elif k is not None:
            seqs[k].append(ln.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def matriz_distancias(seqs, modelo="k2p", min_sitios=100):
    cod = {"A": 0, "G": 1, "C": 2, "T": 3, "U": 3}
    L = {len(s) for s in seqs}
    if len(L) != 1:
        sys.exit(f"ERROR: las secuencias no tienen la misma longitud ({sorted(L)[:5]}...). "
                 "¿Es un alineamiento?")
    X = np.array([[cod.get(c, 9) for c in s] for s in seqs], dtype=np.int8)
    valido = X < 9
    pur = (X == 0) | (X == 1)
    n = len(seqs)
    D = np.full((n, n), np.nan)
    for i in range(n):
        v = valido[i] & valido[i:]
        nsit = v.sum(1)
        dif = (X[i] != X[i:]) & v
        P = (dif & (pur[i] == pur[i:])).sum(1) / np.maximum(nsit, 1)  # transiciones
        Q = (dif & (pur[i] != pur[i:])).sum(1) / np.maximum(nsit, 1)  # transversiones
        if modelo == "p":
            d = P + Q
        else:
            with np.errstate(divide="ignore", invalid="ignore"):
                a = 1 - 2 * P - Q
                b = 1 - 2 * Q
                d = -0.5 * np.log(a) - 0.25 * np.log(b)
                d[(a <= 0) | (b <= 0)] = np.nan  # saturación
        d[nsit < min_sitios] = np.nan
        D[i, i:] = d
        D[i:, i] = d
    np.fill_diagonal(D, 0.0)
    return D


def evaluar(grupos, D, etiquetas_grupo):
    """grupos: lista con el grupo de cada secuencia. Devuelve filas por grupo."""
    g = np.array(grupos)
    filas = []
    for G in sorted(set(grupos), key=lambda x: (-int((g == x).sum()),
                                            [int(t) if t.isdigit() else t for t in re.split(r'(\d+)', x)])):
        dentro = g == G
        idx = np.where(dentro)[0]
        n = len(idx)
        intra = D[np.ix_(idx, idx)][np.triu_indices(n, 1)] if n > 1 else np.array([])
        intra = intra[~np.isnan(intra)]
        fuera = np.where(~dentro)[0]
        sub = D[np.ix_(idx, fuera)]
        if sub.size and not np.all(np.isnan(sub)):
            j = np.nanargmin(sub)
            nn_d = float(sub.flat[j]); nn = grupos[fuera[j % len(fuera)]]
        else:
            nn_d, nn = np.nan, "NA"
        imax = float(intra.max()) if intra.size else np.nan
        imed = float(intra.mean()) if intra.size else np.nan
        gap = nn_d - imax if n > 1 else np.nan
        if n == 1:
            estado = "singleton"
        elif np.isnan(gap):
            estado = "NA"
        elif gap > 0:
            estado = "gap"
        else:
            estado = "sin_gap"
        filas.append(dict(grupo=G, n=n, intra_max=imax, intra_media=imed, vecino=nn,
                          dist_vecino=nn_d, gap=gap, estado=estado,
                          contenido=etiquetas_grupo.get(G, "")))
    return filas


def distribuciones(grupos, D):
    g = np.array(grupos)
    iu = np.triu_indices(len(g), 1)
    mismo = (g[:, None] == g[None, :])[iu]
    d = D[iu]
    ok = ~np.isnan(d)
    return d[ok & mismo], d[ok & ~mismo]


def umbral_sugerido(intra, inter):
    """Mínimo del histograma combinado entre la moda intra y la moda inter (método 'local minimum')."""
    todas = np.concatenate([intra, inter])
    if todas.size < 10:
        return np.nan
    h, b = np.histogram(todas, bins=np.linspace(0, np.percentile(todas, 99), 60))
    cen = (b[:-1] + b[1:]) / 2
    lo = np.median(intra) if intra.size else 0
    hi = np.median(inter) if inter.size else cen[-1]
    ventana = (cen > lo) & (cen < hi)
    if not ventana.any():
        return np.nan
    return float(cen[ventana][np.argmin(h[ventana])])


def figura(intra, inter, filas, titulo, base, umbral):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    bins = np.linspace(0, max(np.nanmax(inter) if inter.size else 0.1,
                              np.nanmax(intra) if intra.size else 0.1), 50)
    ax[0].hist(inter, bins=bins, color="#9aa5b1", label=f"Inter (n={inter.size})")
    ax[0].hist(intra, bins=bins, color="#d1495b", alpha=.85, label=f"Intra (n={intra.size})")
    if not np.isnan(umbral):
        ax[0].axvline(umbral, ls="--", c="k", lw=1)
        ax[0].text(umbral, ax[0].get_ylim()[1] * .95, f" {umbral:.3f}", va="top", fontsize=8)
    ax[0].set_xlabel("Distancia genética"); ax[0].set_ylabel("Pares de secuencias")
    ax[0].set_yscale("log"); ax[0].legend(frameon=False, fontsize=8)
    ax[0].set_title("Distribución de distancias", fontsize=10)
    x = [f["intra_max"] for f in filas if f["n"] > 1 and not np.isnan(f["gap"])]
    y = [f["dist_vecino"] for f in filas if f["n"] > 1 and not np.isnan(f["gap"])]
    nom = [f["grupo"] for f in filas if f["n"] > 1 and not np.isnan(f["gap"])]
    col = ["#2e86ab" if b > a else "#d1495b" for a, b in zip(x, y)]
    ax[1].scatter(x, y, c=col, s=22, edgecolor="k", lw=.3)
    lim = max(x + y + [0.01]) * 1.05
    ax[1].plot([0, lim], [0, lim], "k--", lw=.8)
    ax[1].set_xlim(0, lim); ax[1].set_ylim(0, lim)
    for a, b, t in zip(x, y, nom):
        if b <= a:
            ax[1].annotate(t, (a, b), fontsize=6, xytext=(3, -3), textcoords="offset points")
    ax[1].set_xlabel("Distancia intra máxima"); ax[1].set_ylabel("Distancia al vecino más cercano")
    ax[1].set_title("Barcoding gap (azul = con gap; rojo = sin gap)", fontsize=10)
    fig.suptitle(titulo, fontsize=11)
    fig.tight_layout()
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{base}.{ext}", dpi=300 if ext == "png" else None)
    plt.close(fig)


def escribir(filas, ruta, col_grupo):
    with open(ruta, "w") as fh:
        fh.write(f"{col_grupo}\tn\tintra_max\tintra_media\tvecino_mas_cercano\tdist_vecino\tgap\testado\tcontenido\n")
        for f in filas:
            fmt = lambda v: "NA" if isinstance(v, float) and np.isnan(v) else (f"{v:.4f}" if isinstance(v, float) else str(v))
            fh.write("\t".join(fmt(f[k]) for k in ("grupo", "n", "intra_max", "intra_media", "vecino",
                                                     "dist_vecino", "gap", "estado", "contenido")) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alineamiento", required=True)
    ap.add_argument("--motus", required=True)
    ap.add_argument("--marcador", required=True)
    ap.add_argument("--salida", default="barcoding_gap")
    ap.add_argument("--excluir")
    ap.add_argument("--distancia", choices=("k2p", "p"), default="k2p")
    ap.add_argument("--metodos", default="bPTP,ASAP")
    ap.add_argument("--min-sitios", type=int, default=100)
    a = ap.parse_args()
    os.makedirs(a.salida, exist_ok=True)
    m = a.marcador

    tabla = {}
    with open(a.motus, encoding="utf-8") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        metodos = [x.strip() for x in a.metodos.split(",") if x.strip() in cab]
        if not metodos:
            sys.exit(f"ERROR: ninguna de las columnas {a.metodos} está en {a.motus} (hay: {cab})")
        for ln in fh:
            r = dict(zip(cab, ln.rstrip("\n").split("\t")))
            tabla[r["clave"]] = r
    fuera = set()
    if a.excluir:
        fuera = {clave(x) for x in open(a.excluir) if x.strip() and not x.startswith("#")}

    aln = leer_fasta(a.alineamiento)
    ids, seqs, sp, lin = [], [], [], []
    sin_tabla = []
    for k, s in aln.items():
        c = clave(k)
        if c == "OUTGROUP" or c in fuera:
            continue
        r = tabla.get(c)
        if r is None:
            sin_tabla.append(k); continue
        if any(r.get(x, "AUSENTE") in ("AUSENTE", "", "NA") for x in metodos):
            sin_tabla.append(k); continue
        ids.append(c); seqs.append(s)
        sp.append(r["especie_nominal"])
        lin.append("|".join(r[x] for x in metodos))
    print(f"[{m}] {len(ids)} secuencias evaluadas; {len(sin_tabla)} del alineamiento sin MOTU asignado "
          f"en {metodos} (omitidas)")
    if len(ids) < 4:
        sys.exit("ERROR: muy pocas secuencias coinciden entre el alineamiento y la tabla de MOTUs. "
                 "Revise que sean del mismo marcador y que las etiquetas compartan la accesión.")

    D = matriz_distancias(seqs, a.distancia, a.min_sitios)

    # renombrar linajes L1, L2... por tamaño, y anotar qué especies contiene cada uno
    cnt = collections.Counter(lin)
    nuevo = {l: f"L{i+1}" for i, (l, _) in enumerate(cnt.most_common())}
    lin_id = [nuevo[l] for l in lin]
    cont_lin = collections.defaultdict(collections.Counter)
    for l, s in zip(lin_id, sp):
        cont_lin[l][s] += 1
    etq_lin = {l: "; ".join(f"{s} ({n})" for s, n in c.most_common()) + f"  [{[k for k,v in nuevo.items() if v==l][0]}]"
               for l, c in cont_lin.items()}
    cont_sp = collections.defaultdict(collections.Counter)
    for l, s in zip(lin_id, sp):
        cont_sp[s][l] += 1
    etq_sp = {s: f"{len(c)} linaje(s): " + ", ".join(f"{l}({n})" for l, n in c.most_common())
              for s, c in cont_sp.items()}

    resumen = [f"Marcador: {m}   distancia: {a.distancia.upper()}   secuencias: {len(ids)}",
               f"Linaje = intersección de {' ∩ '.join(metodos)}", ""]
    for nivel, grupos, etq, col in (("especies", sp, etq_sp, "especie"),
                                    ("linajes", lin_id, etq_lin, "linaje")):
        filas = evaluar(grupos, D, etq)
        escribir(filas, os.path.join(a.salida, f"{m}_gap_{nivel}.tsv"), col)
        intra, inter = distribuciones(grupos, D)
        u = umbral_sugerido(intra, inter)
        e = collections.Counter(f["estado"] for f in filas)
        solap = float(np.mean(intra > np.min(inter))) if intra.size and inter.size else np.nan
        resumen += [f"== Por {nivel} ({len(filas)} grupos) ==",
                    f"  con gap: {e['gap']}   sin gap: {e['sin_gap']}   singletons: {e['singleton']}   NA: {e['NA']}",
                    f"  intra: mediana {np.median(intra):.4f}, máx {np.max(intra):.4f}" if intra.size else "  intra: -",
                    f"  inter: mínimo {np.min(inter):.4f}, mediana {np.median(inter):.4f}" if inter.size else "  inter: -",
                    f"  fracción de pares intra > mínimo inter: {solap:.3f}",
                    f"  umbral sugerido (mínimo local): {u:.4f}" if not np.isnan(u) else "  umbral sugerido: NA",
                    "  sin gap: " + ", ".join(f"{f['grupo']} (NN {f['vecino']})" for f in filas if f["estado"] == "sin_gap"),
                    ""]
        figura(intra, inter, filas, f"{m} — por {nivel} ({a.distancia.upper()})",
               os.path.join(a.salida, f"{m}_gap_{nivel}"), u)
    if sin_tabla:
        resumen += ["Omitidas (sin MOTU en la tabla): " + ", ".join(sin_tabla[:40]) +
                    (" ..." if len(sin_tabla) > 40 else "")]
    txt = "\n".join(resumen)
    open(os.path.join(a.salida, f"{m}_resumen_gap.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
