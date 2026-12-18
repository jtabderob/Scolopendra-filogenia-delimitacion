#!/usr/bin/env python3
"""
preparar_integrador.py — arma la carpeta de entrada del script integrador con los
datos YA CORREGIDOS (nombres armonizados, reidentificaciones y exclusiones del paso 3).

Uso (desde mis_datos/):
  python3 paso4/preparar_integrador.py                 # autodetecta archivos
  python3 paso4/preparar_integrador.py --ver           # sólo muestra qué elegiría

Para cada marcador (16S, 28Sa, 28Sb, COI) busca el par alineamiento + árbol de IQ-TREE
(.treefile) cuyas etiquetas coinciden mejor, y escribe en entrada_integrador/:
  <m>.fa        alineamiento sin las secuencias excluidas
  <m>.nwk       árbol con soportes, podado de esas mismas secuencias (R/ape)
  mapa_taxones.tsv   etiqueta -> género, especie (nombres de reconciliacion_v3_binomial)
Si la autodetección elige mal, fije los archivos con --par 16S=alin.fasta,arbol.treefile
"""
import argparse, glob, os, re, subprocess, sys, collections

MARCADORES = ["16S", "28Sa", "28Sb", "COI"]
EVITAR = re.compile(r"(hap|bptp|midpoint|ultra|ultrametric|chronos|orientado|bloque|GMYC|contree|"
                    r"splits|mldist|bionj|ckp|_limpio|_saneado|podado)", re.I)
RE_ACC = re.compile(r"^([A-Z]{1,2})[-_]?(\d{5,8})")


def clave(e):
    e = e.strip().strip("'\"").lstrip(">").split()[0]
    if re.search(r"outgroup", e, re.I):
        return "OUTGROUP:" + e
    m = re.match(r"^([A-Z])-(\d{5,8})", e)
    if m:
        return f"{m.group(1)}N{m.group(2)}"
    m = RE_ACC.match(e)
    return f"{m.group(1)}{m.group(2)}" if m else e


def leer_fasta(r):
    s, k = collections.OrderedDict(), None
    for ln in open(r, encoding="utf-8", errors="replace"):
        ln = ln.rstrip("\n\r")
        if ln.startswith(">"):
            k = ln[1:].strip(); s[k] = []
        elif k is not None:
            s[k].append(ln.strip())
    return {k: "".join(v) for k, v in s.items()}


def puntas(ruta):
    t = open(ruta, encoding="utf-8", errors="replace").read()
    return [x.strip("'\"") for x in re.findall(r"[(,]\s*('[^']+'|[^(),:;\s]+)\s*(?=[:,)])", t)]


def es_alineamiento(r):
    try:
        s = leer_fasta(r)
    except Exception:
        return False
    return len(s) >= 4 and len({len(v) for v in s.values()}) == 1


def elegir(m):
    fas = [f for f in glob.glob(f"{m}*") + glob.glob(f"*/{m}*")
           if re.search(r"\.(fa|fasta|fas|aln)$", f) and not EVITAR.search(os.path.basename(f))
           and es_alineamiento(f)]
    arb = [f for f in glob.glob(f"{m}*.treefile") + glob.glob(f"*/{m}*.treefile")
           if not EVITAR.search(os.path.basename(f))]
    mejor = None
    for a in arb:
        tp = {clave(x) for x in puntas(a)}
        for f in fas:
            fk = {clave(x) for x in leer_fasta(f)}
            if not tp or not fk:
                continue
            j = len(tp & fk) / len(tp | fk)
            n_og = sum(1 for x in tp if x.startswith("OUTGROUP"))
            puntaje = (round(j, 3), n_og > 0, -len(os.path.dirname(a)), len(tp))
            if mejor is None or puntaje > mejor[0]:
                mejor = (puntaje, f, a)
    return mejor, fas, arb


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--recon", default="reconciliacion_v3_binomial")
    ap.add_argument("--excluir", default="secuencias_mal_identificadas.txt")
    ap.add_argument("--salida", default="entrada_integrador")
    ap.add_argument("--par", action="append", default=[], help="M=alineamiento,arbol")
    ap.add_argument("--ver", action="store_true")
    a = ap.parse_args()

    fijos = {}
    for p in a.par:
        m, v = p.split("=", 1); f, t = v.split(",", 1); fijos[m] = (f, t)

    especie = {}
    for m in MARCADORES:
        r = os.path.join(a.recon, f"{m}_MOTUs_por_secuencia.tsv")
        if not os.path.exists(r):
            sys.exit(f"ERROR: falta {r}. Corra antes paso3/correr_paso3.sh")
        for ln in open(r, encoding="utf-8").readlines()[1:]:
            c = ln.rstrip("\n").split("\t")
            especie[c[0]] = c[2]
    fuera = set()
    if os.path.exists(a.excluir):
        fuera = {clave(x) for x in open(a.excluir) if x.strip() and not x.startswith("#")}

    os.makedirs(a.salida, exist_ok=True)
    mapa, resumen = {}, []
    for m in MARCADORES:
        if m in fijos:
            f, t = fijos[m]
        else:
            mejor, fas, arb = elegir(m)
            if mejor is None:
                print(f"[{m}] NO encontré un par alineamiento+.treefile compatible.\n"
                      f"      alineamientos vistos: {fas}\n      árboles vistos: {arb}\n"
                      f"      Indíquelo con --par {m}=ALINEAMIENTO,ARBOL.treefile")
                continue
            (j, *_), f, t = mejor
            if j < 0.9:
                print(f"[{m}] AVISO: las etiquetas de {f} y {t} coinciden sólo en {j:.0%}")
        print(f"[{m}] alineamiento: {f}\n      árbol:        {t}")
        if a.ver:
            continue
        aln = leer_fasta(f)
        quitar = [k for k in aln if clave(k) in fuera]
        with open(os.path.join(a.salida, f"{m}.fa"), "w") as fh:
            for k, s in aln.items():
                if k not in quitar:
                    fh.write(f">{k}\n{s}\n")
        tips = puntas(t)
        podar = [x for x in tips if clave(x) in fuera]
        dst = os.path.join(a.salida, f"{m}.nwk")
        r_cmd = ("suppressMessages(library(ape)); a <- commandArgs(TRUE); t <- read.tree(a[1]); "
                 "q <- if (length(a) > 2) a[3:length(a)] else character(0); "
                 "q <- intersect(q, t$tip.label); if (length(q)) t <- drop.tip(t, q); "
                 "write.tree(t, a[2], digits = 10); cat(length(q), '\\n')")
        out = subprocess.run(["Rscript", "-e", r_cmd, t, dst] + podar, capture_output=True, text=True)
        if out.returncode != 0:
            sys.exit(f"ERROR al podar el árbol de {m} con R/ape:\n{out.stderr}")
        n_sin = 0
        for x in tips:
            if clave(x) in fuera:
                continue
            k = clave(x)
            if k.startswith("OUTGROUP"):
                g, s = "Rhysida", "longipes"
            else:
                sp = especie.get(k)
                if sp is None:
                    n_sin += 1
                    mt = re.search(r"Scolopendra[_ ]([a-z_]+)", x)
                    sp = "S. " + (mt.group(1).split("_")[0] if mt else "sp")
                g, s = "Scolopendra", sp.replace("S. ", "").replace(" ", "_")
            mapa[x] = (g, s)
        for k in aln:                       # mismas especies para los encabezados del FASTA
            if k not in quitar and k not in mapa:
                hit = [v for x, v in mapa.items() if clave(x) == clave(k)]
                if hit:
                    mapa[k] = hit[0]
        resumen.append(f"{m}: {len(aln) - len(quitar)} secuencias (excluidas {len(quitar)}), "
                       f"{len(tips) - len(podar)} puntas; {n_sin} sin nombre en {a.recon} (se usó la etiqueta)")
    if a.ver:
        return
    with open(os.path.join(a.salida, "mapa_taxones.tsv"), "w") as fh:
        fh.write("etiqueta\tgenero\tespecie\tlinaje\n")
        for x, (g, s) in mapa.items():
            fh.write(f"{x}\t{g}\t{s}\tScolopendridae\n")
    print("\n".join(resumen))
    print(f"\nListo: {a.salida}/  ({len(mapa)} etiquetas en mapa_taxones.tsv)")


if __name__ == "__main__":
    main()
