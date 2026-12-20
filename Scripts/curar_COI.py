#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
curar_COI.py — Rehace la curaduría del COI de Scolopendra a partir del archivo
crudo (clean_Scolopendra_COI.fasta, 621 secuencias), SIN el recorte de CD-HIT
al 95 % que dejaba casi una secuencia por linaje.

Pasos (todo queda registrado en COI_curaduria_informe.tsv):
  1. Nombres: 'S_Scolopendra_x' -> 'Scolopendra_x'; 'S_cf._x' -> 'Scolopendra_cf_x';
     se excluyen las indeterminadas ('S_sp.').
  2. Homología y orientación (k-mers, como revisar_homologia.py): se voltean las
     reverso-complementarias y se conserva sólo el bloque principal.
  3. NUMTs / pseudogenes: traducción con código mitocondrial de invertebrados
     (tabla 5) en los 3 marcos directos; si TODOS tienen codones de paro
     internos, la secuencia se excluye.
  4. Calidad: se excluyen secuencias con > MAX_AMBIG de bases ambiguas o más
     cortas que MIN_LONG.
  5. Outliers previos (opcional, --excluir lista.txt): accesiones a quitar.
  6. Salidas:
       COI_curado_v2.fasta            todas las secuencias que pasan (+ grupo externo)
       COI_haplotipos_v2.fasta        una por haplotipo idéntico (+ grupo externo)
       COI_duplicados.txt             formato 'seqkit rmdup -D' (para --gmyc-duplicados)
       COI_curaduria_informe.tsv      decisión por secuencia
Uso:
  python3 curar_COI.py clean_Scolopendra_COI.fasta --outgroup Outgroup_COI.fasta \
      [--excluir COI_ids_outliers.txt] [--min-long 400] [--max-ambig 0.02] [--max-paros 0]
"""
import argparse, collections, os, re, sys

COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")
BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
T5 = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES)
      for k, c in enumerate(BASES)}
T5.update({"AGA": "S", "AGG": "S", "ATA": "M", "TGA": "W"})   # tabla 5


def leer(ruta):
    regs, n = [], None
    for ln in open(ruta, encoding="utf-8", errors="replace"):
        ln = ln.rstrip("\r\n")
        if ln.startswith(">"):
            n = ln[1:].strip(); regs.append([n, []])
        elif n is not None:
            regs[-1][1].append(ln.strip())
    return [(n, "".join(s).upper().replace("-", "").replace(".", "")) for n, s in regs]


rc = lambda s: s.translate(COMP)[::-1]
km = lambda s, k=8: {s[i:i + k] for i in range(len(s) - k + 1) if "N" not in s[i:i + k]}


RUIDO = {"mitochondrial", "mitochondrion", "cytochrome", "isolate", "voucher", "partial", "gene", "cds",
         "clone", "strain", "culture", "subunit", "oxidase", "coi", "cox1", "co1", "complete", "genome",
         "specimen", "haplotype", "unverified", "c", "i"}


def nombre_nuevo(n):
    t = n.split("_")
    acc = t[0]
    resto = [x for x in t[1:] if x not in ("S", "Scolopendra")]
    corte = next((i for i, x in enumerate(resto) if x.lower().rstrip(".") in RUIDO), len(resto))
    resto = resto[:corte]
    if not resto or resto[0].rstrip(".") in ("sp", "spp"):
        return None
    if resto[0].rstrip(".") == "cf" and len(resto) > 1:
        resto = ["cf", resto[1]] + resto[2:]
    return acc + "_Scolopendra_" + "_".join(x.rstrip(".") for x in resto)


def paros(s):
    """Codones de paro internos en cada marco directo (tabla 5)."""
    res = []
    for f in range(3):
        cod = [s[i:i + 3] for i in range(f, len(s) - 2, 3)][:-1]      # sin el último codón
        res.append(sum(1 for c in cod if T5.get(c) == "*"))
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta")
    ap.add_argument("--outgroup")
    ap.add_argument("--excluir", help="lista de accesiones a quitar (una por línea, con o sin '>')")
    ap.add_argument("--min-long", type=int, default=400)
    ap.add_argument("--max-ambig", type=float, default=0.02)
    ap.add_argument("--max-paros", type=int, default=0,
                    help="paros internos tolerados en el mejor marco (0 = criterio estricto de NUMT)")
    ap.add_argument("--min-kmers", type=int, default=40)
    a = ap.parse_args()

    regs = leer(a.fasta)
    excl = set()
    if a.excluir:
        excl = {re.sub(r"[^A-Z0-9]", "", x.strip().lstrip(">"))[:8] for x in open(a.excluir) if x.strip()}
    informe, ok = [], []
    for n, s in regs:
        nn = nombre_nuevo(n)
        acc = n.split("_")[0]
        if nn is None:
            informe.append((n, "", "excluida", "especie indeterminada (sp.)")); continue
        if acc[:8] in excl:
            informe.append((n, nn, "excluida", "outlier de distancia (lista previa)")); continue
        if len(s) < a.min_long:
            informe.append((n, nn, "excluida", f"secuencia corta ({len(s)} pb < {a.min_long})")); continue
        amb = sum(c not in "ACGT" for c in s) / len(s)
        if amb > a.max_ambig:
            informe.append((n, nn, "excluida", f"bases ambiguas ({amb:.1%})")); continue
        ok.append([n, nn, s])

    # homología y orientación: grafo de k-mers, orientación por BFS desde el más conectado
    F = {r[0]: km(r[2]) for r in ok}; R = {r[0]: km(rc(r[2])) for r in ok}
    ady = collections.defaultdict(list)
    nombres = [r[0] for r in ok]
    for i, x in enumerate(nombres):
        for y in nombres[i + 1:]:
            f, r_ = len(F[x] & F[y]), len(R[x] & F[y])
            if max(f, r_) >= a.min_kmers:
                ady[x].append((y, f >= r_)); ady[y].append((x, f >= r_))
    orient, bloque, vis, bloques = {}, {}, set(), []
    for semilla in sorted(nombres, key=lambda z: -len(ady[z])):
        if semilla in vis:
            continue
        comp, cola = [], [semilla]; orient[semilla] = True; vis.add(semilla)
        while cola:
            u = cola.pop(); comp.append(u)
            for v, mismo in ady[u]:
                if v not in vis:
                    orient[v] = orient[u] if mismo else not orient[u]; vis.add(v); cola.append(v)
        bloques.append(comp)
    bloques.sort(key=len, reverse=True)
    principal = set(bloques[0])
    # El BFS fija la orientación RELATIVA dentro del bloque; la absoluta (cadena
    # codificante) se decide por traducción: se elige el sentido global en que
    # más secuencias tienen un marco con <= 1 codón de paro.
    def codif(s):
        return min(paros(s)) <= 1
    seqd = {r[0]: r[2] for r in ok}
    a_favor = sum(codif(seqd[n] if orient[n] else rc(seqd[n])) for n in principal)
    en_contra = sum(codif(rc(seqd[n]) if orient[n] else seqd[n]) for n in principal)
    if en_contra > a_favor:
        for n in principal:
            orient[n] = not orient[n]
    finales = []
    for n, nn, s in ok:
        if n not in principal:
            informe.append((n, nn, "excluida", "no comparte región con el bloque principal de COI")); continue
        if not orient[n]:
            s = rc(s)
        p = paros(s)
        if min(p) > a.max_paros:
            informe.append((n, nn, "excluida", f"posible NUMT/pseudogén: paros internos en los 3 marcos {p}"))
            continue
        nota = "invertida y corregida" if not orient[n] else ""
        if min(p) > 0:
            nota = (nota + "; " if nota else "") + f"{min(p)} paro(s) en el mejor marco: revisar (posible error de secuenciación/indel)"
        informe.append((n, nn, "conservada", nota))
        finales.append((nn, s))

    # nombres únicos
    vistos = collections.Counter(); fin2 = []
    for nn, s in finales:
        vistos[nn] += 1
        fin2.append((nn if vistos[nn] == 1 else f"{nn}_{vistos[nn]}", s))
    og = leer(a.outgroup) if a.outgroup else []
    with open("COI_curado_v2.fasta", "w") as fh:
        for nn, s in fin2 + [("Outgroup_Rhysida" if "Outgroup" not in o[0] else o[0], o[1]) for o in og]:
            fh.write(f">{nn}\n{s}\n")
    # haplotipos idénticos (misma secuencia exacta), formato seqkit -D
    grupos = collections.OrderedDict()
    for nn, s in fin2:
        grupos.setdefault(s, []).append(nn)
    with open("COI_haplotipos_v2.fasta", "w") as fh:
        for s, ns in grupos.items():
            fh.write(f">{ns[0]}\n{s}\n")
        for o in og:
            fh.write(f">{'Outgroup_Rhysida' if 'Outgroup' not in o[0] else o[0]}\n{o[1]}\n")
    with open("COI_duplicados.txt", "w") as fh:
        for s, ns in grupos.items():
            if len(ns) > 1:
                fh.write(f"{len(ns)}\t{', '.join(ns)}\n")
    with open("COI_curaduria_informe.tsv", "w") as fh:
        fh.write("etiqueta_original\tetiqueta_nueva\tdecision\tmotivo\n")
        for r in informe:
            fh.write("\t".join(r) + "\n")

    c = collections.Counter(r[3].split(":")[0].split(" (")[0] if r[2] == "excluida" else "conservada"
                            for r in informe)
    print(f"Entrada: {len(regs)} secuencias")
    for k, v in c.most_common():
        print(f"  {k}: {v}")
    print(f"Invertidas y corregidas: {sum(1 for r in informe if 'invertida' in r[3])}")
    print(f"Conservadas con 1+ paro a revisar: {sum(1 for r in informe if 'revisar' in r[3])}")
    print(f"Bloques de homología: {[len(b) for b in bloques]}")
    sp = collections.Counter(nn.split('_')[2] if nn.split('_')[2] != 'cf' else 'cf_' + nn.split('_')[3]
                             for nn, _ in fin2)
    print(f"Finales: {len(fin2)} secuencias, {len(grupos)} haplotipos únicos, {len(sp)} especies nominales")
    print("  " + ", ".join(f"{k}={v}" for k, v in sp.most_common()))


if __name__ == "__main__":
    main()
