#!/usr/bin/env python3
"""curar_rRNA.py — Curaduría de 16S y 28S con las mismas reglas que curar_COI.py
(sin el filtro de NUMTs, que solo aplica a genes codificantes).

Pasos (todo queda en <M>_curaduria_informe.tsv):
  1. Nombres como en curar_COI.py; se excluyen las indeterminadas (sp.).
  2. Calidad: > --max-ambig de bases ambiguas o < --min-long pb -> excluida.
  3. Homología y orientación por k-mers (como revisar_homologia.py): grafo de
     secuencias que comparten >= --min-kmers k-mers en directa o reversa; cada
     componente es un bloque de homología; dentro de cada bloque se orienta
     todo respecto a la secuencia más conectada.
  4. Bloques con >= --min-bloque secuencias se escriben por separado
     (<M>_bloque1.fasta, <M>_bloque2.fasta…); los menores se excluyen.
  5. El grupo externo se asigna al bloque con el que comparte más k-mers.

Uso: python3 curar_rRNA.py raw_16S.fasta --marcador 16S --outgroup Outgroup_16S.fasta
"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curar_COI import leer, rc, km, nombre_nuevo as _nn

RUIDO_RRNA = {"16s", "18s", "26s", "28s", "ribosomal", "rna", "rrna", "large", "small", "subunit", "lsu",
              "sequence", "mitochondrial", "mitochondrion", "gene", "genes", "partial", "for", "complete",
              "genome", "isolate", "voucher", "clone", "specimen", "unverified", "l-rrna", "rrnl", "assembly"}


def nombre_nuevo(n):
    nn = _nn(n)
    if nn is None:
        return None
    t = nn.split("_")
    corte = next((i for i, x in enumerate(t[2:], 2) if x.lower() in RUIDO_RRNA or x[:1].isdigit() or x.isupper() and len(x) > 2), len(t))
    return "_".join(t[:corte])


def ventanas_ref(regs, ref_acc, ventanas):
    """Recorta cada secuencia a las ventanas (coordenadas de la referencia) que cubre en >= 70 %."""
    from Bio import Align
    al = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2)
    ref = next(s for n, s in regs if n.startswith(ref_acc))
    out = collections.defaultdict(dict)
    for n, s in regs:
        a = al.align(ref, s)[0]
        pares = []
        for (r0, r1), (q0, q1) in zip(a.aligned[0], a.aligned[1]):
            pares.append((r0, r1, q0))
        for nombre, (w0, w1) in ventanas.items():
            cub = sum(max(0, min(r1, w1) - max(r0, w0)) for r0, r1, _ in pares)
            if cub / (w1 - w0) < 0.7:
                continue
            q_ini = q_fin = None
            for r0, r1, q0 in pares:
                if r1 > w0 and q_ini is None:
                    q_ini = q0 + max(0, w0 - r0)
                if r0 < w1:
                    q_fin = q0 + (min(r1, w1) - r0)
            out[nombre][n] = (s[q_ini:q_fin], cub / (w1 - w0))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta"); ap.add_argument("--marcador", required=True)
    ap.add_argument("--outgroup"); ap.add_argument("--excluir")
    ap.add_argument("--min-long", type=int, default=200)
    ap.add_argument("--max-ambig", type=float, default=0.02)
    ap.add_argument("--min-kmers", type=int, default=40)
    ap.add_argument("--min-bloque", type=int, default=5)
    ap.add_argument("--ref", help="accesión de referencia de longitud completa (para --ventanas)")
    ap.add_argument("--ventanas", help="bloques por coordenadas de la referencia, p. ej. '28Sa:382-1083,28Sb:998-1350'")
    a = ap.parse_args(); M = a.marcador
    regs = leer(a.fasta)
    excl = {x.strip().lstrip(">")[:8] for x in open(a.excluir)} if a.excluir else set()
    informe, ok = [], []
    for n, s in regs:
        nn = nombre_nuevo(n); acc = n.split("_")[0]
        if nn is None:
            informe.append((n, "", "excluida", "especie indeterminada (sp.)", "")); continue
        if acc[:8] in excl:
            informe.append((n, nn, "excluida", "lista de exclusión", "")); continue
        if len(s) < a.min_long:
            informe.append((n, nn, "excluida", f"secuencia corta ({len(s)} pb < {a.min_long})", "")); continue
        amb = sum(c not in "ACGT" for c in s) / len(s)
        if amb > a.max_ambig:
            informe.append((n, nn, "excluida", f"bases ambiguas ({amb:.1%})", "")); continue
        ok.append([n, nn, s])
    F = {r[0]: km(r[2]) for r in ok}; R = {r[0]: km(rc(r[2])) for r in ok}
    nombres = [r[0] for r in ok]; ady = collections.defaultdict(list)
    for i, x in enumerate(nombres):
        for y in nombres[i + 1:]:
            f, r_ = len(F[x] & F[y]), len(R[x] & F[y])
            if max(f, r_) >= a.min_kmers:
                ady[x].append((y, f >= r_)); ady[y].append((x, f >= r_))
    orient, vis, bloques = {}, set(), []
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
    validos = [b for b in bloques if len(b) >= a.min_bloque]
    bl = {n: i for i, b in enumerate(validos, 1) for n in b}
    seqd = {r[0]: r[2] for r in ok}
    salida = collections.defaultdict(list)
    for n, nn, s in ok:
        if n not in bl:
            informe.append((n, nn, "excluida", "no comparte región con un bloque de homología mayor", "")); continue
        s2 = s if orient[n] else rc(s)
        informe.append((n, nn, "conservada", "invertida y corregida" if not orient[n] else "", f"bloque{bl[n]}"))
        salida[bl[n]].append((nn, s2))
    og = leer(a.outgroup) if a.outgroup else []
    if a.ventanas:
        V = {k: tuple(map(int, v.split("-"))) for k, v in (x.split(":") for x in a.ventanas.split(","))}
        orientadas = [(nn, s) for i in salida for nn, s in salida[i]]
        nom2orig = {nn: n for n, nn, _ in ok}
        W = ventanas_ref(orientadas + [(o[0], o[1]) for o in og], a.ref, V)
        en_alguna = set()
        for k, d in W.items():
            sel = [(n, x[0]) for n, x in d.items() if not n.startswith("Outgroup")]
            en_alguna |= {n for n, _ in sel}
            ogs = [(n, x[0]) for n, x in d.items() if n.startswith("Outgroup")]
            with open(f"{k}_curado.fasta", "w") as fh:
                vistos = collections.Counter()
                for nn, sq in sel + ogs:
                    vistos[nn] += 1
                    fh.write(f">{nn if vistos[nn] == 1 else nn + '_' + str(vistos[nn])}\n{sq}\n")
            sp = collections.Counter(nn.split("_")[2] if nn.split("_")[2] != "cf" else "cf_" + nn.split("_")[3] for nn, _ in sel)
            print(f"{k}_curado.fasta: {len(sel)} secuencias (+{len(ogs)} externo), {len(sp)} especies; ventana {V[k]}")
            print("   " + ", ".join(f"{x}={y}" for x, y in sp.most_common()))
        informe = [r if r[2] != "conservada" else (r[0], r[1], r[2], r[3], ",".join(k for k, d in W.items() if r[1] in d) or "ninguna")
                   for r in informe]
        informe = [r if r[4] != "ninguna" else (r[0], r[1], "excluida", "no cubre >= 70 % de ninguna ventana de 28S", "") for r in informe]
        salida = {}
    og_bloque = {}
    for on, os_ in og:
        mejor = (0, None, True)
        for i, b in enumerate(validos, 1):
            fo, ro = km(os_), km(rc(os_))
            for n in b:
                ref = seqd[n] if orient[n] else rc(seqd[n])
                kr = km(ref)
                for cnt, dirn in ((len(fo & kr), True), (len(ro & kr), False)):
                    if cnt > mejor[0]:
                        mejor = (cnt, i, dirn)
        if mejor[1]:
            og_bloque[mejor[1]] = (on, os_ if mejor[2] else rc(os_))
    for i, L in salida.items():
        vistos = collections.Counter(); out = []
        for nn, s in L:
            vistos[nn] += 1; out.append((nn if vistos[nn] == 1 else f"{nn}_{vistos[nn]}", s))
        nombre = f"{M}_curado.fasta" if len(validos) == 1 else f"{M}_bloque{i}.fasta"
        with open(nombre, "w") as fh:
            for nn, s in out + ([og_bloque[i]] if i in og_bloque else []):
                fh.write(f">{nn}\n{s}\n")
        sp = collections.Counter(nn.split("_")[2] if nn.split("_")[2] != "cf" else "cf_" + nn.split("_")[3] for nn, _ in out)
        largos = sorted(len(s) for _, s in out)
        print(f"{nombre}: {len(out)} secuencias (+{1 if i in og_bloque else 0} externo), {len(sp)} especies, "
              f"longitud {largos[0]}–{largos[-1]} (mediana {largos[len(largos)//2]})")
        print("   " + ", ".join(f"{k}={v}" for k, v in sp.most_common()))
    with open(f"{M}_curaduria_informe.tsv", "w") as fh:
        fh.write("etiqueta_original\tetiqueta_nueva\tdecision\tmotivo\tbloque\n")
        for r in informe:
            fh.write("\t".join(r) + "\n")
    c = collections.Counter(r[3].split(" (")[0] if r[2] == "excluida" else "conservada" for r in informe)
    print(f"{M}: entrada {len(regs)}; " + "; ".join(f"{k}: {v}" for k, v in c.most_common()))
    print(f"   invertidas y corregidas: {sum(1 for r in informe if 'invertida' in r[3])}; bloques: {[len(b) for b in bloques]}")


if __name__ == "__main__":
    main()
