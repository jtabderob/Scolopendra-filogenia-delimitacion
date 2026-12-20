#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
reconciliar_motus.py — Tabla ÚNICA y conteos de MOTUs leídos directamente de las
salidas crudas de bPTP, ASAP y GMYC (sin uniones intermedias de Excel/pandas que
pierdan o dupliquen filas).

Por qué: en las tablas anteriores los conteos salían de un "merge" por accesión
que fallaba (p. ej. 'J-688397' en bPTP/GMYC vs 'JN688397' en ASAP; GMYC con un
índice de rama en lugar de la especie), así que el número de MOTUs dependía de
cuántas filas lograban unirse, no del resultado del método.

Uso (un marcador por llamada):
  python3 reconciliar_motus.py --marcador 16S \
      --bptp resultados_bPTP_16S.PTPMLPartition.txt \
      --asap 16S_ASAP_score5.5.csv \
      --gmyc 16S_GMYC_spec.csv \
      --salida reconciliacion

  --asap acepta el .spart de ASAP en línea de comandos (por defecto usa la
  partición de mejor asap-score; otra con --asap-particion n), el .csv de la versión web
  ("etiqueta , grupo") o el .txt de una partición ("Subset[ i ] n: x ;id: a b c").  --gmyc espera la tabla de GMYC_corregido.R
  (columnas GMYC_spec, sample_name).  Cualquiera de los tres puede omitirse.

Salidas:
  <salida>/<marcador>_MOTUs_por_secuencia.tsv   una fila por secuencia, una columna por método
  <salida>/<marcador>_estado_por_especie.tsv    Congruente / Splitting / Lumping / Lumping_y_Splitting
  <salida>/resumen_MOTUs.tsv                    conteos por marcador y método (se acumula)
  <salida>/<marcador>_concordancia_metodos.tsv  índice de Rand entre pares de métodos
"""
import argparse, collections, itertools, os, re

RE_ACC = re.compile(r"^([A-Z]{1,2})[-_]?(\d{5,8})")


def clave(etiqueta):
    """Clave estable por secuencia: accesión normalizada (repara 'J-688397' ->
    'JN688397', efecto de haber cambiado N por '-' antes de trimAl)."""
    e = etiqueta.strip().strip("'\"")
    if re.search(r"outgroup", e, re.I):
        return "OUTGROUP"
    m = re.match(r"^([A-Z])-(\d{5,8})", e)
    if m:
        return f"{m.group(1)}N{m.group(2)}"
    m = RE_ACC.match(e)
    return f"{m.group(1)}{m.group(2)}" if m else e


NIVEL = {"trinomial": False}
NO_SUBESP = {"voucher", "isolate", "mitochondrial", "cytochrome", "partial", "anot", "clone", "strain"}


RENOMBRAR = {}
RENOMBRAR_ACC = {}


def _rango_acc(txt):
    """'MG991680-MG991742' -> lista de accesiones; 'AB612895' -> [AB612895]; si no es accesión -> None."""
    m = re.fullmatch(r"([A-Z]{1,2})(\d{5,8})(?:\s*-\s*\1?(\d{5,8}))?", txt.strip())
    if not m:
        return None
    pre, a, b = m.group(1), m.group(2), m.group(3) or m.group(2)
    return [f"{pre}{n:0{len(a)}d}" for n in range(int(a), int(b) + 1)]


def especie(etiqueta):
    """Nombre nominal armonizado: primero se lee el trinomio; si aparece en la
    tabla --renombrar se usa el nombre equivalente; si no, binomio o trinomio
    según --trinomial."""
    k = clave(etiqueta)
    if k in RENOMBRAR_ACC:              # reidentificación por accesión (tiene prioridad)
        return RENOMBRAR_ACC[k]
    tri = _especie(etiqueta, True)
    if tri in RENOMBRAR:
        return RENOMBRAR[tri]
    bi = tri if NIVEL["trinomial"] else _especie(etiqueta, False)
    return RENOMBRAR.get(bi, bi)


def _especie(etiqueta, trinomial):
    t = re.split(r"[_\s]+", etiqueta.strip())
    if re.search(r"outgroup", etiqueta, re.I):
        return "OUTGROUP"
    for i, x in enumerate(t):
        if x in ("S", "Scolopendra") and i + 1 < len(t):
            e = t[i + 1]
            j = i + 2
            if e == "cf" and i + 2 < len(t):
                e = "cf_" + t[i + 2]; j = i + 3
            if trinomial and j < len(t) and re.fullmatch(r"[a-z]{3,}", t[j]) \
                    and t[j] not in NO_SUBESP:
                e += " " + t[j]
            return "S. " + e
    return "NA"


def leer_bptp(ruta):
    asig, mot = {}, None
    for ln in open(ruta, encoding="utf-8", errors="replace"):
        m = re.match(r"\s*Species\s+(\d+)", ln)
        if m:
            mot = int(m.group(1)); continue
        if mot is not None and ln.strip() and not ln.startswith("#"):
            for e in ln.strip().split(","):
                if e.strip():
                    asig[e.strip()] = f"bPTP_{mot}"
    return asig


def leer_spart(ruta, particion=0):
    """Formato SPART (Miralles et al. 2022) que escribe ASAP en línea de comandos:
    contiene VARIAS particiones (las 10 mejores), ordenadas por número de grupos,
    NO por asap-score. particion=0 (por defecto) elige la de MENOR asap-score
    (la mejor según ASAP); un número n>0 elige la n-ésima del archivo."""
    txt = open(ruta, encoding="utf-8", errors="replace").read()
    asig = {}
    m_sc = re.search(r"Asap scores[^\n]*\n\s*\[([^\]]+)\]", txt, re.I)
    if m_sc:
        sc = [float(x) for x in m_sc.group(1).split("/")]
        print("   asap-scores por partición: " + ", ".join(f"{i + 1}:{s:g}" for i, s in enumerate(sc)))
        if particion == 0:
            particion = sc.index(min(sc)) + 1
            print(f"   -> mejor asap-score = {min(sc):g} (partición {particion})")
    if particion == 0:
        particion = 1
    if "<spartition" in txt:                           # versión XML
        bloques = re.findall(r"<spartition\b.*?</spartition>", txt, re.S)
        if particion > len(bloques):
            raise SystemExit(f"{ruta}: sólo hay {len(bloques)} particiones")
        b = bloques[particion - 1]
        for sub in re.finditer(r"<subset[^>]*label=\"([^\"]+)\"[^>]*>(.*?)</subset>", b, re.S):
            for ind in re.findall(r"<individual[^>]*ref=\"([^\"]+)\"", sub.group(2)):
                asig[ind] = f"ASAP_{sub.group(1)}"
        return asig
    m = re.search(r"Individual_assignment\s*=\s*(.*?)(?:\n\s*;|\nend;|\Z)", txt, re.S | re.I)
    if not m:
        raise SystemExit(f"{ruta}: no encontré 'Individual_assignment' (¿es un archivo .spart?)")
    for ln in m.group(1).splitlines():
        ln = ln.strip().rstrip(";")
        if ":" not in ln:
            continue
        nombre, vals = ln.rsplit(":", 1)
        vals = [v.strip() for v in vals.split("/")]
        if particion > len(vals):
            raise SystemExit(f"{ruta}: sólo hay {len(vals)} particiones")
        asig[nombre.strip()] = f"ASAP_{vals[particion - 1]}"
    nombres = re.search(r"N_spartitions\s*=\s*\d+\s*:\s*([^;]+);", txt)
    if nombres:
        etq = [x.strip() for x in nombres.group(1).split("/")]
        print(f"   SPART: {len(etq)} particiones; se usa la n.º {particion} ({etq[particion - 1]})")
    return asig


def leer_asap(ruta, particion=0):
    cab = open(ruta, errors="replace").read(4000000)
    if ruta.lower().endswith((".spart", ".xml")) or "begin spart" in cab.lower() or "Individual_assignment" in cab:
        return leer_spart(ruta, particion)
    asig = {}
    txt = open(ruta, encoding="utf-8", errors="replace").read()
    if "Subset[" in txt:                               # .txt de una partición
        for m in re.finditer(r"Subset\[\s*(\d+)\s*\].*?;id:\s*(.+)", txt):
            for e in m.group(2).split():
                asig[e.strip()] = f"ASAP_{m.group(1)}"
    else:                                              # .csv "etiqueta , grupo"
        for ln in txt.splitlines():
            if "," in ln:
                e, g = [x.strip() for x in ln.rsplit(",", 1)]
                if e and g:
                    asig[e] = f"ASAP_{g}"
    return asig


def leer_gmyc(ruta):
    asig = {}
    lineas = open(ruta, encoding="utf-8", errors="replace").read().splitlines()
    cab = [c.strip('"') for c in lineas[0].split(",")]
    if "GMYC_spec" not in cab or "sample_name" not in cab:
        raise SystemExit(f"{ruta}: se esperan columnas GMYC_spec y sample_name (use GMYC_corregido.R). "
                         f"La tabla *_GMYC_single_tips.csv anterior NO sirve: su columna es un índice de rama.")
    i, j = cab.index("GMYC_spec"), cab.index("sample_name")
    for ln in lineas[1:]:
        p = [c.strip('"') for c in ln.split(",")]
        if len(p) > max(i, j):
            asig[p[j]] = f"GMYC_{p[i]}"
    return asig


def rand(a, b, claves):
    ks = [k for k in claves if k in a and k in b]
    if len(ks) < 2:
        return float("nan"), len(ks)
    ok = tot = 0
    for x, y in itertools.combinations(ks, 2):
        ok += (a[x] == a[y]) == (b[x] == b[y]); tot += 1
    return ok / tot, len(ks)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--marcador", required=True)
    ap.add_argument("--bptp"); ap.add_argument("--asap"); ap.add_argument("--gmyc")
    ap.add_argument("--gmyc-duplicados",
                    help="Archivo -D de 'seqkit rmdup -s': reasigna a cada secuencia duplicada el "
                         "MOTU GMYC de su haplotipo representante")
    ap.add_argument("--asap-particion", type=int, default=0,
                    help="Para .spart: 0 = la de mejor (menor) asap-score [def]; n = la n-ésima del archivo")
    ap.add_argument("--salida", default="reconciliacion")
    ap.add_argument("--renombrar",
                    help="TSV con columnas 'de' y 'a' (p. ej. 'S. subspinipes japonica' -> 'S. japonica') "
                         "para armonizar nombres de GenBank antes de evaluar especies. En 'de' también se acepta "
                         "una accesión o un rango (MG991680-MG991742) para reidentificar secuencias concretas")
    ap.add_argument("--excluir",
                    help="lista de accesiones (una por línea) marcadas como mal identificadas: se "
                         "omiten al evaluar el estado de las especies y al contar MOTUs")
    ap.add_argument("--trinomial", action="store_true",
                    help="Tratar subespecies como unidades nominales (S. subspinipes mutilans)")
    a = ap.parse_args()
    NIVEL["trinomial"] = a.trinomial
    if a.renombrar:
        for ln in open(a.renombrar, encoding="utf-8"):
            p_ = [x.strip() for x in ln.rstrip("\n").split("\t")]
            if len(p_) >= 2 and p_[0] and p_[0].lower() != "de" and not p_[0].startswith("#"):
                accs = _rango_acc(p_[0])
                if accs:
                    for x in accs:
                        RENOMBRAR_ACC[x] = p_[1]
                else:
                    RENOMBRAR[p_[0]] = p_[1]
        print(f"   Nombres armonizados: {len(RENOMBRAR)} equivalencias de nombre, "
              f"{len(RENOMBRAR_ACC)} reidentificaciones por accesión")
    os.makedirs(a.salida, exist_ok=True)
    metodos = {}
    for nombre, ruta, lector in (("bPTP", a.bptp, leer_bptp),
                                 ("ASAP", a.asap, lambda r: leer_asap(r, a.asap_particion)),
                                 ("GMYC", a.gmyc, leer_gmyc)):
        if ruta:
            crudo = lector(ruta)
            metodos[nombre] = {clave(k): v for k, v in crudo.items()}
            etiquetas = {clave(k): k for k in crudo}
            metodos[nombre + "_etq"] = etiquetas
    if a.gmyc_duplicados and "GMYC" in metodos:
        n_add = 0
        for ln in open(a.gmyc_duplicados, encoding="utf-8", errors="replace"):
            partes = ln.rstrip("\n").split("\t")
            if len(partes) < 2:
                continue
            nombres_dup = [x.strip() for x in partes[-1].split(",") if x.strip()]
            rep = next((n for n in nombres_dup if clave(n) in metodos["GMYC"]), None)
            if rep is None:
                continue
            for n in nombres_dup:
                if clave(n) not in metodos["GMYC"]:
                    metodos["GMYC"][clave(n)] = metodos["GMYC"][clave(rep)]
                    metodos["GMYC_etq"][clave(n)] = n
                    n_add += 1
        print(f"   GMYC: {n_add} secuencias duplicadas reasignadas al MOTU de su haplotipo")
    if a.excluir:
        fuera = {clave(x.strip().lstrip(">")) for x in open(a.excluir) if x.strip() and not x.startswith("#")}
        n0 = 0
        for m in [k for k in metodos if not k.endswith("_etq")]:
            for k in list(metodos[m]):
                if k in fuera or k.split(".")[0] in fuera:
                    del metodos[m][k]; n0 += 1
        print(f"   Excluidas por posible mala identificación: {len(fuera)} accesiones ({n0} asignaciones)")
    nombres = [m for m in metodos if not m.endswith("_etq")]
    if not nombres:
        raise SystemExit("Indique al menos --bptp, --asap o --gmyc")
    todas = sorted(set().union(*(metodos[m].keys() for m in nombres)))
    etq = {}
    for m in nombres:
        etq.update(metodos[m + "_etq"])
    # tabla por secuencia
    ruta = os.path.join(a.salida, f"{a.marcador}_MOTUs_por_secuencia.tsv")
    with open(ruta, "w") as fh:
        fh.write("clave\tetiqueta\tespecie_nominal\t" + "\t".join(nombres) + "\n")
        for k in todas:
            fh.write(f"{k}\t{etq[k]}\t{especie(etq[k])}\t" +
                     "\t".join(metodos[m].get(k, "AUSENTE") for m in nombres) + "\n")
    # estado por especie nominal y método
    sp_de = {k: especie(etq[k]) for k in todas}
    filas = []
    for m in nombres:
        A = metodos[m]
        mot_sp = collections.defaultdict(set)
        for k, mt in A.items():
            mot_sp[mt].add(sp_de[k])
        for sp in sorted(set(sp_de.values()) - {"OUTGROUP"}):
            mots = {A[k] for k in A if sp_de[k] == sp}
            if not mots:
                continue
            split = len(mots) > 1
            lump = any(len(mot_sp[mt] - {sp}) > 0 for mt in mots)
            est = ("Lumping_y_Splitting" if split and lump else "Splitting" if split
                   else "Lumping" if lump else "Congruente")
            filas.append((m, sp, sum(1 for k in A if sp_de[k] == sp), len(mots), est))
    with open(os.path.join(a.salida, f"{a.marcador}_estado_por_especie.tsv"), "w") as fh:
        fh.write("metodo\tespecie_nominal\tn_secuencias\tn_MOTUs\testado\n")
        for f in filas:
            fh.write("\t".join(map(str, f)) + "\n")
    # qué taxones nominales comparten MOTU (base para decidir especie vs subespecie)
    with open(os.path.join(a.salida, f"{a.marcador}_taxones_que_comparten_MOTU.tsv"), "w") as fh:
        fh.write("metodo\ttaxon_A\ttaxon_B\tMOTUs_compartidos\tsecuencias_A_en_ellos\tsecuencias_B_en_ellos\n")
        for m in nombres:
            A = {k: v for k, v in metodos[m].items() if k != "OUTGROUP"}
            por_mot = collections.defaultdict(lambda: collections.Counter())
            for k, mt in A.items():
                por_mot[mt][sp_de[k]] += 1
            pares = collections.defaultdict(lambda: [0, 0, 0])
            for mt, cnt in por_mot.items():
                for x, y in itertools.combinations(sorted(cnt), 2):
                    pares[(x, y)][0] += 1; pares[(x, y)][1] += cnt[x]; pares[(x, y)][2] += cnt[y]
            for (x, y), (nm, nx, ny) in sorted(pares.items()):
                fh.write(f"{m}\t{x}\t{y}\t{nm}\t{nx}\t{ny}\n")
    # resumen (se acumula entre marcadores)
    res = os.path.join(a.salida, "resumen_MOTUs.tsv")
    nuevo = not os.path.exists(res)
    with open(res, "a") as fh:
        if nuevo:
            fh.write("marcador\tmetodo\tsecuencias_asignadas_ingroup\tMOTUs_ingroup\tespecies_nominales\t"
                     "congruentes\tsplitting\tlumping\tlumping_y_splitting\tsecuencias_ausentes_vs_union\n")
        n_sp = len(set(sp_de.values()) - {"OUTGROUP"})
        for m in nombres:
            A = {k: v for k, v in metodos[m].items() if k != "OUTGROUP"}
            out_mot = metodos[m].get("OUTGROUP")
            mots = set(A.values())          # A ya excluye al grupo externo: su MOTU sólo cuenta si incluye ingroup
            c = collections.Counter(f[4] for f in filas if f[0] == m)
            aus = len([k for k in todas if k != "OUTGROUP" and k not in A])
            fh.write(f"{a.marcador}\t{m}\t{len(A)}\t{len(mots)}\t{n_sp}\t{c['Congruente']}\t{c['Splitting']}\t"
                     f"{c['Lumping']}\t{c['Lumping_y_Splitting']}\t{aus}\n")
            print(f"{a.marcador} {m}: {len(A)} secuencias ingroup -> {len(mots)} MOTUs "
                  f"({dict(c)}); ausentes respecto a la unión: {aus}")
            if out_mot and any(v == out_mot for k, v in A.items()):
                print(f"   AVISO: en {m} el grupo externo comparte MOTU con secuencias del ingroup")
    # concordancia entre métodos
    with open(os.path.join(a.salida, f"{a.marcador}_concordancia_metodos.tsv"), "w") as fh:
        fh.write("metodo_A\tmetodo_B\tn_secuencias_comunes\tindice_Rand\n")
        for x, y in itertools.combinations(nombres, 2):
            r, n = rand(metodos[x], metodos[y], [k for k in todas if k != "OUTGROUP"])
            fh.write(f"{x}\t{y}\t{n}\t{r:.3f}\n")
            print(f"   Rand({x},{y}) = {r:.3f} sobre {n} secuencias")


if __name__ == "__main__":
    main()
