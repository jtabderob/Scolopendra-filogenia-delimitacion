#!/usr/bin/env python3
"""descargar_genbank_v4.py — Descarga de Scolopendra desde GenBank (16S, 28S, COI)
con búsqueda ampliada y extracción por anotación.

Corrige dos huecos de la descarga del 23 de abril de 2026:
  * Registros cuyo título dice "large subunit ribosomal RNA" sin "16S" o "28S"
    (16S mitocondrial y 28S nuclear) no entraban a la búsqueda por palabras.
  * Mitogenomas completos: el título no menciona los genes; COI (COX1) y 16S
    (rrnL) se extraen de sus anotaciones.

Para cada registro se lee el GenBank completo y se extrae cada marcador según
sus anotaciones (CDS COX1, rRNA 16S/l-rRNA mitocondrial, rRNA 28S/LSU nuclear).
Si un registro de un solo gen no tiene anotación útil, se usa la secuencia
completa cuando el título identifica el marcador sin ambigüedad.

Uso:  python3 descargar_genbank_v4.py [--salida dir] [--email correo]
Salidas: raw_Scolopendra_{COI,16S,28S}.fasta  (cabeceras ACC_S_<título>)
         registro_descarga.tsv                 (qué se extrajo de cada registro y por qué)
"""
import argparse, collections, csv, os, re, sys, time, urllib.parse, urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
CONSULTA = ('Scolopendra[Organism] AND 100:30000[SLEN] AND ('
            'COI OR COX1 OR CO1 OR "cytochrome oxidase subunit I" OR "cytochrome c oxidase subunit I" OR '
            '"cytochrome oxidase subunit 1" OR "cytochrome c oxidase subunit 1" OR '
            '16S OR rrnL OR "large subunit ribosomal RNA" OR 28S OR '
            'mitochondrion[Title] OR "mitochondrial genome"[Title])')


def get(url, data=None, intentos=4):
    for i in range(intentos):
        try:
            req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode() if data else None)
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == intentos - 1:
                raise
            time.sleep(3 * (i + 1))


def parse_gb(texto):
    """Parser mínimo de GenBank: acc, definición, organismo, fecha, secuencia, features."""
    for bloque in texto.split("\n//"):
        if "LOCUS" not in bloque:
            continue
        acc = re.search(r"^ACCESSION\s+(\S+)", bloque, re.M)
        if not acc:
            continue
        defin = re.search(r"^DEFINITION\s+(.*?)\n(?=\S)", bloque, re.M | re.S)
        defin = " ".join(defin.group(1).split()) if defin else ""
        org = re.search(r"/organism=\"([^\"]+)\"", bloque)
        fecha = re.search(r"^LOCUS.*?(\d{2}-[A-Z]{3}-\d{4})", bloque, re.M)
        seq = ""
        if "\nORIGIN" in bloque:
            seq = re.sub(r"[^a-zA-Z]", "", bloque.split("\nORIGIN", 1)[1]).upper()
        feats = []
        if "\nFEATURES" in bloque:
            ft = bloque.split("\nFEATURES", 1)[1].split("\nORIGIN", 1)[0]
            cur = None
            for ln in ft.split("\n")[1:]:
                if len(ln) > 5 and ln[5] != " ":
                    cur = {"tipo": ln[5:21].strip(), "loc": ln[21:].strip(), "q": collections.defaultdict(str)}
                    feats.append(cur); last = None
                elif cur is not None and ln.strip().startswith("/"):
                    m = re.match(r"\s*/(\w+)=?(.*)", ln)
                    last = m.group(1); cur["q"][last] += m.group(2).strip('"')
                elif cur is not None and last:
                    cur["q"][last] += " " + ln.strip().strip('"')
                elif cur is not None:
                    cur["loc"] += ln.strip()
        yield {"acc": acc.group(1), "def": defin, "org": org.group(1) if org else "", "fecha": fecha.group(1) if fecha else "",
               "seq": seq, "feats": feats}


COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def extraer(seq, loc):
    """Extrae una localización simple (join/complement incluidos)."""
    comp = loc.startswith("complement(")
    inner = re.sub(r"^complement\((.*)\)$", r"\1", loc)
    partes = []
    for a, b in re.findall(r"<?(\d+)\.\.>?(\d+)", inner):
        partes.append(seq[int(a) - 1:int(b)])
    if not partes:
        return ""
    s = "".join(partes)
    if comp or "complement" in inner:
        s = s.translate(COMP)[::-1]
    return s


def clasificar_feature(f, mito):
    q = " ".join(f["q"].get(k, "") for k in ("gene", "product", "note")).lower()
    if f["tipo"] == "CDS" and re.search(r"\bco(x|)1\b|\bcoi\b|cytochrome c? ?oxidase subunit (i|1)\b", q):
        return "COI"
    if f["tipo"] in ("rRNA", "misc_RNA", "gene"):
        if re.search(r"\b16s\b|rrnl|l-rrna|lrrna", q) or (mito and re.search(r"large subunit|lsu", q)):
            return "16S"
        if re.search(r"\b2[68]s\b", q) or (not mito and re.search(r"large subunit|lsu", q)):
            return "28S"
    return None


def clasificar_titulo(t):
    T = t.lower(); mito = "mitochondri" in T
    out = set()
    if re.search(r"\bco(x|)1\b|\bcoi\b|cytochrome c? ?oxidase subunit (i|1)\b", T):
        out.add("COI")
    if re.search(r"\b16s\b|rrnl", T) or (mito and "large subunit ribosomal" in T):
        out.add("16S")
    if re.search(r"\b2[68]s\b", T) or (not mito and "large subunit ribosomal" in T):
        out.add("28S")
    return out


def localizar(ref, gen):
    """Región de `gen` homóloga a `ref` (alineamiento local, ambas cadenas). Devuelve (secuencia, identidad, coordenadas)."""
    from Bio import Align
    al = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2)
    mejor = None
    gen2 = gen + gen[:len(ref) + 200]          # mitogenoma circular: el gen puede cruzar el origen
    for hebra, g in (("+", gen2), ("-", gen2.translate(COMP)[::-1])):
        a = al.align(ref, g)[0]
        if mejor is None or a.score > mejor[0]:
            mejor = (a.score, hebra, a, g)
    sc, hebra, a, g = mejor
    (r0, r1), (g0, g1) = (a.aligned[0][0][0], a.aligned[0][-1][1]), (a.aligned[1][0][0], a.aligned[1][-1][1])
    ident = sum(1 for x, y in zip(*a[:2]) if x == y and x != "-") / max(1, r1 - r0)
    return g[g0:g1], ident, f"{hebra}{g0 + 1}..{g1}", (r1 - r0) / len(ref)


def cabecera(acc, titulo):
    t = re.sub(r"^UNVERIFIED:\s*", "", titulo)
    t = re.sub(r"^Scolopendra\s+", "", t)
    pal = re.findall(r"[A-Za-z0-9.\-]+", t)
    return acc.split(".")[0] + "_S_" + "_".join(pal[:6])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--salida", default=".")
    ap.add_argument("--email", default="")
    a = ap.parse_args()
    os.makedirs(a.salida, exist_ok=True)
    extra = {"email": a.email, "tool": "scolopendra_v4"} if a.email else {}
    r = get(f"{E}/esearch.fcgi", {"db": "nuccore", "term": CONSULTA, "retmax": 10000, "usehistory": "y", **extra})
    n = int(re.search(r"<Count>(\d+)</Count>", r).group(1))
    we = re.search(r"<WebEnv>([^<]+)", r).group(1); qk = re.search(r"<QueryKey>([^<]+)", r).group(1)
    print(f"Registros encontrados: {n}", file=sys.stderr)
    regs = []
    for st in range(0, n, 200):
        txt = get(f"{E}/efetch.fcgi", {"db": "nuccore", "query_key": qk, "WebEnv": we, "retstart": st, "retmax": 200,
                                        "rettype": "gb", "retmode": "text", **extra})
        regs += list(parse_gb(txt))
        print(f"  {len(regs)}/{n}", file=sys.stderr)
        time.sleep(0.4)
    salida = {m: [] for m in ("COI", "16S", "28S")}
    log = []
    # referencias anotadas para mitogenomas sin anotación (los UNVERIFIED de GenBank)
    refs = {}
    for g in regs:
        if "mitochondri" in g["def"].lower() and len(g["seq"]) > 10000 and g["feats"]:
            for f in g["feats"]:
                m = clasificar_feature(f, True)
                if m in ("COI", "16S") and m not in refs:
                    s_ = extraer(g["seq"], f["loc"])
                    if len(s_) > 900:
                        refs[m] = (g["acc"], s_)
    for g in regs:
        if not g["org"].startswith("Scolopendra"):
            log.append((g["acc"], g["org"], g["def"], "", "otro organismo")); continue
        mito = "mitochondri" in g["def"].lower()
        es_mitogenoma = mito and len(g["seq"]) > 10000
        hallado = {}
        for f in g["feats"]:
            m = clasificar_feature(f, mito or es_mitogenoma)
            if m and m not in hallado:
                s = extraer(g["seq"], f["loc"])
                if len(s) >= 100:
                    hallado[m] = (s, f"anotación {f['tipo']} {f['loc']}")
        tit = clasificar_titulo(g["def"])
        if not es_mitogenoma:
            for m in tit:
                if m not in hallado and len(tit) == 1:
                    hallado[m] = (g["seq"], "secuencia completa (título)")
            for m in list(hallado):
                if tit and m not in tit:
                    del hallado[m]         # p. ej. un 16S anotado dentro de un registro de COI con región adyacente
        if es_mitogenoma and refs:
            for m in ("COI", "16S"):
                if m not in hallado and m in refs:
                    s_, ident, coord, cob = localizar(refs[m][1], g["seq"])
                    if cob >= 0.8 and ident >= 0.65:
                        hallado[m] = (s_, f"alineamiento con {refs[m][0]} {coord} (identidad {ident:.2f}, cobertura {cob:.2f})")
        if not hallado:
            log.append((g["acc"], g["org"], g["def"], "", "sin marcador reconocible")); continue
        for m, (s, como) in hallado.items():
            salida[m].append((cabecera(g["acc"], g["def"]), s))
            log.append((g["acc"], g["org"], g["def"], m, como + (" [mitogenoma]" if es_mitogenoma else "")))
    for m, L in salida.items():
        vistos = set()
        with open(os.path.join(a.salida, f"raw_Scolopendra_{m}.fasta"), "w") as o:
            for h, s in L:
                if h in vistos:
                    continue
                vistos.add(h); o.write(f">{h}\n{s}\n")
        print(f"{m}: {len(vistos)} secuencias", file=sys.stderr)
    with open(os.path.join(a.salida, "registro_descarga.tsv"), "w", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["accesion", "organismo", "titulo", "marcador", "extraccion"])
        w.writerows(log)
    with open(os.path.join(a.salida, "consulta.txt"), "w") as o:
        o.write(f"Fecha: {time.strftime('%Y-%m-%d')}\nBase: nuccore\nConsulta: {CONSULTA}\nRegistros: {n}\n")


if __name__ == "__main__":
    main()
