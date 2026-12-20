#!/usr/bin/env bash
# =============================================================================
#  analisis_filogenetico_integrador.sh
#  Script maestro (Ubuntu/Debian; compatible con entornos conda) para el
#  análisis filogenético comparativo e integrador de 16S, 28S y COI en
#  Scolopendromorpha (o cualquier conjunto de 2+ marcadores).
#
#  ENTRADA (en el directorio -i):  16S.fa 28S.fa COI.fa  +  16S.nwk 28S.nwk COI.nwk
#     (alias aceptados: .fasta/.fas/.aln y .tre/.tree/.treefile)
#     Opcional: mapa_taxones.tsv  (columnas: etiqueta [id_puente genero especie linaje])
#       - id_puente: declara que etiquetas distintas entre marcadores son el MISMO
#         terminal biológico (p. ej. voucher con accesiones diferentes por gen).
#
#  USO:
#     bash analisis_filogenetico_integrador.sh -i datos/ -o resultados_filogenia
#     bash analisis_filogenetico_integrador.sh --demo            # datos sintéticos de prueba
#     bash analisis_filogenetico_integrador.sh -i datos/ --grupo-externo Lithobius --hilos 8
#
#  OPCIONES:
#     -i|--entrada DIR          directorio con FASTA y Newick (def: .)
#     -o|--salida DIR           directorio de resultados (def: resultados_filogenia)
#     --marcadores LISTA        def: 16S,28S,COI
#     --grupo-externo LISTA     taxones/géneros/familias (sólo para enraizar figuras)
#     --umbral-soporte N        soporte "alto" en escala 0-100 (def: 70 bootstrap; 95 UFBoot/PP)
#     --min-solapamiento N      mínimo de terminales compartidos para métricas (def: 4)
#     --bootstrap-mrp N         réplicas bootstrap de la matriz MRP (def: 100; 0 = sin)
#     --replicas-puente N       réplicas de representante en el módulo puente (def: 100)
#     --iqtree auto|no          pruebas AU/SH con IQ-TREE si está disponible (def: auto)
#     --hilos N                 hilos para IQ-TREE (def: 2)
#     --sin-instalar            no intentar instalar dependencias
#     --sin-R                   forzar respaldos Python (sin phangorn)
#     --demo [normal|bajo_solapamiento]  genera datos sintéticos en <salida>/datos_demo y los analiza
#
#  ARQUITECTURA:
#     Bash = orquestador (dependencias, instalación, validación, reintentos seguros).
#     Python (motor_filogenetico.py, escrito en 00_bitacora/) = análisis.
#     R/phangorn (opcional) = MRP por parsimonia + verificación cruzada de RF.
#     IQ-TREE (opcional) = pruebas de topología AU/SH sobre el núcleo común.
#     Toda herramienta opcional tiene respaldo en Python: el flujo nunca se detiene
#     por la ausencia de un binario externo.
#
#  NOTA SOBRE gotree: no se requiere. Las métricas (RF, cuartetos, poda) se
#  calculan con una implementación propia verificada contra phangorn::RF.dist
#  cuando R está disponible; así se evita una dependencia más sin perder control.
# =============================================================================
set -Eeuo pipefail
IFS=$'\n\t'

# ----------------------------- argumentos ------------------------------------
ENTRADA="."
SALIDA="resultados_filogenia"
DEMO=""
INSTALAR=1
SIN_R=0
ARGS_MOTOR=()
MARCADORES_LISTA="16S,28S,COI"
while [[ $# -gt 0 ]]; do
  case "$1" in
    -i|--entrada) ENTRADA="$2"; shift 2 ;;
    -o|--salida)  SALIDA="$2"; shift 2 ;;
    --demo) if [[ "${2:-}" =~ ^(normal|bajo_solapamiento)$ ]]; then DEMO="$2"; shift 2; else DEMO="normal"; shift; fi ;;
    --sin-instalar) INSTALAR=0; shift ;;
    --sin-R) SIN_R=1; ARGS_MOTOR+=("--sin-R"); shift ;;
    --marcadores) MARCADORES_LISTA="$2"; ARGS_MOTOR+=("$1" "$2"); shift 2 ;;
    --grupo-externo|--umbral-soporte|--min-solapamiento|--bootstrap-mrp|--replicas-puente|--iqtree|--hilos|--semilla|--max-cuartetos|--mrp-soporte-min)
      ARGS_MOTOR+=("$1" "$2"); shift 2 ;;
    --mrp-sin-ponderar) ARGS_MOTOR+=("$1"); shift ;;
    -h|--help) sed -n '2,45p' "$0"; exit 0 ;;
    *) echo "Opción desconocida: $1 (use -h)"; exit 1 ;;
  esac
done

SALIDA="$(mkdir -p "$SALIDA" && cd "$SALIDA" && pwd)"
BIT="$SALIDA/00_bitacora"
mkdir -p "$BIT" "$SALIDA"/{01_curaduria_qc,02_solapamiento_y_poda,03_congruencia_y_supertree,04_figuras,05_resumen}
LOG="$BIT/analisis_filogenetico.log"
: > "$LOG"

log() {   # log NIVEL "mensaje"  -> pantalla + bitácora con marca de tiempo
  printf '[%s] [%-7s] [orquestador] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$1" "$2" | tee -a "$LOG"
}
trap 'log ERROR "Fallo inesperado en la línea $LINENO (comando: $BASH_COMMAND)"' ERR

log INFO "Inicio del análisis filogenético comparativo e integrador"
log INFO "Sistema: $(. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME" || uname -a)"
log INFO "Salida: $SALIDA"

# ----------------------- gestor de paquetes disponible ------------------------
# Prioridad: entorno conda activo (respeta el entorno del usuario) > apt > pip.
CONDA_CMD=""
if [[ -n "${CONDA_PREFIX:-}" ]]; then
  for c in mamba micromamba conda; do command -v "$c" >/dev/null 2>&1 && { CONDA_CMD="$c"; break; }; done
fi
SUDO=""
APT_OK=0
if command -v apt-get >/dev/null 2>&1; then
  if [[ $EUID -eq 0 ]]; then APT_OK=1
  elif sudo -n true 2>/dev/null; then SUDO="sudo -n"; APT_OK=1
  elif [[ -t 0 ]] && command -v sudo >/dev/null 2>&1; then SUDO="sudo"; APT_OK=1   # pedirá contraseña
  fi
fi
log INFO "Gestores: conda=${CONDA_CMD:-no} | apt=$([[ $APT_OK -eq 1 ]] && echo sí || echo no) | pip=$(command -v pip3 >/dev/null 2>&1 && echo sí || echo no)"

APT_ACTUALIZADO=0
instalar_apt() {
  [[ $APT_OK -eq 1 && $INSTALAR -eq 1 ]] || return 1
  if [[ $APT_ACTUALIZADO -eq 0 ]]; then $SUDO apt-get update -qq >>"$LOG" 2>&1 || true; APT_ACTUALIZADO=1; fi
  log INFO "apt-get install $*"
  DEBIAN_FRONTEND=noninteractive $SUDO apt-get install -y -qq "$@" >>"$LOG" 2>&1
}
instalar_conda() {
  [[ -n "$CONDA_CMD" && $INSTALAR -eq 1 ]] || return 1
  log INFO "$CONDA_CMD install $*"
  "$CONDA_CMD" install -y -q -c conda-forge -c bioconda "$@" >>"$LOG" 2>&1
}

# ------------------------------ Python ----------------------------------------
PY="$(command -v python3 || true)"
if [[ -z "$PY" ]]; then
  log WARNING "python3 ausente; intentando instalar"
  instalar_conda python || instalar_apt python3 python3-pip python3-venv || { log ERROR "No hay python3"; exit 1; }
  PY="$(command -v python3)"
fi
modulos_ok() { "$1" -c "import numpy, pandas, matplotlib" >/dev/null 2>&1; }
if ! modulos_ok "$PY"; then
  log WARNING "Faltan módulos Python (numpy/pandas/matplotlib); autocorrección: instalación escalonada"
  instalar_conda numpy pandas matplotlib scipy \
    || instalar_apt python3-numpy python3-pandas python3-matplotlib python3-scipy \
    || "$PY" -m pip install --user -q numpy pandas matplotlib scipy >>"$LOG" 2>&1 \
    || "$PY" -m pip install --user -q --break-system-packages numpy pandas matplotlib scipy >>"$LOG" 2>&1 \
    || true
  if ! modulos_ok "$PY"; then
    log WARNING "Respaldo: entorno virtual aislado en $BIT/venv"
    "$PY" -m venv "$BIT/venv" >>"$LOG" 2>&1 \
      || { instalar_apt python3-venv && "$PY" -m venv "$BIT/venv" >>"$LOG" 2>&1; } || true
    if [[ -x "$BIT/venv/bin/python" ]]; then
      "$BIT/venv/bin/python" -m pip install -q numpy pandas matplotlib scipy >>"$LOG" 2>&1 || true
      modulos_ok "$BIT/venv/bin/python" && PY="$BIT/venv/bin/python"
    fi
  fi
  modulos_ok "$PY" || { log ERROR "No fue posible obtener numpy/pandas/matplotlib"; exit 1; }
fi
"$PY" -c "import scipy" >/dev/null 2>&1 || {
  log INFO "scipy ausente (opcional: valor p exacto de chi²); intento de instalación"
  instalar_conda scipy || instalar_apt python3-scipy || "$PY" -m pip install -q --user scipy >>"$LOG" 2>&1 \
    || "$PY" -m pip install -q --user --break-system-packages scipy >>"$LOG" 2>&1 || log WARNING "Sin scipy: se usa chi² aproximado"; }
log INFO "Python: $PY ($("$PY" --version 2>&1))"

# ------------------------------ R + phangorn (opcional) -----------------------
r_ok() { command -v Rscript >/dev/null 2>&1 && Rscript -e 'suppressPackageStartupMessages(library(phangorn))' >/dev/null 2>&1; }
if [[ $SIN_R -eq 0 ]] && ! r_ok; then
  log WARNING "R/phangorn no disponible (MRP por parsimonia); intentando instalar"
  instalar_conda r-base r-phangorn || instalar_apt r-base-core r-cran-phangorn || true
  if ! r_ok && command -v Rscript >/dev/null 2>&1 && [[ $INSTALAR -eq 1 ]]; then
    log INFO "Intento CRAN (puede tardar): install.packages('phangorn')"
    timeout 1800 Rscript -e 'dir.create(Sys.getenv("R_LIBS_USER"),recursive=TRUE,showWarnings=FALSE);.libPaths(Sys.getenv("R_LIBS_USER"));install.packages("phangorn",repos="https://cloud.r-project.org",lib=Sys.getenv("R_LIBS_USER"))' >>"$LOG" 2>&1 || true
  fi
  r_ok && log INFO "R/phangorn instalado" || log WARNING "Sin R/phangorn: se usará el superárbol de consenso promedio (respaldo Python)"
fi

# ------------------------------ IQ-TREE (opcional) ----------------------------
iq_ok() { command -v iqtree3 >/dev/null 2>&1 || command -v iqtree2 >/dev/null 2>&1 || command -v iqtree >/dev/null 2>&1; }
if ! iq_ok && [[ " ${ARGS_MOTOR[*]:-} " != *" --iqtree no "* ]]; then
  log WARNING "IQ-TREE no disponible (pruebas AU/SH opcionales); intentando instalar"
  instalar_conda iqtree || instalar_apt iqtree || true
  iq_ok && log INFO "IQ-TREE instalado" || log WARNING "Sin IQ-TREE: se omiten pruebas AU/SH"
fi

# ------------------------------ datos de entrada ------------------------------
if [[ -n "$DEMO" ]]; then
  ENTRADA="$SALIDA/datos_demo"; mkdir -p "$ENTRADA"
  ARGS_MOTOR+=("--demo" "$DEMO")
  log INFO "Modo demostración ($DEMO): datos sintéticos en $ENTRADA"
else
  ENTRADA="$(cd "$ENTRADA" && pwd)"
  existe_alguno() { local f; for f in "$@"; do [[ -s "$f" ]] && return 0; done; return 1; }
  n=0
  IFS=',' read -r -a _MARC <<< "$MARCADORES_LISTA"
  for m in "${_MARC[@]}"; do
    if existe_alguno "$ENTRADA/$m".{fa,fasta,fas,fna,aln} && existe_alguno "$ENTRADA/$m".{nwk,tre,tree,treefile,newick}; then
      n=$((n+1))
    else
      log WARNING "Archivos de $m incompletos o vacíos en $ENTRADA"
    fi
  done
  # (los originales NUNCA se modifican: el motor trabaja sobre copias saneadas)
  [[ $n -ge 2 ]] || { log ERROR "Se requieren FASTA+Newick de al menos 2 marcadores en $ENTRADA"; exit 1; }
fi

# ------------------------------ motor Python ----------------------------------
MOTOR="$BIT/motor_filogenetico.py"
cat > "$MOTOR" <<'EOF_MOTOR_PY'
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =============================================================================
#  motor_filogenetico.py  —  Motor analítico del flujo integrador multimarcador
#  (16S, 28S, COI) para Scolopendromorpha. Lo genera y ejecuta el script maestro
#  Bash; puede correrse también de forma independiente:
#     python3 motor_filogenetico.py --entrada DIR --salida resultados_filogenia
#
#  Filosofía: NO se concatenan los marcadores ni se calcula un consenso clásico
#  sobre árboles con distinto conjunto de hojas. Se comparan árboles sólo sobre
#  terminales compartidos (poda exacta), se distingue conflicto con soporte de
#  simple falta de resolución, y la síntesis se presenta como "hipótesis
#  integradora" (superárbol MRP / consenso promedio), nunca como consenso.
#
#  Dependencias mínimas: numpy, pandas, matplotlib (scipy opcional).
#  Opcionales con respaldo automático: R + phangorn (MRP parsimonia y
#  verificación cruzada de RF), IQ-TREE (pruebas AU/SH), ASTER/ASTRAL.
# =============================================================================
import os, sys, re, io, json, math, random, argparse, logging, itertools
import shutil, subprocess, time, datetime, unicodedata, collections, textwrap
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")                     # backend sin pantalla (servidores)
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

try:
    from scipy.stats import chi2 as _chi2
    HAVE_SCIPY = True
except Exception:                         # respaldo: sin scipy no hay valor p exacto
    HAVE_SCIPY = False

# -----------------------------------------------------------------------------
# 0. Bitácora: log continuo con marca de tiempo, etapa y nivel. Además de los
#    mensajes se acumulan DECISIONES, ADVERTENCIAS y AUTOCORRECCIONES para el
#    resumen final (trazabilidad metodológica completa).
# -----------------------------------------------------------------------------
LOG = logging.getLogger("filogenia")
ETAPA = ["inicio"]
REGISTRO = {"decisiones": [], "advertencias": [], "autocorrecciones": []}


def configurar_log(ruta_log):
    LOG.setLevel(logging.DEBUG)
    LOG.handlers.clear()
    fmt = logging.Formatter("[%(asctime)s] [%(levelname)-7s] %(message)s",
                            datefmt="%Y-%m-%d %H:%M:%S")
    fh = logging.FileHandler(ruta_log, mode="a", encoding="utf-8")
    fh.setFormatter(fmt); fh.setLevel(logging.DEBUG)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt); sh.setLevel(logging.INFO)
    LOG.addHandler(fh); LOG.addHandler(sh)


def log(msg, nivel="info"):
    getattr(LOG, nivel)(f"[{ETAPA[0]}] {msg}")


def decision(msg):
    REGISTRO["decisiones"].append(f"[{ETAPA[0]}] {msg}")
    log("DECISIÓN METODOLÓGICA: " + msg)


def advertencia(msg):
    REGISTRO["advertencias"].append(f"[{ETAPA[0]}] {msg}")
    log("ADVERTENCIA: " + msg, "warning")


def autocorreccion(msg):
    REGISTRO["autocorrecciones"].append(f"[{ETAPA[0]}] {msg}")
    log("AUTOCORRECCIÓN: " + msg, "warning")


def etapa(nombre):
    ETAPA[0] = nombre
    LOG.info("=" * 78)
    LOG.info(f"ETAPA: {nombre}")
    LOG.info("=" * 78)


def validar_archivo(ruta, minimo_bytes=1, descripcion=""):
    """Validación post-paso: el archivo existe y no está vacío."""
    ok = os.path.isfile(ruta) and os.path.getsize(ruta) >= minimo_bytes
    if not ok:
        advertencia(f"Validación fallida ({descripcion}): {ruta} ausente o vacío")
    return ok


def escribir_tsv(df, ruta, descripcion=""):
    df.to_csv(ruta, sep="\t", index=False, na_rep="NA")
    if not validar_archivo(ruta, 2, descripcion):
        # autocorrección: reintento con codificación explícita
        df.to_csv(ruta, sep="\t", index=False, na_rep="NA", encoding="utf-8")
        autocorreccion(f"Reescritura de {ruta}")
    return ruta


# -----------------------------------------------------------------------------
# 1. Saneamiento de etiquetas y extracción de identificadores puente.
#    Se conserva SIEMPRE la etiqueta original en una tabla de trazabilidad.
# -----------------------------------------------------------------------------
# Diccionario editable género -> familia (linaje puente) para Scolopendromorpha.
# Sirve como "identificador de linaje" cuando ni terminales ni géneros coinciden.
LINAJES_SCOLOPENDROMORPHA = {
    # Scolopendridae: Scolopendrinae
    "Scolopendra": "Scolopendridae", "Cormocephalus": "Scolopendridae",
    "Asanada": "Scolopendridae", "Hemiscolopendra": "Scolopendridae",
    "Arthrorhabdus": "Scolopendridae", "Campylostigmus": "Scolopendridae",
    "Colobopleurus": "Scolopendridae", "Akymnopellis": "Scolopendridae",
    "Trematoptychus": "Scolopendridae", "Rhoda": "Scolopendridae",
    "Notiasemus": "Scolopendridae", "Paracormocephalus": "Scolopendridae",
    # Scolopendridae: Otostigminae
    "Otostigmus": "Scolopendridae", "Rhysida": "Scolopendridae",
    "Ethmostigmus": "Scolopendridae", "Alipes": "Scolopendridae",
    "Digitipes": "Scolopendridae", "Sterropristes": "Scolopendridae",
    "Edentistoma": "Scolopendridae", "Alluropus": "Scolopendridae",
    # Clado de escolopendromorfos ciegos
    "Cryptops": "Cryptopidae", "Paracryptops": "Cryptopidae",
    "Scolopocryptops": "Scolopocryptopidae", "Newportia": "Scolopocryptopidae",
    "Dinocryptops": "Scolopocryptopidae", "Tidops": "Scolopocryptopidae",
    "Kethops": "Scolopocryptopidae", "Ectonocryptops": "Scolopocryptopidae",
    "Ectonocryptoides": "Scolopocryptopidae", "Otocryptops": "Scolopocryptopidae",
    "Plutonium": "Plutoniumidae", "Theatops": "Plutoniumidae",
    "Mimops": "Mimopidae",
    # Grupos externos frecuentes (otros Chilopoda)
    "Lithobius": "Lithobiomorpha", "Scutigera": "Scutigeromorpha",
    "Craterostigmus": "Craterostigmomorpha", "Strigamia": "Geophilomorpha",
    "Geophilus": "Geophilomorpha", "Mecistocephalus": "Geophilomorpha",
}
PALABRAS_NO_GENERO = {"Voucher", "Isolate", "Strain", "Specimen", "Clone",
                      "Haplotype", "Hap", "Sample", "Seq", "Gene", "Partial",
                      "Mitochondrion", "Mitochondrial", "Cytochrome", "Large",
                      "Small", "Ribosomal", "Subunit", "Complete", "UNVERIFIED",
                      "Uncultured", "Unknown", "Cf", "Aff", "Nr", "NA", "Sp"}
RE_ACCESION = re.compile(r"(?<![A-Za-z0-9])([A-Z]{1,2}_?\d{5,8})(?:\.\d+)?(?![0-9])")


def sanear(etiqueta):
    """Etiqueta segura para Newick/FASTA/R/IQ-TREE: ASCII, sin espacios ni
    caracteres reservados ( ) [ ] : ; , ' "  — reversible vía tabla de trazas."""
    s = str(etiqueta).strip().strip("'\"")
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode()
    s = re.sub(r"\s+", "_", s)
    s = re.sub(r"[^A-Za-z0-9_.\-]", "_", s)
    s = re.sub(r"_+", "_", s).strip("_.")
    return s or "SIN_NOMBRE"


def extraer_taxon(texto):
    """Devuelve (genero, epiteto, accesion) a partir de una etiqueta libre.
    Prioriza géneros conocidos del diccionario; si no, la primera palabra
    capitalizada tipo 'Genus'. Epítetos indeterminados (sp., cf.) se marcan."""
    acc = None
    m = RE_ACCESION.search(str(texto))
    if m:
        acc = m.group(1)
    toks = [t for t in re.split(r"[_\s|/]+", str(texto)) if t]
    genero, epiteto, idx = None, None, None
    for i, t in enumerate(toks):                      # 1) géneros conocidos
        tt = t.strip(".,;:()[]")
        if tt in LINAJES_SCOLOPENDROMORPHA:
            genero, idx = tt, i
            break
    if genero is None:                                # 2) patrón 'Genus'
        for i, t in enumerate(toks):
            tt = t.strip(".,;:()[]")
            if re.fullmatch(r"[A-Z][a-z]{2,}", tt) and tt not in PALABRAS_NO_GENERO:
                genero, idx = tt, i
                break
    if genero is not None:
        j = idx + 1
        while j < len(toks) and toks[j].strip(".").lower() in ("cf", "aff", "nr", "gr"):
            j += 1
        if j < len(toks):
            e = toks[j].strip(".,;:()[]")
            if re.fullmatch(r"[a-z][a-z\-]{2,}", e) and e not in ("sp", "spp", "voucher",
                                                                 "isolate", "strain"):
                epiteto = e
            elif re.fullmatch(r"sp{1,2}\d*[A-Za-z]?", e):
                epiteto = None            # indeterminado: no se fusiona con otros 'sp.'
    return genero, epiteto, acc


# -----------------------------------------------------------------------------
# 2. Lectura robusta de FASTA (CRLF->LF, BOM, minúsculas, U->T, caracteres
#    no IUPAC). Devuelve registros y un informe de normalización.
# -----------------------------------------------------------------------------
IUPAC_ADN = set("ACGTRYSWKMBDHVN-")


def leer_fasta(ruta):
    crudo = open(ruta, "rb").read()
    info = {"crlf": b"\r" in crudo, "bom": crudo.startswith(b"\xef\xbb\xbf"),
            "lineas_previas_descartadas": 0, "caracteres_no_iupac": 0}
    txt = crudo.decode("utf-8", errors="replace").lstrip("﻿")
    txt = txt.replace("\r\n", "\n").replace("\r", "\n")
    regs, nombre, sec = [], None, []
    for linea in txt.split("\n"):
        linea = linea.strip()
        if not linea:
            continue
        if linea.startswith(">"):
            if nombre is not None:
                regs.append([nombre, "".join(sec)])
            nombre, sec = linea[1:].strip(), []
        elif nombre is None:
            info["lineas_previas_descartadas"] += 1
        else:
            sec.append(re.sub(r"\s+", "", linea))
    if nombre is not None:
        regs.append([nombre, "".join(sec)])
    for r in regs:
        s = r[1].upper().replace("U", "T").replace(".", "-").replace("?", "N")
        malos = sum(1 for c in s if c not in IUPAC_ADN)
        info["caracteres_no_iupac"] += malos
        if malos:
            s = "".join(c if c in IUPAC_ADN else "N" for c in s)
        r[1] = s
    return regs, info


def escribir_fasta(regs, ruta, ancho=80):
    with open(ruta, "w", newline="\n") as fh:
        for n, s in regs:
            fh.write(f">{n}\n")
            for i in range(0, len(s), ancho):
                fh.write(s[i:i + ancho] + "\n")
    return validar_archivo(ruta, 2, "FASTA")


# -----------------------------------------------------------------------------
# 3. Árboles: analizador Newick propio (comillas, comentarios [&...], longitudes,
#    soportes tipo '95', '0.95' o 'SH-aLRT/UFBoot' = '80/97'). Implementación
#    autocontenida para no depender de binarios externos (respaldo universal).
# -----------------------------------------------------------------------------
class Nodo:
    __slots__ = ("nombre", "long", "hijos", "padre", "soporte", "crudo")

    def __init__(self, padre=None):
        self.nombre, self.long, self.hijos = None, None, []
        self.padre, self.soporte, self.crudo = padre, None, None

    def es_hoja(self):
        return not self.hijos


def _tokenizar_newick(s):
    toks, i, n = [], 0, len(s)
    while i < n:
        c = s[i]
        if c == "[":                                   # comentario / NHX
            j = s.find("]", i)
            i = n if j < 0 else j + 1
            continue
        if c in "(),:;":
            toks.append(c); i += 1; continue
        if c.isspace():
            i += 1; continue
        if c in "'\"":                                 # etiqueta entrecomillada
            q, j, buf = c, i + 1, []
            while j < n:
                if s[j] == q and j + 1 < n and s[j + 1] == q:
                    buf.append(q); j += 2; continue
                if s[j] == q:
                    break
                buf.append(s[j]); j += 1
            toks.append(("Q", "".join(buf))); i = j + 1; continue
        j = i
        while j < n and s[j] not in "(),:;[" and not s[j].isspace():
            j += 1
        # etiquetas sin comillas con espacios internos (error frecuente): se unen
        lab = s[i:j]
        while j < n and s[j] == " ":
            k = j
            while k < n and s[k] == " ":
                k += 1
            if k < n and s[k] not in "(),:;[":
                m = k
                while m < n and s[m] not in "(),:;[" and not s[m].isspace():
                    m += 1
                lab += "_" + s[k:m]; j = m
            else:
                break
        toks.append(("L", lab)); i = j
    return toks


def _parsear_soporte(crudo):
    """'95' -> 95 ; '0.95' -> 0.95 ; '80/97' -> 97 (último valor = UFBoot en
    IQ-TREE). Devuelve (valor, n_componentes) o (None, 0)."""
    if crudo is None:
        return None, 0
    partes = [p for p in re.split(r"[/|]", str(crudo)) if p != ""]
    vals = []
    for p in partes:
        try:
            vals.append(float(p))
        except ValueError:
            return None, 0
    return (vals[-1], len(vals)) if vals else (None, 0)


def leer_newick_texto(texto):
    toks = _tokenizar_newick(texto)
    if not toks:
        raise ValueError("Newick vacío")
    raiz = Nodo(); cur = raiz; esperar_long = False; prof = 0
    for t in toks:
        if t == "(":
            nuevo = Nodo(cur); cur.hijos.append(nuevo); cur = nuevo; prof += 1
        elif t == ",":
            if cur.padre is None:
                raise ValueError("coma fuera de paréntesis")
            nuevo = Nodo(cur.padre); cur.padre.hijos.append(nuevo); cur = nuevo
        elif t == ")":
            if cur.padre is None:
                raise ValueError("paréntesis desbalanceados")
            cur = cur.padre; prof -= 1
        elif t == ":":
            esperar_long = True; continue
        elif t == ";":
            break
        else:
            val = t[1]
            if esperar_long:
                try:
                    cur.long = float(val)
                except ValueError:
                    cur.long = None
            else:
                cur.crudo = val
        esperar_long = False
    if prof != 0:
        raise ValueError("paréntesis desbalanceados")
    # asignar nombres (hojas) y soportes (internos)
    for nd in recorrer(raiz):
        if nd.es_hoja():
            nd.nombre = nd.crudo
        else:
            nd.soporte, _ = _parsear_soporte(nd.crudo)
    if any(h.nombre in (None, "") for h in hojas(raiz)):
        raise ValueError("hojas sin nombre")
    return raiz


def recorrer(raiz):
    """Recorrido en preorden iterativo (evita límites de recursión)."""
    pila = [raiz]
    while pila:
        nd = pila.pop()
        yield nd
        pila.extend(reversed(nd.hijos))


def postorden(raiz):
    return list(reversed(list(recorrer(raiz))))


def hojas(raiz):
    return [n for n in recorrer(raiz) if n.es_hoja()]


def nombres_hojas(raiz):
    return [n.nombre for n in hojas(raiz)]


def copiar_arbol(raiz):
    mapa = {}
    for nd in recorrer(raiz):
        nuevo = Nodo(mapa.get(id(nd.padre)))
        nuevo.nombre, nuevo.long, nuevo.soporte, nuevo.crudo = nd.nombre, nd.long, nd.soporte, nd.crudo
        if nuevo.padre is not None:
            nuevo.padre.hijos.append(nuevo)
        mapa[id(nd)] = nuevo
    return mapa[id(raiz)]


def _fmt_soporte(v):
    if v is None:
        return ""
    return str(int(round(v))) if v > 1.0 else f"{v:.2f}"


def a_newick(raiz, longitudes=True, soportes=True, etiquetas_internas=None):
    """Serializa a Newick. etiquetas_internas: dict id(nodo)->texto (se
    entrecomilla) para anotaciones de trazabilidad."""
    def nom(s):
        return s if re.fullmatch(r"[A-Za-z0-9_.\-]+", s) else "'" + s.replace("'", "''") + "'"

    def rec(nd):
        if nd.es_hoja():
            s = nom(nd.nombre)
        else:
            s = "(" + ",".join(rec(h) for h in nd.hijos) + ")"
            if etiquetas_internas and id(nd) in etiquetas_internas:
                s += "'" + etiquetas_internas[id(nd)].replace("'", "") + "'"
            elif soportes and nd.soporte is not None and nd.padre is not None:
                s += _fmt_soporte(nd.soporte)
        if longitudes and nd.long is not None and nd.padre is not None:
            s += f":{nd.long:.6g}"
        return s
    sys.setrecursionlimit(max(10000, sys.getrecursionlimit()))
    return rec(raiz) + ";"


def suprimir_unarios(raiz):
    """Tras podar: elimina nodos con un solo hijo (suma longitudes; el soporte
    de la arista resultante es el del hijo, que define la misma bipartición)."""
    cambiado = True
    while cambiado:
        cambiado = False
        for nd in postorden(raiz):
            if not nd.es_hoja() and len(nd.hijos) == 1:
                h = nd.hijos[0]
                if nd.padre is None:                    # raíz unaria: descender
                    h.padre = None
                    if h.long is not None:
                        h.long = None
                    raiz = h
                else:
                    p = nd.padre
                    i = p.hijos.index(nd)
                    p.hijos[i] = h; h.padre = p
                    if nd.long is not None or h.long is not None:
                        h.long = (nd.long or 0.0) + (h.long or 0.0)
                cambiado = True
                break
    return raiz


def podar(raiz, conservar):
    """Copia podada a 'conservar' SIN alterar el árbol original."""
    conservar = set(conservar)
    t = copiar_arbol(raiz)
    for nd in postorden(t):
        if nd.es_hoja() and nd.nombre not in conservar and nd.padre is not None:
            nd.padre.hijos.remove(nd)
    # hojas internas residuales (nodos internos que quedaron sin hijos)
    cambiado = True
    while cambiado:
        cambiado = False
        for nd in postorden(t):
            if nd.padre is not None and not nd.hijos and nd.nombre is None:
                nd.padre.hijos.remove(nd); cambiado = True
    return suprimir_unarios(t)


def desenraizar_trifurcacion(raiz):
    """Representación no enraizada: si la raíz es bifurcada, se convierte en
    trifurcación (la bipartición de la raíz no se cuenta dos veces)."""
    if len(raiz.hijos) == 2:
        a, b = raiz.hijos
        interno = a if not a.es_hoja() else (b if not b.es_hoja() else None)
        if interno is not None:
            otro = b if interno is a else a
            raiz.hijos = list(interno.hijos) + [otro]
            for h in interno.hijos:
                h.padre = raiz
            # soporte de la arista raíz pasa al otro lado si era interno
            if not otro.es_hoja() and otro.soporte is None:
                otro.soporte = interno.soporte
            if otro.long is not None or interno.long is not None:
                otro.long = (otro.long or 0.0) + (interno.long or 0.0)
    return raiz


def leer_newick_archivo(ruta):
    """Lectura con autocorrección: CRLF, ';' final ausente, múltiples árboles
    (se toma el primero), espacios en etiquetas sin comillas."""
    crudo = open(ruta, "rb").read().decode("utf-8", errors="replace").lstrip("﻿")
    info = {"crlf": "\r" in crudo, "reparaciones": []}
    txt = crudo.replace("\r\n", "\n").replace("\r", "\n").strip()
    if txt.upper().startswith("#NEXUS"):
        m = re.search(r"tree\s+[^=]+=\s*(?:\[&[UR]\]\s*)?(.+?;)", txt, re.I | re.S)
        if m:
            txt = m.group(1); info["reparaciones"].append("extraído de bloque NEXUS")
    if ";" not in txt:
        txt += ";"; info["reparaciones"].append("añadido ';' final")
    arboles = [a for a in txt.split(";") if a.strip()]
    if len(arboles) > 1:
        info["reparaciones"].append(f"{len(arboles)} árboles en archivo: se usa el primero")
    t = leer_newick_texto(arboles[0].replace("\n", "") + ";")
    return t, info


def soportes_escala(raiz):
    """Detecta escala de soporte: 'proporcion' (<=1: PP o bootstrap 0-1) o
    'porcentaje'; y si hay valores compuestos (SH-aLRT/UFBoot)."""
    vals, comp = [], 0
    for nd in recorrer(raiz):
        if not nd.es_hoja() and nd.padre is not None:
            v, k = _parsear_soporte(nd.crudo)
            if v is not None:
                vals.append(v); comp = max(comp, k)
    if not vals:
        return {"tiene": False, "escala": None, "compuesto": False, "n": 0}
    return {"tiene": True, "escala": "proporcion" if max(vals) <= 1.0 else "porcentaje",
            "compuesto": comp > 1, "n": len(vals)}


def normalizar_soportes(raiz, info):
    """Lleva todos los soportes a escala 0-100 (comparabilidad entre marcadores)."""
    if info["tiene"] and info["escala"] == "proporcion":
        for nd in recorrer(raiz):
            if nd.soporte is not None:
                nd.soporte *= 100.0
    return raiz

# -----------------------------------------------------------------------------
# 4. Biparticiones (splits) no enraizadas, compatibilidad, RF y cuartetos.
#    Toda comparación se hace en sentido NO enraizado: los árboles génicos no
#    comparten necesariamente raíz, y enraizar artificialmente inflaría el RF.
# -----------------------------------------------------------------------------
def conjuntos_bajo_nodo(raiz):
    """dict id(nodo) -> frozenset de hojas descendientes (postorden)."""
    d = {}
    for nd in postorden(raiz):
        if nd.es_hoja():
            d[id(nd)] = frozenset([nd.nombre])
        else:
            s = set()
            for h in nd.hijos:
                s |= d[id(h)]
            d[id(nd)] = frozenset(s)
    return d


def biparticiones(raiz, universo=None):
    """dict split_canónico -> soporte (máximo si se repite). Canónico = lado que
    NO contiene la hoja de referencia (mínima alfabética). Excluye triviales."""
    d = conjuntos_bajo_nodo(raiz)
    L = d[id(raiz)] if universo is None else frozenset(universo)
    n = len(L)
    ref = min(L)
    out = {}
    for nd in recorrer(raiz):
        if nd.padre is None or nd.es_hoja():
            continue
        S = d[id(nd)] & L
        if 2 <= len(S) <= n - 2:
            k = S if ref not in S else (L - S)
            sop = nd.soporte
            if k in out:
                if sop is not None and (out[k] is None or sop > out[k]):
                    out[k] = sop
            else:
                out[k] = sop
    return out


def canon(S, L):
    S = frozenset(S); L = frozenset(L)
    return S if min(L) not in S else (L - S)


def compatibles(A, B, L):
    """Dos biparticiones A|L-A y B|L-B son compatibles si alguna de las cuatro
    intersecciones es vacía (pueden coexistir en un mismo árbol)."""
    Ac, Bc = L - A, L - B
    return (not (A & B)) or (not (A & Bc)) or (not (Ac & B)) or (not (Ac & Bc))


def rf_normalizado(t1, t2, umbral=None):
    """RF y nRF sobre el mismo conjunto de hojas. Si 'umbral' se da, colapsa
    primero las ramas con soporte < umbral (conflicto 'robusto')."""
    L1, L2 = set(nombres_hojas(t1)), set(nombres_hojas(t2))
    if L1 != L2:
        raise ValueError("RF requiere el mismo conjunto de hojas")
    n = len(L1)
    s1, s2 = biparticiones(t1), biparticiones(t2)
    if umbral is not None:
        s1 = {k: v for k, v in s1.items() if v is None or v >= umbral}
        s2 = {k: v for k, v in s2.items() if v is None or v >= umbral}
    rf = len(set(s1) ^ set(s2))
    mx = 2 * (n - 3)
    return rf, (rf / mx if mx > 0 else float("nan")), len(s1), len(s2)


def distancias_topologicas(raiz, orden):
    """Matriz (n x n) de número de aristas entre hojas (ignora longitudes).
    BFS desde cada hoja: O(n * nodos), suficiente para cientos de terminales."""
    ady = collections.defaultdict(list)
    nodos = list(recorrer(raiz))
    for nd in nodos:
        if nd.padre is not None:
            ady[id(nd)].append(id(nd.padre)); ady[id(nd.padre)].append(id(nd))
    hoja_id = {nd.nombre: id(nd) for nd in nodos if nd.es_hoja()}
    idx = {nm: i for i, nm in enumerate(orden)}
    D = np.zeros((len(orden), len(orden)), dtype=np.int32)
    for nm in orden:
        dist = {hoja_id[nm]: 0}
        cola = collections.deque([hoja_id[nm]])
        while cola:
            u = cola.popleft()
            for v in ady[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1; cola.append(v)
        for nm2 in orden:
            D[idx[nm], idx[nm2]] = dist[hoja_id[nm2]]
    # la raíz bifurcada añade una arista "fantasma": no altera el criterio de 4 puntos
    return D


def muestrear_cuartetos(n, maximo, rng):
    total = math.comb(n, 4)
    if total <= maximo:
        return np.array(list(itertools.combinations(range(n), 4)), dtype=np.int32), total, False
    filas = set()
    while len(filas) < maximo:
        m = rng.integers(0, n, size=(int((maximo - len(filas)) * 1.3) + 10, 4))
        m.sort(axis=1)
        ok = np.all(np.diff(m, axis=1) > 0, axis=1)
        for r in map(tuple, m[ok]):
            filas.add(r)
            if len(filas) >= maximo:
                break
    return np.array(sorted(filas), dtype=np.int32), total, True


def topologias_cuarteto(D, Q):
    """Condición de cuatro puntos sobre distancias topológicas: la topología
    resuelta tiene la suma mínima única; empate triple = cuarteto no resuelto
    (politomía). Códigos: 0=ab|cd, 1=ac|bd, 2=ad|bc, -1=no resuelto."""
    a, b, c, d = Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3]
    s = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]], axis=1)
    mn = s.min(axis=1)
    unico = (s == mn[:, None]).sum(axis=1) == 1
    top = s.argmin(axis=1)
    top[~unico] = -1
    return top


def comparar_cuartetos(t1, t2, maximo=200000, semilla=1):
    """Clasifica cuartetos compartidos: concordantes, discordantes (conflicto
    real de topología) y no resueltos en al menos un árbol (falta de señal)."""
    orden = sorted(nombres_hojas(t1))
    n = len(orden)
    if n < 4:
        return None
    rng = np.random.default_rng(semilla)
    Q, total, muestreado = muestrear_cuartetos(n, maximo, rng)
    D1, D2 = distancias_topologicas(t1, orden), distancias_topologicas(t2, orden)
    q1, q2 = topologias_cuarteto(D1, Q), topologias_cuarteto(D2, Q)
    ambos = (q1 >= 0) & (q2 >= 0)
    conc = ambos & (q1 == q2)
    disc = ambos & (q1 != q2)
    nores = ~ambos
    # conflicto por taxón: fracción de cuartetos resueltos en ambos que son discordantes
    tot_t = np.zeros(n); disc_t = np.zeros(n)
    for j in range(4):
        np.add.at(tot_t, Q[ambos, j], 1)
        np.add.at(disc_t, Q[disc, j], 1)
    k = len(Q)
    res = {"n": n, "cuartetos_evaluados": int(k), "cuartetos_totales": int(total),
           "muestreado": muestreado,
           "concordantes": int(conc.sum()), "discordantes": int(disc.sum()),
           "no_resueltos": int(nores.sum()),
           "compatibilidad_cuartetos": (conc.sum() / ambos.sum()) if ambos.sum() else float("nan"),
           "distancia_cuartetos_norm": disc.sum() / k if k else float("nan"),
           "conflicto_por_taxon": {orden[i]: (disc_t[i] / tot_t[i] if tot_t[i] else float("nan"),
                                              int(tot_t[i])) for i in range(n)}}
    return res


def clasificar_conflictos(t1, t2, umbral1, umbral2, nombre1, nombre2):
    """Para cada bipartición de un árbol ausente en el otro: ¿es INCOMPATIBLE
    (conflicto) o sólo no está resuelta en el otro (falta de señal)? Un
    conflicto es 'fuerte' si ambas biparticiones en pugna superan el umbral."""
    L = frozenset(nombres_hojas(t1))
    s1, s2 = biparticiones(t1), biparticiones(t2)
    filas = []
    for (sa, sb, ua, ub, na, nb) in ((s1, s2, umbral1, umbral2, nombre1, nombre2),
                                     (s2, s1, umbral2, umbral1, nombre2, nombre1)):
        for sp, sop in sa.items():
            if sp in sb:
                filas.append(dict(arbol=na, otro=nb, clado=_clado_txt(sp, L), soporte=sop,
                                  estado="compartido", soporte_rival_max=sb[sp]))
                continue
            rivales = [(k, v) for k, v in sb.items() if not compatibles(sp, k, L)]
            if not rivales:
                estado = "no_resuelto_en_otro (falta de señal)"
                rmax = None
            else:
                vals = [v for _, v in rivales if v is not None]
                rmax = max(vals) if vals else None
                fuerte = (sop is not None and ua is not None and sop >= ua and
                          rmax is not None and ub is not None and rmax >= ub)
                estado = "conflicto_fuerte" if fuerte else "conflicto_debil"
            filas.append(dict(arbol=na, otro=nb, clado=_clado_txt(sp, L), soporte=sop,
                              estado=estado, soporte_rival_max=rmax))
    return pd.DataFrame(filas)


def _clado_txt(S, L, maximo=12):
    lado = S if len(S) <= len(L) - len(S) else (L - S)
    lado = sorted(lado)
    txt = ",".join(lado[:maximo])
    return txt + (f",...(+{len(lado) - maximo})" if len(lado) > maximo else "")


def es_monofiletico_no_enraizado(raiz, grupo, umbral=None):
    """Monofilia en sentido no enraizado: el grupo es un lado de alguna
    bipartición. Si no lo es, se reporta si la violación está respaldada por
    alguna bipartición incompatible con soporte >= umbral."""
    L = frozenset(nombres_hojas(raiz))
    g = frozenset(grupo) & L
    if len(g) < 2:
        return "unico_terminal", None
    if len(g) >= len(L) - 1:
        return "monofiletico", None
    sp = biparticiones(raiz)
    if canon(g, L) in sp:
        return "monofiletico", sp[canon(g, L)]
    incompat = [v for k, v in sp.items() if not compatibles(k, g, L)]
    vals = [v for v in incompat if v is not None]
    if umbral is not None and vals and max(vals) >= umbral:
        return "no_monofiletico_soporte_fuerte", max(vals)
    return "no_monofiletico_soporte_debil", (max(vals) if vals else None)

# -----------------------------------------------------------------------------
# 5. ETAPA 1 — Curaduría taxonómica y QC pre-filogenético
# -----------------------------------------------------------------------------
def _codigo_genetico_tabla5():
    """Código genético mitocondrial de invertebrados (NCBI tabla 5):
    difiere del estándar en AGA/AGG=Ser, ATA=Met, TGA=Trp."""
    bases = "TCAG"
    aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    tabla = {}
    k = 0
    for b1 in bases:
        for b2 in bases:
            for b3 in bases:
                tabla[b1 + b2 + b3] = aa[k]; k += 1
    tabla.update({"AGA": "S", "AGG": "S", "ATA": "M", "TGA": "W"})
    return tabla


TABLA5 = _codigo_genetico_tabla5()


def traducir(codones):
    return "".join(TABLA5.get(c, "X") for c in codones)


def evaluar_marco_coi(regs):
    """Filtro de NUMTs/errores en COI. (1) marco global del alineamiento que
    minimiza paros (tabla 5) usando codones por columna; (2) por secuencia:
    paros internos en ese marco, paros en el mejor marco de la secuencia sin
    huecos y huecos internos no múltiplos de 3 (indicio de cambio de marco)."""
    L = len(regs[0][1]) if regs else 0
    mejor_f, mejor_total = 0, None
    for f in range(3):
        tot = 0
        for _, s in regs:
            cod = [s[i:i + 3] for i in range(f, L - 2, 3)]
            cod = [c for c in cod if re.fullmatch("[ACGT]{3}", c)]
            tot += traducir(cod[:-1]).count("*")
        if mejor_total is None or tot < mejor_total:
            mejor_f, mejor_total = f, tot
    filas = []
    for n, s in regs:
        cod = [s[i:i + 3] for i in range(mejor_f, L - 2, 3)]
        cod_ok = [c for c in cod if re.fullmatch("[ACGT]{3}", c)]
        paros_col = traducir(cod_ok[:-1]).count("*")
        sg = s.replace("-", "")
        paros_marcos = []
        for f in range(3):
            cc = [sg[i:i + 3] for i in range(f, len(sg) - 2, 3)]
            cc = [c for c in cc if re.fullmatch("[ACGT]{3}", c)]
            paros_marcos.append(traducir(cc[:-1]).count("*"))
        interior = s.strip("-")
        huecos_no3 = [len(m.group(0)) for m in re.finditer(r"-+", interior)
                      if len(m.group(0)) % 3 != 0]
        if paros_col > 0 and min(paros_marcos) > 0:
            alerta = "PAROS_INTERNOS_en_todos_los_marcos: posible NUMT/pseudogen o error de secuenciacion"
        elif paros_col > 0:
            alerta = "PAROS_solo_en_marco_del_alineamiento: posible indel/cambio de marco o error de alineamiento"
        elif huecos_no3:
            alerta = "HUECOS_internos_no_multiplos_de_3: revisar marco de lectura"
        else:
            alerta = "OK"
        # posición 3 del codón: AT3 (sesgo composicional / saturación)
        p3 = [c[2] for c in cod_ok]
        at3 = (sum(1 for b in p3 if b in "AT") / len(p3) * 100) if p3 else float("nan")
        filas.append(dict(secuencia=n, marco_global=mejor_f + 1, paros_internos_marco_alineamiento=paros_col,
                          paros_marco1=paros_marcos[0], paros_marco2=paros_marcos[1],
                          paros_marco3=paros_marcos[2], huecos_internos_no_mult3=len(huecos_no3),
                          AT_tercera_posicion=round(at3, 2), alerta_codificante=alerta))
    return pd.DataFrame(filas), mejor_f


def composicion(regs, marcador):
    """Composición por secuencia, prueba chi² de homogeneidad composicional
    (análoga a la de IQ-TREE, gl=3) y RCFV del marcador."""
    filas = []
    for n, s in regs:
        cnt = collections.Counter(s)
        A, C, G, T = (cnt.get(b, 0) for b in "ACGT")
        acgt = A + C + G + T
        gaps = cnt.get("-", 0)
        amb = len(s) - acgt - gaps
        filas.append(dict(marcador=marcador, secuencia=n, longitud_alineada=len(s),
                          longitud_sin_huecos=len(s) - gaps, A=A, C=C, G=G, T=T,
                          pct_AT=100 * (A + T) / acgt if acgt else float("nan"),
                          pct_GC=100 * (G + C) / acgt if acgt else float("nan"),
                          pct_huecos=100 * gaps / len(s) if len(s) else float("nan"),
                          pct_ambiguos=100 * amb / len(s) if len(s) else float("nan")))
    df = pd.DataFrame(filas)
    if df.empty:
        return df, float("nan")
    tot = df[["A", "C", "G", "T"]].sum()
    pm = (tot / tot.sum()).values
    chi, pv = [], []
    for _, r in df.iterrows():
        obs = r[["A", "C", "G", "T"]].values.astype(float)
        nn = obs.sum()
        if nn == 0:
            chi.append(float("nan")); pv.append(float("nan")); continue
        esp = pm * nn
        x2 = float(((obs - esp) ** 2 / np.where(esp > 0, esp, 1)).sum())
        chi.append(x2)
        pv.append(float(_chi2.sf(x2, 3)) if HAVE_SCIPY else (0.01 if x2 > 7.815 else 0.5))
    df["chi2_composicion"] = np.round(chi, 3)
    df["p_chi2"] = pv
    df["composicion_heterogenea"] = df["p_chi2"] < 0.05
    frec = df[["A", "C", "G", "T"]].div(df[["A", "C", "G", "T"]].sum(axis=1).replace(0, np.nan), axis=0)
    rcfv = float((frec - frec.mean()).abs().sum().sum() / len(frec))
    return df, rcfv


def saturacion(regs, solo_tercera=False, marco=0, max_sec=250, semilla=1):
    """Transiciones y transversiones vs. distancia p (gráfico clásico de
    saturación). Heurística reportada: cociente Ts/Tv en el cuartil superior
    de distancia vs. el inferior (caída marcada = indicio de saturación)."""
    if len(regs) < 3:
        return None
    rng = random.Random(semilla)
    sel = regs if len(regs) <= max_sec else rng.sample(regs, max_sec)
    cod = {"A": 0, "C": 1, "G": 2, "T": 3}
    M = np.array([[cod.get(c, -1) for c in s] for _, s in sel], dtype=np.int8)
    if solo_tercera:
        M = M[:, marco + 2::3]
    puri = (M == 0) | (M == 2)
    filas = []
    for i in range(len(M) - 1):
        a, b = M[i], M[i + 1:]
        val = (a >= 0) & (b >= 0)
        dif = val & (a != b)
        ts = dif & (puri[i] == puri[i + 1:])
        tv = dif & (puri[i] != puri[i + 1:])
        nv = val.sum(axis=1)
        ok = nv > 50
        p = np.where(ok, dif.sum(axis=1) / np.maximum(nv, 1), np.nan)
        filas.append(np.stack([p, np.where(ok, ts.sum(axis=1) / np.maximum(nv, 1), np.nan),
                               np.where(ok, tv.sum(axis=1) / np.maximum(nv, 1), np.nan)], axis=1))
    X = np.vstack(filas)
    X = X[~np.isnan(X).any(axis=1)]
    if len(X) < 10:
        return None
    q1, q3 = np.quantile(X[:, 0], [0.25, 0.75])
    def tstv(m):
        sub = X[m]
        return sub[:, 1].sum() / max(sub[:, 2].sum(), 1e-9)
    r_bajo, r_alto = tstv(X[:, 0] <= q1), tstv(X[:, 0] >= q3)
    return {"datos": X, "tstv_cuartil_bajo": r_bajo, "tstv_cuartil_alto": r_alto,
            "indicio_saturacion": bool(r_alto < 0.6 * r_bajo and X[:, 0].max() > 0.10),
            "p_max": float(X[:, 0].max())}


def emparejar_fasta_arbol(nombres_fasta, hojas_arbol):
    """Empareja hojas del árbol con encabezados FASTA: (1) etiqueta saneada
    completa, (2) primer token, (3) accesión GenBank, (4) prefijo único.
    Devuelve dict hoja->encabezado y lista de métodos usados."""
    claves = collections.defaultdict(set)
    for h in nombres_fasta:
        s = sanear(h)
        claves[("full", s)].add(h)
        claves[("tok", sanear(h.split()[0]))].add(h)
        m = RE_ACCESION.search(h)
        if m:
            claves[("acc", m.group(1))].add(h)
    usados, mapa, metodo = set(), {}, {}
    for hoja in hojas_arbol:
        cands = None
        for tipo, clave in (("full", hoja), ("tok", hoja)):
            c = claves.get((tipo, clave), set()) - usados
            if len(c) == 1:
                cands, met = c, tipo; break
        if cands is None:
            m = RE_ACCESION.search(hoja)
            if m:
                c = claves.get(("acc", m.group(1)), set()) - usados
                if len(c) == 1:
                    cands, met = c, "accesion"
        if cands is None:
            c = {h for h in nombres_fasta if h not in usados and
                 (sanear(h).startswith(hoja) or hoja.startswith(sanear(h)))}
            if len(c) == 1:
                cands, met = c, "prefijo"
        if cands:
            h = cands.pop(); mapa[hoja] = h; metodo[hoja] = met; usados.add(h)
    return mapa, metodo


def cargar_mapa_usuario(ruta):
    """mapa_taxones.tsv opcional (columnas: etiqueta, y cualquiera de
    id_puente, genero, especie, linaje). id_puente permite declarar que dos
    etiquetas distintas (p. ej. vouchers/accesiones de genes diferentes)
    corresponden al MISMO terminal biológico."""
    if not os.path.isfile(ruta):
        return {}
    df = pd.read_csv(ruta, sep="\t", dtype=str).fillna("")
    if "etiqueta" not in df.columns:
        advertencia(f"{ruta} no tiene columna 'etiqueta'; se ignora")
        return {}
    d = {}
    for _, r in df.iterrows():
        d[sanear(r["etiqueta"])] = {k: r[k] for k in ("id_puente", "genero", "especie", "linaje")
                                     if k in df.columns and r[k] != ""}
    log(f"Mapa de taxones del usuario cargado: {len(d)} entradas")
    return d


def etapa1_curaduria(C):
    etapa("1. Curaduria taxonomica y QC pre-filogenetico")
    D = C["dirs"]["qc"]
    mapa_u = cargar_mapa_usuario(os.path.join(C["entrada"], "mapa_taxones.tsv"))
    trazas, comp_all, alertas, resumen = [], [], [], []
    C["arboles"], C["alineamientos"], C["taxon"], C["soporte_info"] = {}, {}, {}, {}
    C["saturacion"] = {}
    for m in C["marcadores"]:
        fa = os.path.join(C["entrada"], f"{m}.fa")
        if not os.path.isfile(fa):
            alt = [os.path.join(C["entrada"], f"{m}{e}") for e in (".fasta", ".fas", ".fna", ".aln")]
            alt = [a for a in alt if os.path.isfile(a)]
            if alt:
                fa = alt[0]; autocorreccion(f"{m}: se usa {os.path.basename(fa)} en lugar de {m}.fa")
        nw = os.path.join(C["entrada"], f"{m}.nwk")
        if not os.path.isfile(nw):
            alt = [os.path.join(C["entrada"], f"{m}{e}") for e in (".tre", ".tree", ".newick", ".treefile")]
            alt = [a for a in alt if os.path.isfile(a)]
            if alt:
                nw = alt[0]; autocorreccion(f"{m}: se usa {os.path.basename(nw)} en lugar de {m}.nwk")
        if not os.path.isfile(fa) or not os.path.isfile(nw):
            advertencia(f"Marcador {m}: faltan archivos ({fa} / {nw}); se excluye del análisis")
            continue
        # --- FASTA ---
        regs, info = leer_fasta(fa)
        if info["crlf"]:
            autocorreccion(f"{m}.fa: fines de línea CRLF convertidos a LF")
        if info["caracteres_no_iupac"]:
            autocorreccion(f"{m}.fa: {info['caracteres_no_iupac']} caracteres no IUPAC convertidos a N")
        longs = collections.Counter(len(s) for _, s in regs)
        alineado = len(longs) == 1
        if not alineado:
            advertencia(f"{m}.fa: longitudes desiguales {dict(longs.most_common(4))} -> no es un "
                        f"alineamiento; se rellenan huecos terminales SÓLO para métricas de composición "
                        f"(IQ-TREE se desactiva para este marcador)")
            mx = max(longs)
            regs = [[n, s + "-" * (mx - len(s))] for n, s in regs]
            autocorreccion(f"{m}.fa: relleno de huecos terminales hasta {mx} pb")
        # --- Árbol ---
        try:
            arbol, inf_t = leer_newick_archivo(nw)
        except Exception as e:
            advertencia(f"{m}.nwk ilegible ({e}); se excluye el marcador")
            continue
        for rp in inf_t["reparaciones"]:
            autocorreccion(f"{m}.nwk: {rp}")
        if inf_t["crlf"]:
            autocorreccion(f"{m}.nwk: CRLF convertido a LF")
        sinfo = soportes_escala(arbol)
        normalizar_soportes(arbol, sinfo)
        if C["umbral_soporte"] is not None:
            umbral = C["umbral_soporte"]
        elif not sinfo["tiene"]:
            umbral = None
        elif sinfo["compuesto"] or sinfo["escala"] == "proporcion":
            umbral = 95.0
        else:
            umbral = 70.0
        sinfo["umbral"] = umbral
        C["soporte_info"][m] = sinfo
        if sinfo["tiene"]:
            decision(f"{m}: soportes en escala {sinfo['escala']}"
                     f"{' (compuestos SH-aLRT/UFBoot: se usa el último valor)' if sinfo['compuesto'] else ''};"
                     f" umbral de 'soporte alto' = {umbral} (escala 0-100)")
        else:
            advertencia(f"{m}: el árbol no tiene soportes nodales; no se podrá distinguir conflicto "
                        f"fuerte de débil para este marcador")
        # saneamiento de hojas + id puente del usuario + duplicados
        vistos = collections.Counter()
        for h in hojas(arbol):
            orig = h.nombre
            s = sanear(orig)
            vistos[s] += 1
            if vistos[s] > 1:
                s2 = f"{s}__dup{vistos[s]}"
                autocorreccion(f"{m}.nwk: etiqueta duplicada '{s}' renombrada a '{s2}'")
                s = s2
            h.crudo = orig
            h.nombre = s
        mapa_fa, metodo = emparejar_fasta_arbol([n for n, _ in regs], nombres_hojas(arbol))
        n_met = collections.Counter(metodo.values())
        if any(k != "full" for k in n_met):
            autocorreccion(f"{m}: emparejamiento FASTA-árbol por {dict(n_met)}")
        solo_arbol = [h for h in nombres_hojas(arbol) if h not in mapa_fa]
        solo_fasta = sorted(set(n for n, _ in regs) - set(mapa_fa.values()))
        if solo_arbol:
            advertencia(f"{m}: {len(solo_arbol)} hojas del árbol sin secuencia en FASTA "
                        f"(p. ej. {', '.join(solo_arbol[:4])})")
        if solo_fasta:
            advertencia(f"{m}: {len(solo_fasta)} secuencias FASTA no presentes en el árbol "
                        f"(se conservan en QC; no participan en topologías)")
        # identificador canónico del terminal (posible id_puente del usuario)
        canon_de = {}
        for h in hojas(arbol):
            s = h.nombre
            mu = mapa_u.get(s) or mapa_u.get(sanear(h.crudo)) or {}
            if s in mapa_fa and not mu:
                mu = mapa_u.get(sanear(mapa_fa[s]), {})
            cid = sanear(mu["id_puente"]) if "id_puente" in mu else s
            canon_de[s] = cid
            h.nombre = cid
            g, e, acc = extraer_taxon(h.crudo)
            if g is None and s in mapa_fa:                 # respaldo: encabezado FASTA
                g, e, acc2 = extraer_taxon(mapa_fa[s]); acc = acc or acc2
            g = mu.get("genero", g) or f"GENERO_NA_{cid}"
            e = mu.get("especie", e)
            esp = f"{g}_{e}" if e else f"{g}_sp_{cid}"
            lin = mu.get("linaje") or LINAJES_SCOLOPENDROMORPHA.get(g, "linaje_no_asignado")
            C["taxon"].setdefault(cid, dict(genero=g, especie=esp, linaje=lin))
            trazas.append(dict(marcador=m, etiqueta_original_arbol=h.crudo, etiqueta_saneada=s,
                               id_terminal=cid, encabezado_fasta=mapa_fa.get(s, "NA"),
                               metodo_emparejamiento=metodo.get(s, "sin_secuencia"),
                               accesion=acc or "NA", genero=g, especie_puente=esp, linaje=lin))
        dups = [k for k, v in collections.Counter(nombres_hojas(arbol)).items() if v > 1]
        if dups:
            for h in hojas(arbol):
                if h.nombre in dups:
                    h.nombre = h.nombre + "__" + sanear(h.crudo)
            autocorreccion(f"{m}: id_puente repetido dentro del mismo árbol ({dups[:3]}); se "
                           f"desambiguan con la etiqueta original")
        # matriz limpia (ids canónicos) y árbol saneado
        inv = {v: k for k, v in mapa_fa.items()}
        regs_limpios, usados = [], set()
        for n, s in regs:
            if n in inv:
                nid = canon_de[inv[n]]
            else:
                nid = sanear(n.split()[0])
            while nid in usados:
                nid += "_x"
            usados.add(nid)
            regs_limpios.append([nid, s])
        ruta_fa = os.path.join(D, f"{m}_limpio.fa")
        escribir_fasta(regs_limpios, ruta_fa)
        ruta_nw = os.path.join(D, f"{m}_saneado.nwk")
        with open(ruta_nw, "w") as fh:
            fh.write(a_newick(arbol) + "\n")
        try:
            leer_newick_archivo(ruta_nw)
        except Exception as e:
            advertencia(f"Árbol saneado {ruta_nw} no se relee ({e})")
        C["arboles"][m] = arbol
        C["alineamientos"][m] = dict(regs=regs_limpios, alineado=alineado, ruta=ruta_fa)
        # composición
        dfc, rcfv = composicion(regs_limpios, m)
        dfc["en_arbol"] = dfc["secuencia"].isin(set(nombres_hojas(arbol)))
        comp_all.append(dfc)
        # COI: marco de lectura y NUMTs
        n_numt, at3 = 0, float("nan")
        if re.search(r"CO[X1I]|COI|COX1", m, re.I):
            dfm, f = evaluar_marco_coi(regs_limpios)
            escribir_tsv(dfm, os.path.join(D, f"{m}_marco_lectura_tabla5.tsv"), "COI marco")
            decision(f"{m}: traducción con código genético mitocondrial de invertebrados (tabla 5); "
                     f"marco global del alineamiento = {f + 1}")
            for _, r in dfm[dfm.alerta_codificante != "OK"].iterrows():
                alertas.append(dict(marcador=m, secuencia=r.secuencia, tipo="codificante",
                                    detalle=r.alerta_codificante))
            n_numt = int((dfm.alerta_codificante != "OK").sum())
            at3 = float(dfm.AT_tercera_posicion.mean())
            if n_numt:
                advertencia(f"{m}: {n_numt} secuencias con anomalías de marco/paros (candidatas a NUMT "
                            f"o error); se marcan pero NO se eliminan automáticamente (decisión del "
                            f"curador). Ver {m}_marco_lectura_tabla5.tsv")
            sat3 = saturacion(regs_limpios, solo_tercera=True, marco=f, semilla=C["semilla"])
            if sat3:
                C["saturacion"][f"{m}_3a_posicion"] = sat3
        sat = saturacion(regs_limpios, semilla=C["semilla"])
        if sat:
            C["saturacion"][m] = sat
        for _, r in dfc[dfc.composicion_heterogenea].iterrows():
            alertas.append(dict(marcador=m, secuencia=r.secuencia, tipo="composicion",
                                detalle=f"chi2={r.chi2_composicion} p={r.p_chi2:.3g} AT={r.pct_AT:.1f}%"))
        for _, r in dfc[dfc.pct_huecos > 50].iterrows():
            alertas.append(dict(marcador=m, secuencia=r.secuencia, tipo="datos_faltantes",
                                detalle=f"{r.pct_huecos:.1f}% huecos/missing"))
        resumen.append(dict(marcador=m, n_secuencias=len(regs_limpios), n_hojas_arbol=len(hojas(arbol)),
                            longitud_alineamiento=len(regs_limpios[0][1]) if regs_limpios else 0,
                            alineado=alineado,
                            pct_AT_media=round(dfc.pct_AT.mean(), 2), pct_AT_sd=round(dfc.pct_AT.std(), 2),
                            pct_GC_media=round(dfc.pct_GC.mean(), 2),
                            pct_huecos_media=round(dfc.pct_huecos.mean(), 2),
                            RCFV=round(rcfv, 4), n_composicion_heterogenea=int(dfc.composicion_heterogenea.sum()),
                            AT_3a_pos_COI=round(at3, 2) if not math.isnan(at3) else "NA",
                            n_alertas_codificantes=n_numt,
                            soportes=("si" if sinfo["tiene"] else "no"), umbral_soporte=umbral,
                            indicio_saturacion=(sat["indicio_saturacion"] if sat else "NA"),
                            hojas_sin_secuencia=len(solo_arbol), secuencias_sin_hoja=len(solo_fasta)))
        log(f"{m}: {len(regs_limpios)} secuencias, {len(hojas(arbol))} hojas, "
            f"AT={dfc.pct_AT.mean():.1f}%, huecos={dfc.pct_huecos.mean():.1f}%, RCFV={rcfv:.4f}")
    if len(C["arboles"]) < 2:
        raise SystemExit("Se requieren al menos 2 marcadores válidos para un análisis comparativo")
    C["qc_resumen"] = pd.DataFrame(resumen)
    C["composicion"] = pd.concat(comp_all, ignore_index=True)
    C["trazas"] = pd.DataFrame(trazas)
    C["alertas"] = pd.DataFrame(alertas, columns=["marcador", "secuencia", "tipo", "detalle"])
    escribir_tsv(C["qc_resumen"], os.path.join(D, "resumen_qc_por_marcador.tsv"), "QC")
    escribir_tsv(C["composicion"], os.path.join(D, "composicion_por_secuencia.tsv"), "composición")
    escribir_tsv(C["trazas"], os.path.join(D, "trazabilidad_etiquetas.tsv"), "trazas")
    escribir_tsv(C["alertas"], os.path.join(D, "alertas_NUMT_composicion_faltantes.tsv"), "alertas")
    # heterogeneidad composicional ENTRE marcadores (mito vs nuclear)
    q = C["qc_resumen"].set_index("marcador")
    if len(q) >= 2:
        rango = q.pct_AT_media.max() - q.pct_AT_media.min()
        txt = ", ".join(f"{k}={v:.1f}%" for k, v in q.pct_AT_media.items())
        if rango > 8:
            advertencia(f"Heterogeneidad composicional marcada entre marcadores (A+T: {txt}; rango "
                        f"{rango:.1f} pp). Refuerza la decisión de NO concatenar y de comparar señales "
                        f"por separado (riesgo de atracción composicional en análisis combinados).")
        else:
            log(f"Composición A+T entre marcadores: {txt}")
    for k, s in C["saturacion"].items():
        if s["indicio_saturacion"]:
            advertencia(f"{k}: indicio de saturación (Ts/Tv cae de {s['tstv_cuartil_bajo']:.2f} a "
                        f"{s['tstv_cuartil_alto']:.2f} en distancias altas; p máx={s['p_max']:.2f}). "
                        f"Señal profunda de este marcador debe interpretarse con cautela.")


# -----------------------------------------------------------------------------
# 6. ETAPA 2 — Solapamiento de taxones y poda controlada
# -----------------------------------------------------------------------------
def clave_de(C, terminal, nivel):
    if nivel == "terminal":
        return terminal
    t = C["taxon"].get(terminal) or C["taxon"].get(terminal.split("__")[0])
    if t is None:                       # la 'terminal' ya es una clave puente (p. ej. Genus_species)
        g = terminal.split("_")[0]
        t = dict(genero=g, especie=terminal,
                 linaje=LINAJES_SCOLOPENDROMORPHA.get(g, "linaje_no_asignado"))
    return t.get("especie" if nivel == "especie" else ("genero" if nivel == "genero" else "linaje"),
                 terminal)


def conjuntos(C, nivel):
    return {m: set(clave_de(C, h, nivel) for h in nombres_hojas(t)) for m, t in C["arboles"].items()}


def etapa2_solapamiento(C):
    etapa("2. Solapamiento de taxones y poda controlada")
    D = C["dirs"]["poda"]
    M = list(C["arboles"])
    C["solap"] = {}
    filas = []
    for nivel in ("terminal", "especie", "genero", "linaje"):
        S = conjuntos(C, nivel)
        union = set().union(*S.values())
        nucleo = set.intersection(*S.values())
        C["solap"][nivel] = {"sets": S, "union": union, "nucleo": nucleo, "pares": {}}
        filas.append(dict(nivel=nivel, subconjunto="union", marcadores="+".join(M), n=len(union)))
        filas.append(dict(nivel=nivel, subconjunto="nucleo_comun", marcadores="∩".join(M), n=len(nucleo)))
        for a, b in itertools.combinations(M, 2):
            inter = S[a] & S[b]
            C["solap"][nivel]["pares"][(a, b)] = inter
            jac = len(inter) / len(S[a] | S[b]) if (S[a] | S[b]) else float("nan")
            filas.append(dict(nivel=nivel, subconjunto=f"par", marcadores=f"{a}∩{b}", n=len(inter),
                              jaccard=round(jac, 3)))
        for m in M:
            exclusivos = S[m] - set().union(*(S[x] for x in M if x != m))
            filas.append(dict(nivel=nivel, subconjunto="exclusivos", marcadores=m, n=len(exclusivos)))
        with open(os.path.join(D, f"lista_{nivel}_union.txt"), "w") as fh:
            fh.write("\n".join(sorted(union)) + "\n")
        with open(os.path.join(D, f"lista_{nivel}_nucleo_comun.txt"), "w") as fh:
            fh.write("\n".join(sorted(nucleo)) + "\n" if nucleo else "# sin unidades compartidas a este nivel\n")
        for (a, b), inter in C["solap"][nivel]["pares"].items():
            with open(os.path.join(D, f"lista_{nivel}_{a}_{b}.txt"), "w") as fh:
                fh.write("\n".join(sorted(inter)) + "\n" if inter else "# sin unidades compartidas a este nivel\n")
    C["tabla_solap"] = pd.DataFrame(filas)
    escribir_tsv(C["tabla_solap"], os.path.join(D, "resumen_solapamiento.tsv"), "solapamiento")
    T = C["solap"]["terminal"]
    log(f"Unión de terminales = {len(T['union'])}; núcleo común = {len(T['nucleo'])}; "
        + "; ".join(f"{a}∩{b}={len(v)}" for (a, b), v in T["pares"].items()))
    # matrices de presencia/ausencia
    filas = []
    for t in sorted(T["union"]):
        f = dict(terminal=t, genero=clave_de(C, t, "genero"), especie_puente=clave_de(C, t, "especie"),
                 linaje=clave_de(C, t, "linaje"))
        for m in M:
            f[m] = int(t in T["sets"][m])
        f["n_marcadores"] = sum(f[m] for m in M)
        filas.append(f)
    C["pa_terminal"] = pd.DataFrame(filas)
    escribir_tsv(C["pa_terminal"], os.path.join(D, "presencia_ausencia_terminales.tsv"), "PA terminal")
    filas = []
    for g in sorted(C["solap"]["genero"]["union"]):
        f = dict(genero=g, linaje=LINAJES_SCOLOPENDROMORPHA.get(g, "linaje_no_asignado"))
        for m in M:
            f[m] = sum(1 for h in nombres_hojas(C["arboles"][m]) if clave_de(C, h, "genero") == g)
        f["n_marcadores"] = sum(1 for m in M if f[m] > 0)
        filas.append(f)
    C["pa_genero"] = pd.DataFrame(filas)
    escribir_tsv(C["pa_genero"], os.path.join(D, "presencia_ausencia_generos_conteos.tsv"), "PA género")
    # árboles podados exactos (nunca se tocan los originales)
    C["podados"] = {}
    subconj = {"nucleo_comun": (M, T["nucleo"])}
    for (a, b), inter in T["pares"].items():
        subconj[f"{a}_{b}"] = ([a, b], inter)
    for nombre, (ms, taxa) in subconj.items():
        if len(taxa) < 3:
            advertencia(f"Subconjunto {nombre}: sólo {len(taxa)} terminales exactos compartidos; "
                        f"no se generan árboles podados (topología no informativa)")
            continue
        for m in ms:
            t = podar(C["arboles"][m], taxa)
            ruta = os.path.join(D, f"podado_{nombre}__{m}.nwk")
            with open(ruta, "w") as fh:
                fh.write(a_newick(t) + "\n")
            t2, _ = leer_newick_archivo(ruta)              # validación de relectura
            if set(nombres_hojas(t2)) != set(taxa):
                advertencia(f"Validación fallida en {ruta}: hojas no coinciden; se reintenta")
                t = podar(copiar_arbol(C["arboles"][m]), taxa)
                with open(ruta, "w") as fh:
                    fh.write(a_newick(t) + "\n")
                autocorreccion(f"{ruta} regenerado")
            C["podados"][(nombre, m)] = t
    log(f"Árboles podados generados: {len(C['podados'])}")

# -----------------------------------------------------------------------------
# 7. ETAPA 3 — Congruencia topológica: conflicto real vs. falta de señal
# -----------------------------------------------------------------------------
def reducir_a_clave(C, arbol, nivel, rng, claves_validas=None):
    """Árbol a nivel especie/género: un terminal representativo al azar por
    clave (réplicas => la métrica no depende de la elección del representante)."""
    grupos = collections.defaultdict(list)
    for h in nombres_hojas(arbol):
        k = clave_de(C, h, nivel)
        if claves_validas is None or k in claves_validas:
            grupos[k].append(h)
    elegidos = {rng.choice(sorted(v)): k for k, v in grupos.items()}
    t = podar(arbol, elegidos.keys())
    for h in hojas(t):
        h.nombre = elegidos[h.nombre]
    return t, max((len(v) for v in grupos.values()), default=1)


def _splits_colapsados(t, umbral):
    s = biparticiones(t)
    if umbral is None:
        return set(s)
    return {k for k, v in s.items() if v is None or v >= umbral}


def comparar_par(C, a, b, ta, tb, nivel, nombre, replica=False):
    ua, ub = C["soporte_info"][a]["umbral"], C["soporte_info"][b]["umbral"]
    rf, nrf, na, nb = rf_normalizado(ta, tb)
    n = len(nombres_hojas(ta))
    # nRF "de conflicto soportado": sólo cuentan biparticiones con soporte alto
    # INCOMPATIBLES con alguna bipartición de soporte alto del otro árbol. A
    # diferencia del RF sobre árboles colapsados, no penaliza la falta de
    # resolución (un nodo colapsado no contradice nada).
    L = frozenset(nombres_hojas(ta))
    sa, sb = _splits_colapsados(ta, ua), _splits_colapsados(tb, ub)
    ca = sum(1 for x in sa if any(not compatibles(x, y, L) for y in sb))
    cb = sum(1 for y in sb if any(not compatibles(x, y, L) for x in sa))
    mx = 2 * (n - 3)
    nrf_col = (ca + cb) / mx if mx > 0 else float("nan")
    q = comparar_cuartetos(ta, tb, maximo=(20000 if replica else C["max_cuartetos"]), semilla=C["semilla"])
    fila = dict(par=f"{a}-{b}", subconjunto=nombre, nivel=nivel, n_taxones=n, RF=rf, nRF=round(nrf, 4),
                nRF_conflicto_soportado=round(nrf_col, 4), biparticiones_A=na, biparticiones_B=nb,
                cuartetos_concordantes=q["concordantes"], cuartetos_discordantes=q["discordantes"],
                cuartetos_no_resueltos=q["no_resueltos"],
                compatibilidad_cuartetos=round(q["compatibilidad_cuartetos"], 4),
                distancia_cuartetos_norm=round(q["distancia_cuartetos_norm"], 4),
                cuartetos_muestreados=q["muestreado"])
    return fila, q


def etapa3_congruencia(C):
    etapa("3. Diagnostico de congruencia topologica")
    D = C["dirs"]["cong"]
    M = list(C["arboles"])
    minimo = C["min_solap"]
    filas, conflictos, conf_taxon = [], [], collections.defaultdict(list)
    C["nivel_par"] = {}
    for a, b in itertools.combinations(M, 2):
        inter = C["solap"]["terminal"]["pares"][(a, b)]
        if len(inter) >= minimo:
            ta, tb = C["podados"][(f"{a}_{b}", a)], C["podados"][(f"{a}_{b}", b)]
            fila, q = comparar_par(C, a, b, ta, tb, "terminal", "par_exacto")
            fila.update(replicas=1, nRF_sd=0.0, compat_sd=0.0, metodo="poda exacta de terminales")
            filas.append(fila)
            C["nivel_par"][(a, b)] = "terminal"
            for tx, (frac, tot) in q["conflicto_por_taxon"].items():
                if tot:
                    conf_taxon[tx].append(frac)
            dfc = clasificar_conflictos(ta, tb, C["soporte_info"][a]["umbral"],
                                        C["soporte_info"][b]["umbral"], a, b)
            dfc.insert(0, "par", f"{a}-{b}")
            conflictos.append(dfc)
            nf = int((dfc.estado == "conflicto_fuerte").sum()) // 1
            log(f"{a}-{b} (n={len(inter)} terminales exactos): nRF={fila['nRF']:.3f}; "
                f"nRF de conflicto soportado={fila['nRF_conflicto_soportado']:.3f}; "
                f"compatibilidad de cuartetos={fila['compatibilidad_cuartetos']:.3f}; "
                f"biparticiones en conflicto fuerte={nf}")
            continue
        # ---- módulo alternativo: identificador puente (especie -> género -> linaje)
        advertencia(f"{a}-{b}: sólo {len(inter)} terminales exactos compartidos (<{minimo}); "
                    f"nRF/cuartetos serían vacíos (NaN). Se activa el módulo de congruencia por "
                    f"identificador puente.")
        hecho = False
        for nivel in ("especie", "genero", "linaje"):
            comunes = C["solap"][nivel]["pares"][(a, b)]
            if len(comunes) < minimo:
                continue
            fila_rep = comparar_replicas(C, a, b, nivel, comunes, "par_puente")
            filas.append(fila_rep)
            C["nivel_par"][(a, b)] = nivel
            autocorreccion(f"{a}-{b}: congruencia evaluada a nivel '{nivel}' (n={len(comunes)}, "
                           f"{fila_rep['replicas']} réplicas de representante) -> nRF medio="
                           f"{fila_rep['nRF']:.3f} ± {fila_rep['nRF_sd']:.3f}")
            hecho = True
            break
        if not hecho:
            advertencia(f"{a}-{b}: ni a nivel de linaje hay >= {minimo} unidades compartidas; sólo "
                        f"se reportan índices de Jaccard y monofilia")
            C["nivel_par"][(a, b)] = "ninguno"
    # núcleo común a los tres marcadores
    nuc = C["solap"]["terminal"]["nucleo"]
    C["nucleo_valido"] = len(nuc) >= minimo and len(M) >= 3
    if C["nucleo_valido"]:
        for a, b in itertools.combinations(M, 2):
            fila, _ = comparar_par(C, a, b, C["podados"][("nucleo_comun", a)],
                                   C["podados"][("nucleo_comun", b)], "terminal", "nucleo_comun")
            fila.update(replicas=1, nRF_sd=0.0, compat_sd=0.0, metodo="poda exacta al núcleo común")
            filas.append(fila)
        log(f"Núcleo común ({len(nuc)} terminales) comparado entre los {len(M)} marcadores")
    elif len(M) >= 3:
        advertencia(f"Núcleo común exacto = {len(nuc)} (<{minimo}); se evalúa a nivel puente")
        for nivel in ("especie", "genero", "linaje"):
            comunes = C["solap"][nivel]["nucleo"]
            if len(comunes) >= minimo:
                for a, b in itertools.combinations(M, 2):
                    filas.append(comparar_replicas(C, a, b, nivel, comunes, "nucleo_comun_puente"))
                autocorreccion(f"Núcleo común evaluado a nivel '{nivel}' (n={len(comunes)})")
                break
    C["tabla_cong"] = pd.DataFrame(filas)
    escribir_tsv(C["tabla_cong"], os.path.join(D, "congruencia_nRF_cuartetos.tsv"), "congruencia")
    if conflictos:
        C["conflictos"] = pd.concat(conflictos, ignore_index=True)
        escribir_tsv(C["conflictos"], os.path.join(D, "biparticiones_conflicto_vs_no_resueltas.tsv"),
                     "conflictos")
    else:
        C["conflictos"] = pd.DataFrame()
    C["conf_taxon"] = {k: float(np.nanmean(v)) for k, v in conf_taxon.items()}
    if not C["conf_taxon"] and C.get("conf_puente"):
        # sin pares exactos: la inestabilidad se estima por unidad puente (especie/género)
        C["conf_taxon"] = {k: float(np.nanmean(v)) for k, v in C["conf_puente"].items()}
        decision("Inestabilidad estimada por unidad puente (fracción media de cuartetos discordantes "
                 "a través de las réplicas de representante)")
    # ---- congruencia a nivel de género/linaje (siempre: contexto taxonómico)
    filas = []
    for nivel in ("genero", "linaje"):
        S = C["solap"][nivel]["sets"]
        for a, b in itertools.combinations(M, 2):
            u = S[a] | S[b]
            filas.append(dict(nivel=nivel, par=f"{a}-{b}", n_A=len(S[a]), n_B=len(S[b]),
                              compartidos=len(S[a] & S[b]),
                              jaccard=round(len(S[a] & S[b]) / len(u), 4) if u else float("nan")))
    C["jaccard"] = pd.DataFrame(filas)
    escribir_tsv(C["jaccard"], os.path.join(D, "congruencia_linajes_jaccard.tsv"), "jaccard")
    filas = []
    for nivel in ("genero", "linaje"):
        grupos_tot = sorted(C["solap"][nivel]["union"])
        for g in grupos_tot:
            f = dict(nivel=nivel, grupo=g)
            for m in M:
                t = C["arboles"][m]
                miembros = [h for h in nombres_hojas(t) if clave_de(C, h, nivel) == g]
                if not miembros:
                    f[m] = "ausente"; f[m + "_soporte"] = None; continue
                est, sop = es_monofiletico_no_enraizado(t, miembros, C["soporte_info"][m]["umbral"])
                f[m] = est; f[m + "_soporte"] = sop
            ests = [f[m] for m in M if f[m] not in ("ausente", "unico_terminal")]
            if len(ests) >= 2:
                mono = ["monofiletico" == e for e in ests]
                fuerte = any(e == "no_monofiletico_soporte_fuerte" for e in ests)
                f["consistencia_entre_marcadores"] = ("consistente_monofiletico" if all(mono) else
                                                      ("conflicto_fuerte" if (any(mono) and fuerte) else
                                                       ("inconsistente" if any(mono) else
                                                        "consistente_no_monofiletico")))
            else:
                f["consistencia_entre_marcadores"] = "no_evaluable"
            filas.append(f)
    C["monofilia"] = pd.DataFrame(filas)
    escribir_tsv(C["monofilia"], os.path.join(D, "monofilia_aparente_generos_linajes.tsv"), "monofilia")
    nm = C["monofilia"][C["monofilia"].nivel == "genero"]
    log("Monofilia aparente de géneros (no enraizada): " +
        ", ".join(f"{k}={v}" for k, v in nm.consistencia_entre_marcadores.value_counts().items()))
    # ---- verificaciones/pruebas externas opcionales
    verificar_rf_con_R(C)
    pruebas_topologia_iqtree(C)


def comparar_replicas(C, a, b, nivel, comunes, nombre):
    rng = random.Random(C["semilla"])
    nrfs, comps, filas = [], [], None
    R = C["replicas_puente"]
    for r in range(R):
        ta, ka = reducir_a_clave(C, C["arboles"][a], nivel, rng, comunes)
        tb, kb = reducir_a_clave(C, C["arboles"][b], nivel, rng, comunes)
        fila, q = comparar_par(C, a, b, ta, tb, nivel, nombre, replica=True)
        nrfs.append(fila["nRF"]); comps.append(fila["compatibilidad_cuartetos"])
        for tx, (frac, tot) in q["conflicto_por_taxon"].items():
            if tot:
                C.setdefault("conf_puente", collections.defaultdict(list))[tx].append(frac)
        filas = filas or fila
        if ka == 1 and kb == 1:              # sin redundancia: una réplica basta
            break
    f = dict(filas)
    f.update(nRF=round(float(np.nanmean(nrfs)), 4), nRF_sd=round(float(np.nanstd(nrfs)), 4),
             compatibilidad_cuartetos=round(float(np.nanmean(comps)), 4),
             compat_sd=round(float(np.nanstd(comps)), 4), replicas=len(nrfs),
             metodo=f"identificador puente '{nivel}' con representante aleatorio por réplica")
    return f


# -----------------------------------------------------------------------------
# 8. Herramientas externas opcionales (con respaldo silencioso a Python)
# -----------------------------------------------------------------------------
def r_disponible():
    if not shutil.which("Rscript"):
        return False
    try:
        r = subprocess.run(["Rscript", "-e", "suppressPackageStartupMessages(library(phangorn));cat('OK')"],
                           capture_output=True, text=True, timeout=120)
        return "OK" in r.stdout
    except Exception:
        return False


def verificar_rf_con_R(C):
    """Verificación cruzada de RF (implementación Python vs phangorn::RF.dist)."""
    if not C["usar_R"]:
        log("R/phangorn no disponible: RF sólo con la implementación Python (validada internamente)")
        return
    pares = [(k[0], k[1]) for k in C["podados"] if k[0] != "nucleo_comun"]
    nombres = sorted(set(p[0] for p in pares))
    if not nombres:
        return
    tmp = os.path.join(C["dirs"]["bitacora"], "verificacion_rf")
    os.makedirs(tmp, exist_ok=True)
    lineas = []
    for nm in nombres:
        a, b = nm.split("_", 1)[0], nm.split("_", 1)[1]
        if (nm, a) not in C["podados"]:
            continue
        pa, pb = os.path.join(tmp, f"{nm}_A.nwk"), os.path.join(tmp, f"{nm}_B.nwk")
        with open(pa, "w") as fh:
            fh.write(a_newick(C["podados"][(nm, a)], longitudes=False, soportes=False) + "\n")
        with open(pb, "w") as fh:
            fh.write(a_newick(C["podados"][(nm, b)], longitudes=False, soportes=False) + "\n")
        lineas.append(f'a<-read.tree("{pa}");b<-read.tree("{pb}");'
                      f'cat("{nm}",RF.dist(unroot(a),unroot(b)),"\\n")')
    rs = os.path.join(tmp, "rf.R")
    with open(rs, "w") as fh:
        fh.write("suppressPackageStartupMessages(library(phangorn))\n" + "\n".join(lineas) + "\n")
    try:
        out = subprocess.run(["Rscript", rs], capture_output=True, text=True, timeout=300).stdout
    except Exception as e:
        advertencia(f"Verificación RF con R falló ({e}); se mantiene la implementación Python")
        return
    for ln in out.strip().splitlines():
        p = ln.split()
        if len(p) != 2:
            continue
        nm, rf_r = p[0], int(float(p[1]))
        a, b = nm.split("_", 1)
        rf_py = rf_normalizado(C["podados"][(nm, a)], C["podados"][(nm, b)])[0]
        if rf_py == rf_r:
            log(f"Verificación cruzada RF {nm}: Python={rf_py} = phangorn={rf_r} ✓")
        else:
            advertencia(f"Discrepancia RF {nm}: Python={rf_py} vs phangorn={rf_r} (posibles "
                        f"politomías/raíz); se reportan ambos")
            C.setdefault("rf_discrepancias", []).append((nm, rf_py, rf_r))


def binario_iqtree():
    for b in ("iqtree3", "iqtree2", "iqtree"):
        if shutil.which(b):
            return b
    return None


def pruebas_topologia_iqtree(C):
    """Pruebas AU/SH/KH (IQ-TREE) sobre el núcleo común: ¿rechaza la matriz de
    cada marcador las topologías propuestas por los otros marcadores? Distingue
    conflicto significativo de diferencias no respaldadas por los datos."""
    C["iqtree"] = pd.DataFrame()
    if C["iqtree_modo"] == "no":
        log("Pruebas IQ-TREE desactivadas por el usuario"); return
    exe = binario_iqtree()
    if exe is None:
        log("IQ-TREE no disponible: se omiten pruebas AU/SH (opcionales)"); return
    if not C["nucleo_valido"]:
        advertencia("Núcleo común exacto insuficiente: se omiten pruebas AU/SH"); return
    nuc = sorted(C["solap"]["terminal"]["nucleo"])
    tmp = os.path.join(C["dirs"]["cong"], "iqtree_pruebas_topologia")
    os.makedirs(tmp, exist_ok=True)
    cand = os.path.join(tmp, "topologias_candidatas_nucleo.nwk")
    M = list(C["arboles"])
    with open(cand, "w") as fh:
        for m in M:
            fh.write(a_newick(C["podados"][("nucleo_comun", m)], longitudes=False, soportes=False) + "\n")
    filas = []
    for m in M:
        al = C["alineamientos"][m]
        if not al["alineado"]:
            continue
        regs = [r for r in al["regs"] if r[0] in set(nuc)]
        if len(regs) < len(nuc):
            advertencia(f"IQ-TREE {m}: faltan secuencias del núcleo en el FASTA; se omite"); continue
        fa = os.path.join(tmp, f"{m}_nucleo.fa")
        escribir_fasta(regs, fa)
        te = os.path.join(tmp, f"{m}_arbol_propio.nwk")
        with open(te, "w") as fh:
            fh.write(a_newick(C["podados"][("nucleo_comun", m)], longitudes=False, soportes=False) + "\n")
        pre = os.path.join(tmp, f"AU_{m}")
        cmd = [exe, "-s", fa, "-m", "MFP", "-te", te, "-z", cand, "-n", "0", "-zb", "10000", "-au",
               "-pre", pre, "-redo", "-quiet"]
        cmd += ["-T", str(C["hilos"])] if exe != "iqtree" else ["-nt", str(C["hilos"])]
        log("Ejecutando: " + " ".join(cmd))
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
        except Exception as e:
            advertencia(f"IQ-TREE {m} falló ({e})"); continue
        rep = pre + ".iqtree"
        if not validar_archivo(rep, 10, f"IQ-TREE {m}"):
            # autocorrección: reintento con modelo fijo (ModelFinder puede fallar con pocas secuencias)
            cmd[cmd.index("MFP")] = "GTR+F+G4"
            autocorreccion(f"IQ-TREE {m}: reintento con modelo fijo GTR+F+G4")
            subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
            if not validar_archivo(rep, 10, f"IQ-TREE {m} (reintento)"):
                continue
        txt = open(rep).read()
        mod = re.search(r"Best-fit model.*?:\s*(\S+)", txt) or re.search(r"Model of substitution:\s*(\S+)", txt)
        bloque = txt.split("USER TREES")[-1] if "USER TREES" in txt else ""
        for ln in bloque.splitlines():
            p = ln.split()
            if len(p) >= 8 and p[0].isdigit():
                i = int(p[0]) - 1
                vals = [x for x in p[1:] if x not in ("+", "-")]
                def fl(x):
                    try:
                        return float(x)
                    except ValueError:
                        return float("nan")
                filas.append(dict(matriz=m, topologia_de=M[i] if i < len(M) else p[0],
                                  modelo=mod.group(1) if mod else "NA", logL=fl(vals[0]),
                                  deltaL=fl(vals[1]), p_KH=fl(vals[3]) if len(vals) > 3 else float("nan"),
                                  p_SH=fl(vals[4]) if len(vals) > 4 else float("nan"),
                                  p_AU=fl(vals[6]) if len(vals) > 6 else float("nan"),
                                  rechazada_AU_0_05=(fl(vals[6]) < 0.05) if len(vals) > 6 else None))
    C["iqtree"] = pd.DataFrame(filas)
    if not C["iqtree"].empty:
        escribir_tsv(C["iqtree"], os.path.join(C["dirs"]["cong"], "pruebas_topologia_AU_SH_nucleo.tsv"),
                     "AU")
        rech = C["iqtree"][(C["iqtree"].rechazada_AU_0_05 == True) &
                           (C["iqtree"].matriz != C["iqtree"].topologia_de)]
        for _, r in rech.iterrows():
            advertencia(f"Prueba AU: la matriz {r.matriz} rechaza la topología de {r.topologia_de} "
                        f"(p-AU={r.p_AU:.4f}) -> conflicto significativo, no sólo falta de señal")
        if rech.empty:
            log("Prueba AU: ninguna matriz rechaza las topologías de los otros marcadores en el núcleo "
                "(diferencias compatibles con error de muestreo / falta de señal)")

# -----------------------------------------------------------------------------
# 9. ETAPA 4 — Hipótesis integradora (superárbol) con trazabilidad nodal
# -----------------------------------------------------------------------------
def elegir_nivel_superarbol(C):
    """El superárbol necesita que los árboles génicos se 'encadenen' por taxones
    compartidos: se elige el nivel más fino en el que el grafo de solapamiento
    entre marcadores (aristas = >= min_solap unidades compartidas) es conexo."""
    M = list(C["arboles"])
    for nivel in ("terminal", "especie", "genero", "linaje"):
        P = C["solap"][nivel]["pares"]
        ady = {m: set() for m in M}
        for (a, b), inter in P.items():
            if len(inter) >= C["min_solap"]:
                ady[a].add(b); ady[b].add(a)
        visit, pila = set(), [M[0]]
        while pila:
            u = pila.pop()
            if u not in visit:
                visit.add(u); pila.extend(ady[u])
        if len(visit) == len(M):
            return nivel
    return None


def particiones_por_clave(C, nivel, marcadores, excluir=frozenset()):
    """Codifica cada bipartición de cada árbol génico al nivel de clave elegido.
    Una clave con terminales a ambos lados (no monofilética en ese árbol) queda
    como '?' para ese carácter: no se fuerza su posición (codificación MRP
    conservadora para identificadores puente)."""
    out = {}
    for m in marcadores:
        t = C["arboles"][m]
        if excluir:
            t = podar(t, [h for h in nombres_hojas(t) if clave_de(C, h, nivel) not in excluir])
        L = frozenset(nombres_hojas(t))
        km = {h: clave_de(C, h, nivel) for h in L}
        vistos = {}
        for S, sop in biparticiones(t).items():
            kA = {km[h] for h in S}; kB = {km[h] for h in L - S}
            mix = kA & kB
            A, B = frozenset(kA - mix), frozenset(kB - mix)
            if len(A) < 2 or len(B) < 2:
                continue
            key = frozenset([A, B])
            if key not in vistos or (sop or -1) > (vistos[key][2] or -1):
                vistos[key] = (A, B, sop)
        out[m] = list(vistos.values())
    return out


def matriz_mrp(C, nivel, marcadores, excluir=frozenset()):
    parts = particiones_por_clave(C, nivel, marcadores, excluir)
    taxa = sorted(set().union(*(set(clave_de(C, h, nivel) for h in nombres_hojas(C["arboles"][m]))
                                for m in marcadores)) - set(excluir))
    cols, meta = [], []
    for m in marcadores:
        u = C["soporte_info"][m]["umbral"]
        for A, B, sop in parts[m]:
            if sop is not None and sop < C["mrp_soporte_min"]:
                continue                                  # biparticiones muy débiles: no se codifican
            w = 2 if (sop is not None and u is not None and sop >= u) else 1
            col = ["1" if t in A else ("0" if t in B else "?") for t in taxa]
            for _ in range(w if C["mrp_ponderado"] else 1):
                cols.append(col)
            meta.append(dict(marcador=m, soporte=sop, peso=w, n_unos=len(A), n_ceros=len(B)))
    return taxa, cols, meta, parts


def nj(Dm, nombres):
    """Neighbor-Joining (Saitou & Nei 1987) en numpy; devuelve árbol no enraizado."""
    D = np.array(Dm, dtype=float)
    nodos = []
    for nm in nombres:
        h = Nodo(); h.nombre = nm; nodos.append(h)
    while len(nodos) > 3:
        n = len(nodos)
        r = D.sum(axis=1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        i, j = np.unravel_index(np.argmin(Q), Q.shape)
        if i > j:
            i, j = j, i
        u = Nodo(); u.hijos = [nodos[i], nodos[j]]
        nodos[i].padre = u; nodos[j].padre = u
        du = 0.5 * (D[i] + D[j] - D[i, j])
        D = np.delete(np.delete(D, [i, j], 0), [i, j], 1)
        du = np.delete(du, [i, j])
        D = np.vstack([np.hstack([D, du[:, None]]), np.append(du, 0.0)[None, :]])
        nodos = [x for k, x in enumerate(nodos) if k not in (i, j)] + [u]
    raiz = Nodo(); raiz.hijos = nodos
    for x in nodos:
        x.padre = raiz
    return raiz


def superarbol_promedio(C, nivel, marcadores, excluir=frozenset(), silencioso=False):
    """Respaldo Python: superárbol por CONSENSO PROMEDIO (Lapointe & Cucumel
    1997): promedio de distancias topológicas normalizadas entre pares de
    unidades presentes en cada árbol; pares nunca co-muestreados se imputan
    por el camino más corto (Floyd-Warshall, preserva la métrica) y se
    reconstruye con NJ."""
    taxa = sorted(set().union(*(set(clave_de(C, h, nivel) for h in nombres_hojas(C["arboles"][m]))
                                for m in marcadores)) - set(excluir))
    ix = {t: i for i, t in enumerate(taxa)}
    n = len(taxa)
    acc = np.zeros((n, n)); cnt = np.zeros((n, n))
    for m in marcadores:
        t = C["arboles"][m]
        hs = [h for h in nombres_hojas(t) if clave_de(C, h, nivel) not in excluir]
        if len(hs) < 4:
            continue
        D = distancias_topologicas(t, hs).astype(float)
        D /= max(D.max(), 1)
        K = np.array([ix[clave_de(C, h, nivel)] for h in hs])
        s = np.zeros((n, n)); c = np.zeros((n, n))
        np.add.at(s, (K[:, None], K[None, :]), D)
        np.add.at(c, (K[:, None], K[None, :]), 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            mm = np.where(c > 0, s / np.maximum(c, 1), 0)
        pres = c > 0
        acc += np.where(pres, mm, 0); cnt += pres
    with np.errstate(invalid="ignore", divide="ignore"):
        A = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.inf)
    np.fill_diagonal(A, 0)
    faltan = int(np.isinf(A).sum() // 2)
    if faltan:
        for k in range(n):                                 # Floyd-Warshall
            A = np.minimum(A, A[:, k:k + 1] + A[k:k + 1, :])
        if np.isinf(A).any():
            A[np.isinf(A)] = np.nanmax(A[~np.isinf(A)]) * 1.5
        (log if silencioso else autocorreccion)(f"Consenso promedio: {faltan} pares de unidades sin co-muestreo imputados por "
                       f"camino más corto")
    return nj(A, taxa), taxa


def ejecutar_mrp_R(C, taxa, cols, prefijo, nboot):
    """MRP (Baum 1992; Ragan 1992) resuelto por parsimonia con phangorn::pratchet.
    Devuelve (lista de árboles más parsimoniosos, consenso estricto, réplicas bootstrap)."""
    mat = prefijo + "_matriz_MRP.tsv"
    with open(mat, "w") as fh:
        fh.write("taxon\t" + "\t".join(f"c{i + 1}" for i in range(len(cols))) + "\n")
        for i, t in enumerate(taxa):
            fh.write(t + "\t" + "\t".join(c[i] for c in cols) + "\n")
    rs = os.path.join(C["dirs"]["bitacora"], "mrp_phangorn.R")
    with open(rs, "w") as fh:
        fh.write(R_MRP)
    cmd = ["Rscript", rs, mat, prefijo, str(nboot), str(C["semilla"])]
    log("Ejecutando: " + " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=14400)
    with open(prefijo + "_R.log", "w") as fh:
        fh.write(r.stdout + "\n" + r.stderr)
    if r.returncode != 0 or not validar_archivo(prefijo + "_estricto_MPTs.nwk", 5, "MRP R"):
        raise RuntimeError(f"Rscript terminó con código {r.returncode}: {r.stderr[-400:]}")
    mpts = []
    for ln in open(prefijo + "_MPTs.nwk"):
        if ln.strip():
            mpts.append(leer_newick_texto(ln.strip()))
    estricto = leer_newick_texto(open(prefijo + "_estricto_MPTs.nwk").read().strip())
    reps = []
    if nboot > 0 and os.path.isfile(prefijo + "_bootstrap_reps.nwk"):
        for ln in open(prefijo + "_bootstrap_reps.nwk"):
            if ln.strip():
                reps.append(leer_newick_texto(ln.strip()))
    m = re.search(r"PARSIMONIA\s+(\d+)\s+(\d+)", r.stdout)
    info = {"longitud": int(m.group(1)) if m else None, "n_MPTs": int(m.group(2)) if m else len(mpts)}
    return mpts, estricto, reps, info


R_MRP = r'''
# MRP por parsimonia (phangorn). Argumentos: matriz.tsv prefijo n_bootstrap semilla
suppressPackageStartupMessages(library(phangorn))
a <- commandArgs(TRUE); set.seed(as.integer(a[4])); nb <- as.integer(a[3])
d <- as.matrix(read.table(a[1], header=TRUE, sep="\t", row.names=1, colClasses="character",
                          check.names=FALSE, comment.char="", quote=""))
dat <- phyDat(d, type="USER", levels=c("0","1"), ambiguity="?")
st <- pratchet(dat, maxit=1000, minit=50, k=15, all=TRUE, trace=0)
if (inherits(st, "phylo")) st <- c(st)
ps <- sapply(st, function(t) parsimony(t, dat))
best <- st[ps == min(ps)]
best <- lapply(best, function(t){ t <- unroot(t); t$edge.length <- NULL; t$node.label <- NULL; t })
class(best) <- "multiPhylo"
best <- unique(best)
estr <- consensus(best, p=1)
mayo <- consensus(best, p=0.5)
write.tree(best, file=paste0(a[2], "_MPTs.nwk"))
write.tree(estr, file=paste0(a[2], "_estricto_MPTs.nwk"))
write.tree(mayo, file=paste0(a[2], "_mayoria_MPTs.nwk"))
cat("PARSIMONIA", min(ps), length(best), "\n")
if (nb > 0) {
  f <- function(x) { t <- pratchet(x, maxit=200, minit=10, k=5, trace=0, all=FALSE); t$edge.length <- NULL; t }
  bs <- bootstrap.phyDat(dat, f, bs=nb)
  write.tree(bs, file=paste0(a[2], "_bootstrap_reps.nwk"))
}
'''


def ejecutar_aster(C, nivel, marcadores, prefijo):
    """Opcional: ASTRAL (ASTER) con mapeo terminal->unidad (multi-individuo).
    Sólo como análisis de sensibilidad (con 3 árboles génicos su poder es bajo)."""
    exe = next((b for b in ("astral4", "astral", "astral-pro3", "astral-pro2") if shutil.which(b)), None)
    if exe is None:
        return None
    gen, mp = prefijo + "_arboles_genicos.nwk", prefijo + "_mapa.txt"
    with open(gen, "w") as fh, open(mp, "w") as fm:
        vistos = set()
        for m in marcadores:
            fh.write(a_newick(C["arboles"][m], longitudes=False, soportes=False) + "\n")
            for h in nombres_hojas(C["arboles"][m]):
                if h not in vistos:
                    fm.write(f"{h}\t{clave_de(C, h, nivel)}\n"); vistos.add(h)
    out = prefijo + "_astral.nwk"
    try:
        subprocess.run([exe, "-i", gen, "-a", mp, "-o", out], capture_output=True, text=True, timeout=3600)
        if validar_archivo(out, 5, "ASTRAL"):
            return leer_newick_texto(open(out).read().strip().split(";")[0] + ";")
    except Exception as e:
        advertencia(f"ASTRAL/ASTER falló ({e})")
    return None


def construir_superarbol(C, nivel, marcadores, excluir=frozenset(), prefijo=None, nboot=0, silencioso=False):
    taxa, cols, meta, parts = matriz_mrp(C, nivel, marcadores, excluir)
    if C["usar_R"] and len(cols) >= 1:
        try:
            mpts, estricto, reps, info = ejecutar_mrp_R(C, taxa, cols, prefijo, nboot)
            return dict(arbol=estricto, metodo="MRP (parsimonia, phangorn::pratchet); consenso estricto "
                        "de los árboles más parsimoniosos", mpts=mpts, reps=reps, info=info,
                        taxa=taxa, meta=meta, parts=parts)
        except Exception as e:
            if not silencioso:
                advertencia(f"MRP en R falló ({str(e)[:200]})")
                autocorreccion("Se usa el respaldo Python: superárbol por consenso promedio + NJ")
    t, taxa2 = superarbol_promedio(C, nivel, marcadores, excluir, silencioso=silencioso)
    return dict(arbol=t, metodo="Consenso promedio de distancias topológicas + NJ (respaldo Python)",
                mpts=[], reps=[], info={}, taxa=taxa2, meta=meta, parts=parts)


def trazabilidad_nodal(C, arbol, nivel, parts, marcadores, reps=None):
    """Para cada clado del superárbol y cada marcador: A (apoya; A+ con soporte
    alto), C (conflicto; C+ con soporte alto), NR (compatible pero no resuelto
    = falta de señal), ND (el marcador no tiene datos informativos)."""
    L = frozenset(nombres_hojas(arbol))
    sets_m = {m: set(clave_de(C, h, nivel) for h in nombres_hojas(C["arboles"][m])) & L for m in marcadores}
    freq_bs = collections.Counter()
    if reps:
        for r in reps:
            for k in biparticiones(r, ):
                freq_bs[k] += 1
    d = conjuntos_bajo_nodo(arbol)
    filas, etiquetas, nodo_estado = [], {}, {}
    for nd in recorrer(arbol):
        if nd.padre is None or nd.es_hoja():
            continue
        S = d[id(nd)]
        if not (2 <= len(S) <= len(L) - 2):
            continue
        A, B = S, L - S
        fila = dict(clado=_clado_txt(S, L, 15), n_lado_menor=min(len(A), len(B)))
        etq = []
        nap = ncf = nnd = 0
        for m in marcadores:
            u = C["soporte_info"][m]["umbral"]
            Am, Bm = A & sets_m[m], B & sets_m[m]
            if len(Am) < 2 or len(Bm) < 2:
                est, sop = "ND", None
            else:
                est, sop, rival = "NR", None, None
                for (pA, pB, ps) in parts[m]:
                    U = pA | pB
                    a2, b2 = Am & U, Bm & U
                    if not a2 or not b2:
                        continue
                    if (pA == a2 and pB == b2) or (pA == b2 and pB == a2):
                        if est != "A" or (ps or -1) > (sop or -1):
                            est, sop = "A", ps
                    elif est != "A" and (pA & a2) and (pA & b2) and (pB & a2) and (pB & b2):
                        if rival is None or (ps or -1) > (rival or -1):
                            rival = ps
                if est != "A" and rival is not None:
                    est, sop = "C", rival
                    if u is not None and rival is not None and rival >= u:
                        est = "C+"
                elif est == "A" and u is not None and sop is not None and sop >= u:
                    est = "A+"
            fila[f"{m}_estado"] = est
            fila[f"{m}_soporte"] = None if sop is None else round(sop, 1)
            nap += est.startswith("A"); ncf += est.startswith("C"); nnd += est == "ND"
            etq.append(f"{m}:{est}{'' if sop is None else int(round(sop))}")
        fila.update(n_marcadores_apoyan=nap, n_marcadores_conflicto=ncf, n_marcadores_sin_datos=nnd)
        if reps:
            fila["bootstrap_MRP"] = round(100 * freq_bs[canon(S, L)] / len(reps), 1)
            etq.append(f"BS:{int(round(fila['bootstrap_MRP']))}")
        fila["categoria"] = ("respaldo_multimarcador" if nap >= 2 and ncf == 0 else
                             "respaldo_unimarcador" if nap == 1 and ncf == 0 else
                             "en_conflicto" if ncf > 0 and nap > 0 else
                             "solo_conflicto" if ncf > 0 else "sin_respaldo_directo")
        filas.append(fila)
        etiquetas[id(nd)] = "|".join(etq)
        nodo_estado[id(nd)] = {m: fila[f"{m}_estado"] for m in marcadores}
    return pd.DataFrame(filas), etiquetas, nodo_estado


def etapa4_superarbol(C):
    etapa("4. Reconstruccion integradora (superarbol / hipotesis integradora)")
    D = C["dirs"]["cong"]
    M = list(C["arboles"])
    nivel = elegir_nivel_superarbol(C)
    if nivel is None:
        advertencia("Los árboles génicos no se encadenan por unidades compartidas a ningún nivel; "
                    "no es posible una hipótesis integradora defendible")
        C["super"] = None
        return
    if nivel != "terminal":
        autocorreccion(f"Solapamiento exacto insuficiente para encadenar los árboles: el superárbol se "
                       f"construye al nivel '{nivel}' (identificador puente)")
    decision(f"Hipótesis integradora sobre la UNIÓN de unidades al nivel '{nivel}'. Se construye por "
             f"representación matricial (MRP{', ponderada por soporte' if C['mrp_ponderado'] else ''}) y "
             f"NO por consenso estricto/mayoría (inválido con conjuntos de hojas distintos).")
    pre = os.path.join(D, "hipotesis_integradora")
    sup = construir_superarbol(C, nivel, M, prefijo=pre, nboot=C["bootstrap_mrp"])
    arbol = sup["arbol"]
    # validación
    if len(nombres_hojas(arbol)) < 4:
        raise SystemExit("Superárbol inválido (<4 hojas)")
    taxa, cols, meta = sup["taxa"], None, sup["meta"]
    escribir_tsv(pd.DataFrame(meta), pre + "_caracteres_MRP_metadatos.tsv", "MRP meta")
    # matriz MRP siempre exportada (también si se usó el respaldo)
    t2, cols2, _, _ = matriz_mrp(C, nivel, M)
    with open(pre + "_matriz_MRP.phy", "w") as fh:
        fh.write(f"{len(t2)} {len(cols2)}\n")
        for i, t in enumerate(t2):
            fh.write(f"{t} {''.join(c[i] for c in cols2)}\n")
    # respaldo Python siempre calculado como análisis de sensibilidad
    alt, _ = superarbol_promedio(C, nivel, M, silencioso=True)
    with open(pre + "_consenso_promedio_NJ.nwk", "w") as fh:
        fh.write(a_newick(alt, longitudes=False) + "\n")
    comp_metodos = []
    if "MRP" in sup["metodo"]:
        rf, nrf, _, _ = rf_normalizado(arbol, alt)
        comp_metodos.append(("MRP_estricto vs consenso_promedio_NJ", rf, nrf))
    ast = ejecutar_aster(C, nivel, M, pre)
    if ast is not None and set(nombres_hojas(ast)) == set(nombres_hojas(arbol)):
        with open(pre + "_ASTRAL.nwk", "w") as fh:
            fh.write(a_newick(ast) + "\n")
        rf, nrf, _, _ = rf_normalizado(arbol, ast)
        comp_metodos.append(("hipotesis vs ASTRAL", rf, nrf))
    df, etq, est = trazabilidad_nodal(C, arbol, nivel, sup["parts"], M, sup["reps"])
    escribir_tsv(df, pre + "_trazabilidad_nodal.tsv", "trazabilidad")
    with open(pre + ".nwk", "w") as fh:
        fh.write(a_newick(arbol, longitudes=False) + "\n")
    with open(pre + "_anotado_trazabilidad.nwk", "w") as fh:
        fh.write(a_newick(arbol, longitudes=False, etiquetas_internas=etq) + "\n")
    for f in (pre + ".nwk", pre + "_anotado_trazabilidad.nwk"):
        try:
            leer_newick_archivo(f)
        except Exception as e:
            advertencia(f"Validación Newick fallida en {f}: {e}")
    n = len(nombres_hojas(arbol))
    res = len(biparticiones(arbol)) / max(n - 3, 1)
    C["super"] = dict(sup, nivel=nivel, traza=df, etiquetas=etq, estados=est, resolucion=res,
                      comp_metodos=comp_metodos, alternativo=alt, n=n)
    log(f"Hipótesis integradora: {n} unidades ({nivel}); método: {sup['metodo']}; resolución "
        f"{res:.2f} ({len(biparticiones(arbol))}/{n - 3} biparticiones posibles)")
    if sup.get("info", {}).get("n_MPTs"):
        log(f"MRP: longitud={sup['info']['longitud']}, árboles igualmente parsimoniosos="
            f"{sup['info']['n_MPTs']}")
    for nm, rf, nrf in comp_metodos:
        log(f"Sensibilidad al método de síntesis ({nm}): RF={rf}, nRF={nrf:.3f}")


# -----------------------------------------------------------------------------
# 10. ETAPA 5 — Sensibilidad y taxones inestables (rogue taxa)
# -----------------------------------------------------------------------------
def etapa5_inestables(C):
    etapa("5. Sensibilidad y deteccion de taxones inestables")
    D = C["dirs"]["cong"]
    M = list(C["arboles"])
    # (a) leave-one-out: cambio en nRF medio de los pares exactos al retirar cada terminal
    pares_ok = [(a, b) for (a, b), nv in C["nivel_par"].items() if nv == "terminal"]
    loo = collections.defaultdict(list)
    for a, b in pares_ok:
        ta, tb = C["podados"][(f"{a}_{b}", a)], C["podados"][(f"{a}_{b}", b)]
        base = rf_normalizado(ta, tb)[1]
        L = nombres_hojas(ta)
        if len(L) - 1 < C["min_solap"]:
            continue
        for x in L:
            k = [h for h in L if h != x]
            loo[x].append(base - rf_normalizado(podar(ta, k), podar(tb, k))[1])
    taxa = sorted(set(loo) | set(C["conf_taxon"]))
    filas = []
    for x in taxa:
        filas.append(dict(terminal=x, genero=clave_de(C, x, "genero"),
                          delta_nRF_al_retirar=float(np.mean(loo[x])) if loo.get(x) else float("nan"),
                          fraccion_cuartetos_discordantes=C["conf_taxon"].get(x, float("nan"))))
    df = pd.DataFrame(filas)
    if df.empty:
        advertencia("Sin pares con solapamiento exacto suficiente: el análisis de inestabilidad por "
                    "terminal no es posible; se evalúa sólo la estabilidad por remuestreo de marcadores")
    else:
        def z(v):
            v = v.astype(float)
            sd = np.nanstd(v)
            return (v - np.nanmean(v)) / sd if sd > 0 else v * 0
        df["z_delta"] = z(df.delta_nRF_al_retirar).fillna(0)
        df["z_cuartetos"] = z(df.fraccion_cuartetos_discordantes).fillna(0)
        # promedio de los componentes disponibles (sin pares exactos no hay ΔnRF)
        tiene_delta = df.delta_nRF_al_retirar.notna().any()
        df["indice_inestabilidad"] = (df.z_delta + df.z_cuartetos) / 2 if tiene_delta else df.z_cuartetos
        df = df.sort_values("indice_inestabilidad", ascending=False)
        corte = max(1.5, float(df.indice_inestabilidad.quantile(0.9)))
        df["candidato_rogue"] = (df.indice_inestabilidad >= corte) & \
                                ((df.delta_nRF_al_retirar > 0) | (df.fraccion_cuartetos_discordantes > 0.2))
        decision(f"Taxón 'rogue' candidato: índice combinado (z de ΔnRF al retirarlo y z de fracción "
                 f"de cuartetos discordantes) >= {corte:.2f} y efecto real (ΔnRF>0 o >20% cuartetos "
                 f"discordantes)")
    C["rogues"] = df
    # (b) jackknife de marcadores sobre la hipótesis integradora
    jk = []
    if C.get("super") and len(M) >= 3:
        nivel = C["super"]["nivel"]
        full = C["super"]["arbol"]
        for m in M:
            resto = [x for x in M if x != m]
            alt = construir_superarbol(C, nivel, resto, prefijo=os.path.join(
                C["dirs"]["bitacora"], f"jackknife_sin_{m}"), nboot=0, silencioso=True)
            comunes = set(nombres_hojas(alt["arbol"])) & set(nombres_hojas(full))
            if len(comunes) >= 4:
                rf, nrf, _, _ = rf_normalizado(podar(full, comunes), podar(alt["arbol"], comunes))
                jk.append(dict(marcador_omitido=m, n_unidades=len(comunes), RF=rf, nRF=round(nrf, 4),
                               metodo=alt["metodo"]))
                with open(os.path.join(D, f"sensibilidad_superarbol_sin_{m}.nwk"), "w") as fh:
                    fh.write(a_newick(alt["arbol"], longitudes=False) + "\n")
        for r in jk:
            log(f"Jackknife de marcador: sin {r['marcador_omitido']} -> nRF respecto a la hipótesis "
                f"completa = {r['nRF']:.3f} (n={r['n_unidades']})")
    C["jackknife"] = pd.DataFrame(jk)
    # (c) impacto de retirar los candidatos rogue sobre resolución y congruencia
    impacto = []
    if not df.empty and df.candidato_rogue.any() and C.get("super"):
        nivel = C["super"]["nivel"]
        rg = list(df[df.candidato_rogue].terminal)
        excl = frozenset(clave_de(C, x, nivel) for x in rg)
        alt = construir_superarbol(C, nivel, M, excluir=excl, prefijo=os.path.join(
            C["dirs"]["bitacora"], "sin_rogues"), nboot=0, silencioso=True)
        n2 = len(nombres_hojas(alt["arbol"]))
        res2 = len(biparticiones(alt["arbol"])) / max(n2 - 3, 1)
        cong_antes = np.mean([rf_normalizado(C["podados"][(f"{a}_{b}", a)],
                                             C["podados"][(f"{a}_{b}", b)])[1] for a, b in pares_ok]) \
            if pares_ok else float("nan")
        nrf2 = []
        for a, b in pares_ok:
            k = [h for h in nombres_hojas(C["podados"][(f"{a}_{b}", a)]) if h not in rg]
            if len(k) >= 4:
                nrf2.append(rf_normalizado(podar(C["podados"][(f"{a}_{b}", a)], k),
                                           podar(C["podados"][(f"{a}_{b}", b)], k))[1])
        impacto.append(dict(rogues_retirados=";".join(rg), resolucion_con=round(C["super"]["resolucion"], 3),
                            resolucion_sin=round(res2, 3), nRF_medio_pares_con=round(cong_antes, 4),
                            nRF_medio_pares_sin=round(float(np.mean(nrf2)), 4) if nrf2 else float("nan")))
        with open(os.path.join(D, "hipotesis_integradora_sin_rogues.nwk"), "w") as fh:
            fh.write(a_newick(alt["arbol"], longitudes=False) + "\n")
        log(f"Retirar {len(rg)} candidatos rogue: resolución del superárbol {C['super']['resolucion']:.2f} -> "
            f"{res2:.2f}; nRF medio entre pares {cong_antes:.3f} -> "
            f"{impacto[-1]['nRF_medio_pares_sin']}")
    C["impacto_rogues"] = pd.DataFrame(impacto)
    if not df.empty:
        escribir_tsv(df, os.path.join(D, "taxones_inestables_rogue.tsv"), "rogues")
    if jk:
        escribir_tsv(C["jackknife"], os.path.join(D, "sensibilidad_jackknife_marcadores.tsv"), "jackknife")
    if impacto:
        escribir_tsv(C["impacto_rogues"], os.path.join(D, "impacto_retiro_rogues.tsv"), "impacto")

# -----------------------------------------------------------------------------
# 11. Figuras: lienzo dinámico, **LAYOUT, detección automática de
#     superposición de texto y regeneración con lienzo ampliado (autocorrección).
# -----------------------------------------------------------------------------
PALETA_ESTADO = {"A+": "#1b7837", "A": "#a6dba0", "NR": "#d9d9d9", "ND": "#ffffff",
                 "C": "#fdb863", "C+": "#d7301f"}
NOMBRE_ESTADO = {"A+": "apoya (soporte alto)", "A": "apoya (soporte bajo/desconocido)",
                 "NR": "compatible, no resuelto (falta de señal)", "ND": "sin datos informativos",
                 "C": "conflicto (soporte bajo)", "C+": "conflicto (soporte alto)"}

# Compatibilidad con matplotlib antiguo (p. ej. 3.5 en Ubuntu 22.04 / 3.6 en 24.04):
# 'layout="constrained"' existe desde 3.6 y las leyendas 'outside' desde 3.7.
_MPL = tuple(int(x) for x in re.findall(r"\d+", matplotlib.__version__)[:2])
LAYOUT = {"layout": "constrained"} if _MPL >= (3, 6) else {"constrained_layout": True}
LEYENDA_FUERA = _MPL >= (3, 7)


def leyenda_abajo(fig, handles=None, labels=None, ncol=2, fontsize=8):
    """Leyenda centrada bajo los paneles, sin invadir ejes (constrained layout
    reserva el espacio en matplotlib >= 3.7; en versiones previas se ancla
    fuera del lienzo y se guarda con bbox_inches='tight')."""
    kw = dict(handles=handles, ncol=ncol, frameon=False, fontsize=fontsize)
    if labels is not None:
        kw["labels"] = labels
    if LEYENDA_FUERA:
        return fig.legend(loc="outside lower center", **kw)
    return fig.legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), **kw)

COLORES_MARCADOR = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#8c564b", "#e377c2"]


def _solapamientos_texto(fig, detalle=None):
    """Cuenta pares de textos (etiquetas, ticks, títulos, leyendas) cuyas cajas
    se solapan en píxeles, y textos que salen del lienzo."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    cajas, textos = [], []
    fb = fig.bbox
    fuera = 0
    # etiquetas de ticks que matplotlib NO dibuja (fuera de los límites o ejes
    # apagados) conservan posiciones obsoletas: se excluyen de la verificación
    excluir = set()
    ejes = list(fig.axes)
    for ax in list(ejes):
        ejes.extend(getattr(ax, "child_axes", []))
    for ax in ejes:
        for axis in (ax.xaxis, ax.yaxis):
            try:
                vivos = {id(tl) for tk in axis._update_ticks() for tl in (tk.label1, tk.label2)}
            except Exception:
                vivos = None
            todos = [tl for tk in (axis.majorTicks + axis.minorTicks) for tl in (tk.label1, tk.label2)]
            if vivos is None:
                vivos = {id(tl) for tl in todos}
            if not ax.axison:
                vivos = set()
            excluir |= {id(tl) for tl in todos if id(tl) not in vivos}
    # con matplotlib < 3.7 las leyendas de figura se anclan bajo el lienzo a
    # propósito (se guardan con bbox_inches='tight'): no cuentan como 'fuera'
    textos_leyenda = set()
    if not LEYENDA_FUERA:
        for lg in fig.legends:
            textos_leyenda |= {id(x) for x in lg.get_texts()}
    for t in fig.findobj(matplotlib.text.Text):
        if id(t) in excluir or not t.get_visible() or not t.get_text().strip():
            continue
        try:
            bb = t.get_window_extent(rend)
        except Exception:
            continue
        if bb.width <= 0 or bb.height <= 0:
            continue
        if id(t) not in textos_leyenda and (bb.x0 < fb.x0 - 2 or bb.x1 > fb.x1 + 2 or
                                            bb.y0 < fb.y0 - 2 or bb.y1 > fb.y1 + 2):
            fuera += 1
            if detalle is not None:
                detalle.append(f"fuera del lienzo: '{t.get_text()[:30]}'")
        cajas.append((bb.x0 + 1, bb.y0 + 1, bb.x1 - 1, bb.y1 - 1)); textos.append(t.get_text()[:30])
    if len(cajas) < 2:
        return fuera
    B = np.array(cajas)
    x0, y0, x1, y1 = B[:, 0], B[:, 1], B[:, 2], B[:, 3]
    ox = (x0[:, None] < x1[None, :]) & (x0[None, :] < x1[:, None])
    oy = (y0[:, None] < y1[None, :]) & (y0[None, :] < y1[:, None])
    sol = np.triu(ox & oy, 1)
    if detalle is not None:
        for i, j in zip(*np.nonzero(sol)):
            detalle.append(f"'{textos[i]}' <-> '{textos[j]}'")
    return int(sol.sum()) + fuera


def guardar_figura(C, constructor, nombre, escalas=(1.0, 1.3, 1.7, 2.3)):
    """Construye, verifica superposición de textos/leyendas y guarda PNG (300
    dpi) + PDF vectorial. Si detecta superposición, regenera con lienzo mayor."""
    D = C["dirs"]["fig"]
    for i, e in enumerate(escalas):
        try:
            fig = constructor(e)
        except Exception as ex:
            advertencia(f"Figura {nombre}: error al construir ({ex}); se omite")
            plt.close("all")
            return None
        if fig is None:
            log(f"Figura {nombre}: sin datos válidos -> no se genera (se evita panel vacío)")
            return None
        det = []
        n_sol = _solapamientos_texto(fig, det)
        if det:
            LOG.debug(f"{nombre} escala {e}: " + "; ".join(det[:12]))
        if n_sol and i < len(escalas) - 1:
            autocorreccion(f"Figura {nombre}: {n_sol} superposiciones de texto detectadas; se regenera "
                           f"con lienzo x{escalas[i + 1]:.1f}")
            plt.close(fig)
            continue
        if n_sol:
            advertencia(f"Figura {nombre}: persisten {n_sol} superposiciones menores tras ampliar el lienzo")
        w, h = fig.get_size_inches()
        dpi = 300
        if max(w, h) * dpi > 32000:
            dpi = int(32000 / max(w, h))
            autocorreccion(f"Figura {nombre}: lienzo grande ({w:.0f}x{h:.0f} in); PNG a {dpi} dpi "
                           f"(el PDF vectorial conserva resolución completa)")
        png, pdf, svg = (os.path.join(D, nombre + ".png"), os.path.join(D, nombre + ".pdf"),
                         os.path.join(D, nombre + ".svg"))
        extra = {} if LEYENDA_FUERA else {"bbox_inches": "tight"}
        fig.savefig(png, dpi=dpi, **extra)
        fig.savefig(pdf, **extra)
        fig.savefig(svg, **extra)  # texto editable (svg.fonttype=none)
        plt.close(fig)
        ok = validar_archivo(png, 1000, nombre) and validar_archivo(pdf, 500, nombre)
        if ok:
            log(f"Figura guardada: {nombre} (.png {dpi} dpi, .pdf, .svg editable) lienzo {w:.1f}x{h:.1f} in")
        return png
    return None


def _finito(x):
    a = np.asarray(x, dtype=float)
    return a.size > 0 and np.isfinite(a).any()


def fig_composicion(C):
    df = C["composicion"]
    M = list(C["arboles"])
    if df.empty or not _finito(df.pct_AT):
        return None

    def build(e):
        fig, axs = plt.subplots(1, 3, figsize=(max(10, 3.4 * len(M)) * e, 4.2 * e), **LAYOUT)
        datos = [df[df.marcador == m].pct_AT.dropna().values for m in M]
        ok = [i for i, d in enumerate(datos) if len(d)]
        axs[0].boxplot([datos[i] for i in ok], showfliers=False)
        axs[0].set_xticks(range(1, len(ok) + 1), [M[i] for i in ok])
        rng = np.random.default_rng(0)
        for k, i in enumerate(ok):
            axs[0].scatter(k + 1 + rng.uniform(-0.15, 0.15, len(datos[i])), datos[i], s=8, alpha=0.6,
                           color=COLORES_MARCADOR[i % 6], zorder=3)
        axs[0].set_ylabel("% A+T por secuencia"); axs[0].set_title("a) Sesgo composicional A+T")
        frec = df.groupby("marcador")[["A", "C", "G", "T"]].sum().loc[[M[i] for i in ok]]
        frec = frec.div(frec.sum(axis=1), axis=0)
        izq = np.zeros(len(frec))
        for b, col in zip("ACGT", ["#4daf4a", "#377eb8", "#ff7f00", "#e41a1c"]):
            axs[1].barh(frec.index, frec[b], left=izq, color=col, label=b)
            izq += frec[b].values
        axs[1].set_xlabel("frecuencia media"); axs[1].set_title("b) Composición de bases")
        axs[1].legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.18), frameon=False)
        g = [df[df.marcador == M[i]].pct_huecos.dropna().values for i in ok]
        axs[2].boxplot(g, showfliers=True)
        axs[2].set_xticks(range(1, len(ok) + 1), [M[i] for i in ok])
        axs[2].set_ylabel("% huecos / datos faltantes"); axs[2].set_title("c) Datos faltantes")
        return fig
    return guardar_figura(C, build, "F01_composicion_nucleotidica_y_huecos")


def fig_saturacion(C):
    S = {k: v for k, v in C["saturacion"].items() if v and len(v["datos"])}
    if not S:
        return None
    ks = list(S)

    def build(e):
        nc = min(3, len(ks)); nr = math.ceil(len(ks) / nc)
        fig, axs = plt.subplots(nr, nc, figsize=(4.3 * nc * e, 3.8 * nr * e), **LAYOUT,
                                squeeze=False)
        for i, k in enumerate(ks):
            ax = axs[i // nc][i % nc]
            X = S[k]["datos"]
            ax.scatter(X[:, 0], X[:, 1], s=5, alpha=0.5, label="transiciones", color="#2166ac")
            ax.scatter(X[:, 0], X[:, 2], s=5, alpha=0.5, label="transversiones", color="#f46d43")
            ax.set_xlabel("distancia p"); ax.set_ylabel("proporción de sitios")
            ax.set_title(f"{k}{'  (indicio de saturación)' if S[k]['indicio_saturacion'] else ''}",
                         fontsize=10)
            ax.legend(fontsize=8, loc="upper left", frameon=False)
        for j in range(len(ks), nr * nc):
            axs[j // nc][j % nc].remove()          # nunca paneles vacíos
        return fig
    return guardar_figura(C, build, "F02_saturacion_Ts_Tv")


def _suavizar(x, y, n=200, frac=0.08):
    """Regresión kernel gaussiana (Nadaraya-Watson): curva media y banda ±1 DE."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    lo, hi = float(np.nanmin(x)), float(np.nanmax(x))
    if not np.isfinite(lo) or hi <= lo:
        return None
    xs = np.linspace(lo, hi, n)
    bw = max(frac * (hi - lo), 1e-6)
    m = np.empty(n); sd = np.empty(n); w_tot = np.empty(n)
    for i, x0 in enumerate(xs):
        w = np.exp(-0.5 * ((x - x0) / bw) ** 2)
        sw = w.sum(); w_tot[i] = sw
        m[i] = (w * y).sum() / max(sw, 1e-12)
        sd[i] = np.sqrt((w * (y - m[i]) ** 2).sum() / max(sw, 1e-12))
    ok = w_tot > 3          # no extrapolar donde casi no hay pares
    return xs[ok], m[ok], sd[ok]


def fig_saturacion_suavizada(C):
    """Misma prueba que F02, como curvas suavizadas: transiciones y
    transversiones (media ± 1 DE) por marcador, y un panel final que compara
    el cociente Ts/Tv suavizado entre marcadores."""
    S = {k: v for k, v in C["saturacion"].items() if v and len(v["datos"]) >= 10}
    if not S:
        return None
    ks = list(S)
    colores = COLORES_MARCADOR if "COLORES_MARCADOR" in globals() else ["#1f77b4", "#d62728", "#2ca02c", "#9467bd"]

    def build(e):
        npan = len(ks) + 1
        nc = min(3, npan); nr = math.ceil(npan / nc)
        fig, axs = plt.subplots(nr, nc, figsize=(4.3 * nc * e, 3.8 * nr * e), **LAYOUT, squeeze=False)
        for i, k in enumerate(ks):
            ax = axs[i // nc][i % nc]
            X = S[k]["datos"]
            for col, et, c in ((1, "transiciones", "#2166ac"), (2, "transversiones", "#f46d43")):
                r = _suavizar(X[:, 0], X[:, col])
                if r is None:
                    continue
                xs, m, sd = r
                ax.fill_between(xs, np.clip(m - sd, 0, None), m + sd, color=c, alpha=0.18, lw=0)
                ax.plot(xs, m, color=c, lw=2.2, label=et, solid_capstyle="round")
            ax.set_xlabel("distancia p"); ax.set_ylabel("proporción de sitios")
            ax.set_title(f"{k}{'  (indicio de saturación)' if S[k]['indicio_saturacion'] else ''}", fontsize=10)
            [ax.spines[_l].set_visible(False) for _l in ("top", "right")]
            ax.legend(fontsize=8, loc="upper left", frameon=False)
        ax = axs[len(ks) // nc][len(ks) % nc]
        for j, k in enumerate(ks):
            X = S[k]["datos"]
            rt = _suavizar(X[:, 0], X[:, 1]); rv = _suavizar(X[:, 0], X[:, 2])
            if rt is None or rv is None or len(rt[0]) != len(rv[0]):
                continue
            ax.plot(rt[0], rt[1] / np.maximum(rv[1], 1e-6), lw=2.2, color=colores[j % len(colores)], label=k)
        ax.set_xlabel("distancia p"); ax.set_ylabel("Ts/Tv (suavizado)")
        ax.set_title("Cociente Ts/Tv: un descenso con la distancia indica saturación", fontsize=9)
        [ax.spines[_l].set_visible(False) for _l in ("top", "right")]
        ax.legend(fontsize=8, frameon=False)
        for j in range(npan, nr * nc):
            axs[j // nc][j % nc].remove()
        return fig
    return guardar_figura(C, build, "F02b_saturacion_Ts_Tv_suavizada")


def fig_presencia(C):
    pa = C["pa_terminal"]
    M = list(C["arboles"])
    if pa.empty:
        return None
    pa = pa.sort_values(["linaje", "genero", "terminal"])
    lab = [f"{t}" for t in pa.terminal]
    maxlab = max(len(s) for s in lab)

    def build(e):
        n = len(pa)
        fig, ax = plt.subplots(figsize=((2.2 + 0.075 * maxlab + 0.55 * len(M)) * e,
                                        (1.6 + 0.16 * n) * e), **LAYOUT)
        Z = pa[M].values.astype(float)
        ax.imshow(Z, aspect="auto", cmap=matplotlib.colors.ListedColormap(["#f0f0f0", "#08519c"]),
                  vmin=0, vmax=1, interpolation="nearest")
        ax.set_yticks(range(n), lab, fontsize=7)
        ax.set_xticks(range(len(M)), M, fontsize=9)
        ax.xaxis.tick_top()
        ax.set_xticks(np.arange(-0.5, len(M)), minor=True)
        ax.set_yticks(np.arange(-0.5, n), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.6)
        ax.tick_params(which="minor", length=0)
        leyenda_abajo(fig, [Patch(color="#08519c", label="presente"), Patch(color="#f0f0f0", label="ausente")],
                      ncol=2, fontsize=8)
        ax.set_title("Presencia/ausencia de terminales por marcador", fontsize=10)
        return fig
    return guardar_figura(C, build, "F03_presencia_ausencia_terminales")


def fig_generos(C):
    pg = C["pa_genero"]
    M = list(C["arboles"])
    if pg.empty:
        return None
    pg = pg.sort_values(["linaje", "genero"])

    def build(e):
        n = len(pg)
        fig, ax = plt.subplots(figsize=((2.6 + 0.08 * max(len(g) for g in pg.genero) + 0.6 * len(M)) * e,
                                        (1.6 + 0.22 * n) * e), **LAYOUT)
        Z = pg[M].values.astype(float)
        im = ax.imshow(np.where(Z > 0, Z, np.nan), aspect="auto", cmap="YlGnBu", interpolation="nearest")
        for i in range(n):
            for j in range(len(M)):
                ax.text(j, i, int(Z[i, j]) if Z[i, j] > 0 else "–", ha="center", va="center", fontsize=7,
                        color="black")
        ax.set_yticks(range(n), [f"{g} ({l[:14]})" for g, l in zip(pg.genero, pg.linaje)], fontsize=7)
        ax.set_xticks(range(len(M)), M); ax.xaxis.tick_top()
        fig.colorbar(im, ax=ax, shrink=0.5, label="n terminales")
        ax.set_title("Muestreo por género (identificador puente)", fontsize=10)
        return fig
    return guardar_figura(C, build, "F04_muestreo_por_genero")


def fig_solapamiento(C):
    M = list(C["arboles"])
    paneles = []
    for nivel in ("terminal", "genero"):
        S = C["solap"][nivel]["sets"]
        U = C["solap"][nivel]["union"]
        cnt = collections.Counter(tuple(int(u in S[m]) for m in M) for u in U)
        if cnt:
            paneles.append((nivel, sorted(cnt.items(), key=lambda kv: (-sum(kv[0]), -kv[1]))))
    if not paneles:
        return None

    def build(e):
        fig, axs = plt.subplots(2, len(paneles), figsize=(5.5 * len(paneles) * e, 5.2 * e),
                                **LAYOUT, squeeze=False, gridspec_kw={"height_ratios": [3, 1.3]})
        for j, (nivel, items) in enumerate(paneles):
            ax, axm = axs[0][j], axs[1][j]
            x = np.arange(len(items))
            v = [c for _, c in items]
            ax.bar(x, v, color="#4a4a4a")
            for xi, vi in zip(x, v):
                ax.text(xi, vi, str(vi), ha="center", va="bottom", fontsize=8)
            ax.set_xticks([]); ax.set_ylabel(f"n ({nivel})")
            ax.set_ylim(0, max(v) * 1.18)
            ax.set_title(f"Intersecciones de muestreo — nivel {nivel}", fontsize=10)
            for xi, (pat, _) in zip(x, items):
                for k, p in enumerate(pat):
                    axm.scatter(xi, k, s=40, color="#222222" if p else "#dddddd", zorder=3)
                on = [k for k, p in enumerate(pat) if p]
                if len(on) > 1:
                    axm.plot([xi, xi], [min(on), max(on)], color="#222222", lw=1.5)
            axm.set_yticks(range(len(M)), M); axm.set_xticks([])
            axm.set_xlim(ax.get_xlim()); axm.set_ylim(-0.6, len(M) - 0.4)
            for s in axm.spines.values():
                s.set_visible(False)
        return fig
    return guardar_figura(C, build, "F05_solapamiento_tipo_upset")


def fig_congruencia(C):
    T = C["tabla_cong"]
    if T.empty:
        return None
    T = T[T.subconjunto.isin(["par_exacto", "par_puente"])]
    if T.empty or not _finito(T.nRF):
        return None
    M = list(C["arboles"])

    def build(e):
        fig, axs = plt.subplots(1, 2, figsize=(11 * e, (3.2 + 0.55 * len(T)) * e), **LAYOUT,
                                gridspec_kw={"width_ratios": [1, 1.4]})
        Z = np.full((len(M), len(M)), np.nan)
        etq = [["" for _ in M] for _ in M]
        for _, r in T.iterrows():
            a, b = r.par.split("-", 1)
            i, j = M.index(a), M.index(b)
            Z[i, j] = Z[j, i] = r.nRF
            etq[i][j] = etq[j][i] = f"{r.nRF:.2f}\n{r.nivel}\nn={r.n_taxones}"
        for i in range(len(M)):
            Z[i, i] = 0; etq[i][i] = "—"
        im = axs[0].imshow(np.ma.masked_invalid(Z), cmap="Reds", vmin=0, vmax=1)
        for i in range(len(M)):
            for j in range(len(M)):
                axs[0].text(j, i, etq[i][j] if not np.isnan(Z[i, j]) else "NA", ha="center", va="center",
                            fontsize=7, color="white" if (not np.isnan(Z[i, j]) and Z[i, j] > 0.6) else "black")
        axs[0].set_xticks(range(len(M)), M); axs[0].set_yticks(range(len(M)), M)
        fig.colorbar(im, ax=axs[0], shrink=0.7, label="nRF (0 = idénticos)")
        axs[0].set_title("a) Distancia Robinson-Foulds normalizada", fontsize=10)
        y = np.arange(len(T))
        tot = (T.cuartetos_concordantes + T.cuartetos_discordantes + T.cuartetos_no_resueltos).replace(0, np.nan)
        c, d, nres = (T.cuartetos_concordantes / tot).values, (T.cuartetos_discordantes / tot).values, \
            (T.cuartetos_no_resueltos / tot).values
        axs[1].barh(y, c, color="#1b7837", label="concordantes")
        axs[1].barh(y, d, left=c, color="#d7301f", label="discordantes (conflicto)")
        axs[1].barh(y, nres, left=c + d, color="#bdbdbd", label="no resueltos (falta de señal)")
        axs[1].set_yticks(y, [f"{p} ({nv})" for p, nv in zip(T.par, T.nivel)], fontsize=8)
        axs[1].set_xlim(0, 1); axs[1].set_xlabel("proporción de cuartetos")
        axs[1].set_title("b) Cuartetos compartidos", fontsize=10)
        hh, ll = axs[1].get_legend_handles_labels()
        leyenda_abajo(fig, hh, ll, ncol=3, fontsize=8)
        return fig
    return guardar_figura(C, build, "F06_congruencia_nRF_cuartetos")


def fig_monofilia(C):
    df = C["monofilia"]
    M = list(C["arboles"])
    df = df[(df.nivel == "genero")]
    df = df[df[M].apply(lambda r: any(v not in ("ausente", "unico_terminal") for v in r), axis=1)]
    if df.empty:
        return None
    cats = ["monofiletico", "no_monofiletico_soporte_debil", "no_monofiletico_soporte_fuerte",
            "unico_terminal", "ausente"]
    cols = ["#1b7837", "#fdb863", "#d7301f", "#9ecae1", "#ffffff"]
    cmap = matplotlib.colors.ListedColormap(cols)

    def build(e):
        n = len(df)
        fig, ax = plt.subplots(figsize=((3.0 + 0.08 * max(len(g) for g in df.grupo) + 0.7 * len(M)) * e,
                                        (1.9 + 0.24 * n) * e), **LAYOUT)
        Z = np.array([[cats.index(v) for v in r] for r in df[M].values])
        ax.imshow(Z, cmap=cmap, vmin=-0.5, vmax=len(cats) - 0.5, aspect="auto")
        ax.set_yticks(range(n), df.grupo, fontsize=7)
        ax.set_xticks(range(len(M)), M); ax.xaxis.tick_top()
        ax.set_xticks(np.arange(-0.5, len(M)), minor=True); ax.set_yticks(np.arange(-0.5, n), minor=True)
        ax.grid(which="minor", color="#888888", linewidth=0.4); ax.tick_params(which="minor", length=0)
        leyenda_abajo(fig, [Patch(facecolor=c, edgecolor="#888888", label=l.replace("_", " "))
                            for c, l in zip(cols, cats)], ncol=2, fontsize=7)
        ax.set_title("Monofilia aparente (no enraizada) de géneros por marcador", fontsize=10)
        return fig
    return guardar_figura(C, build, "F07_monofilia_generos")


# ---- dibujo de árboles ------------------------------------------------------
def reenraizar_en(raiz, objetivo):
    """Coloca la raíz sobre la arista que lleva a 'objetivo' (sólo para dibujo)."""
    if objetivo.padre is None:
        return raiz
    guard = {id(n): (n.long, n.soporte) for n in recorrer(raiz)}
    p = objetivo.padre
    nueva = Nodo()
    p.hijos.remove(objetivo)
    nueva.hijos = [objetivo, p]; objetivo.padre = nueva
    prev, cur = nueva, p
    sop_heredado = guard[id(objetivo)][1]
    while cur is not None:
        q = cur.padre
        cur.padre = prev
        if q is not None:
            q.hijos.remove(cur); cur.hijos.append(q)
            q.long, q.soporte = guard[id(cur)]
        prev, cur = cur, q
    p.soporte = sop_heredado
    return suprimir_unarios(nueva)


def enraizar_para_figura(C, arbol, nivel):
    """Raíz SÓLO gráfica. Prioridad: (1) --grupo-externo del usuario (nombre,
    género, linaje o fragmento de etiqueta); (2) hojas cuya etiqueta contiene
    'Outgroup'; (3) un linaje no escolopendromorfo; (4) la división
    Scolopendridae | resto. Si nada aplica, raíz arbitraria declarada."""
    t = copiar_arbol(arbol)
    L = nombres_hojas(t)
    def grupo_de(x):
        return {x, clave_de(C, x, "genero") if nivel == "terminal" else x.split("_")[0],
                LINAJES_SCOLOPENDROMORPHA.get(x.split("_")[0], ""), clave_de(C, x, "linaje")}
    O = []
    if C["grupo_externo"]:
        ge = set(s.strip() for s in C["grupo_externo"].split(",") if s.strip())
        ge_low = {g.lower() for g in ge}
        # coincide por nombre exacto, género, linaje o como subcadena de la etiqueta
        O = [x for x in L if (grupo_de(x) & ge) or any(g in x.lower() for g in ge_low)]
        txt = f"grupo externo indicado por el usuario ({C['grupo_externo']})"
        if not O:
            advertencia(f"--grupo-externo '{C['grupo_externo']}' no coincide con ninguna hoja de este árbol; "
                        f"se intenta la detección automática")
    if not O:
        # 1) etiquetas marcadas explícitamente como grupo externo (p. ej. 'Outgroup_Rhysida')
        O = [x for x in L if re.search(r"outgroup|grupo_?externo", x, re.I)]
        txt = "grupo externo detectado por su etiqueta ('Outgroup')"
    if not O:
        externos = {"Lithobiomorpha", "Scutigeromorpha", "Craterostigmomorpha", "Geophilomorpha"}
        O = [x for x in L if grupo_de(x) & externos]
        txt = "grupo externo no escolopendromorfo detectado automáticamente"
        if not O:
            O = [x for x in L if "Scolopendridae" not in grupo_de(x)]
            txt = "división Scolopendridae | escolopendromorfos ciegos (por defecto)"
    if not O or len(O) == len(L):
        return t, "raíz arbitraria (árbol no enraizado; sin grupo externo aplicable)"
    ing = [h for h in hojas(t) if h.nombre not in set(O)][0]
    t = reenraizar_en(t, ing)
    d = conjuntos_bajo_nodo(t)
    cand = [nd for nd in recorrer(t) if nd.padre is not None and set(O) <= d[id(nd)]]
    mejor = min(cand, key=lambda nd: len(d[id(nd)])) if cand else None
    if mejor is None:
        return t, "raíz arbitraria"
    t = reenraizar_en(t, mejor)
    exacto = set(conjuntos_bajo_nodo(t)[id(t.hijos[0])]) in (set(O), set(L) - set(O)) or \
        any(set(conjuntos_bajo_nodo(t)[id(h)]) == set(O) for h in t.hijos)
    return t, txt + ("" if exacto else " — grupo externo NO monofilético: raíz en el clado mínimo que lo contiene")


def escalerizar(raiz):
    d = {}
    for nd in postorden(raiz):
        d[id(nd)] = 1 if nd.es_hoja() else sum(d[id(h)] for h in nd.hijos)
        nd.hijos.sort(key=lambda h: d[id(h)])
    return raiz


def coordenadas(raiz):
    altura, ys, xs = {}, {}, {}
    for nd in postorden(raiz):
        altura[id(nd)] = 0 if nd.es_hoja() else 1 + max(altura[id(h)] for h in nd.hijos)
    H = altura[id(raiz)]
    k = 0
    for nd in recorrer(raiz):
        if nd.es_hoja():
            ys[id(nd)] = k; k += 1
    for nd in postorden(raiz):
        xs[id(nd)] = H - altura[id(nd)] if not nd.es_hoja() else H
        if not nd.es_hoja():
            ys[id(nd)] = (ys[id(nd.hijos[0])] + ys[id(nd.hijos[-1])]) / 2
    return xs, ys, H


def dibujar_ramas(ax, raiz, xs, ys, espejo=False, H=None, color="black", lw=0.9):
    f = (lambda x: H - x) if espejo else (lambda x: x)
    for nd in recorrer(raiz):
        if nd.es_hoja():
            continue
        x = f(xs[id(nd)])
        yy = [ys[id(h)] for h in nd.hijos]
        ax.plot([x, x], [min(yy), max(yy)], color=color, lw=lw, solid_capstyle="butt")
        for h in nd.hijos:
            ax.plot([x, f(xs[id(h)])], [ys[id(h)], ys[id(h)]], color=color, lw=lw, solid_capstyle="butt")


def fig_superarbol(C):
    S = C.get("super")
    if not S:
        return None
    M = list(C["arboles"])
    t, txt_raiz = enraizar_para_figura(C, S["arbol"], S["nivel"])
    C["super"]["raiz_figura"] = txt_raiz
    escalerizar(t)
    # recalcular estados por nodo sobre el árbol re-enraizado (por bipartición)
    L = frozenset(nombres_hojas(t))
    est_split = {}
    d0 = conjuntos_bajo_nodo(S["arbol"])
    for nd in recorrer(S["arbol"]):
        if id(nd) in S["estados"]:
            est_split[canon(d0[id(nd)], L)] = S["estados"][id(nd)]
    d = conjuntos_bajo_nodo(t)
    linajes = sorted(set(clave_de(C, x, "linaje") if S["nivel"] == "terminal" else
                         LINAJES_SCOLOPENDROMORPHA.get(x.split("_")[0], "linaje_no_asignado") for x in L))
    cmap = plt.get_cmap("tab10")
    col_lin = {l: cmap(i % 10) for i, l in enumerate(linajes)}

    def lin(x):
        return clave_de(C, x, "linaje") if S["nivel"] == "terminal" else \
            LINAJES_SCOLOPENDROMORPHA.get(x.split("_")[0], "linaje_no_asignado")

    def build(e):
        xs, ys, H = coordenadas(t)
        n = len(L)
        maxlab = max(len(x) for x in L)
        fig, ax = plt.subplots(figsize=((3.5 + 0.42 * H + 0.075 * maxlab) * e, (2.6 + 0.24 * n) * e),
                               **LAYOUT)
        dibujar_ramas(ax, t, xs, ys, H=H)
        for h in hojas(t):
            ax.text(xs[id(h)] + 0.15, ys[id(h)], h.nombre, va="center", fontsize=7, color=col_lin[lin(h.nombre)])
        w = 0.2
        for nd in recorrer(t):
            if nd.es_hoja() or nd.padre is None:
                continue
            k = canon(d[id(nd)], L)
            if k not in est_split:
                continue
            for j, m in enumerate(M):
                e_ = est_split[k].get(m, "ND")
                ax.add_patch(Rectangle((xs[id(nd)] - (len(M) - j) * w - 0.04, ys[id(nd)] - 0.32), w * 0.92, 0.64,
                                       facecolor=PALETA_ESTADO[e_], edgecolor="#555555", lw=0.4, zorder=4))
        ax.set_xlim(-len(M) * w - 0.3, H + 0.15 + 0.055 * maxlab * max(1.0, 12 / max(H, 1)))
        ax.set_ylim(n - 0.5 + 0.6, -1.2)
        ax.axis("off")
        tit = (f"Hipótesis integradora (NO es un consenso) — {S['metodo']}. Unidades: {S['nivel']} "
               f"(n={n}); cuadros por nodo, de izquierda a derecha: {' | '.join(M)}. Raíz sólo gráfica: "
               f"{txt_raiz}")
        ancho = max(60, int(fig.get_size_inches()[0] * 72 / 8 * 1.6))
        ax.set_title("\n".join(textwrap.wrap(tit, ancho)), fontsize=8, loc="left")
        h1 = [Patch(facecolor=PALETA_ESTADO[k], edgecolor="#555555", label=NOMBRE_ESTADO[k]) for k in PALETA_ESTADO]
        h2 = [Line2D([0], [0], color=col_lin[l], lw=4, label=l) for l in linajes]
        leyenda_abajo(fig, h1 + h2, ncol=3, fontsize=7)
        return fig
    return guardar_figura(C, build, "F08_hipotesis_integradora_trazabilidad")


def _rotar_por_referencia(raiz, pos):
    d = {}
    for nd in postorden(raiz):
        if nd.es_hoja():
            d[id(nd)] = [pos[nd.nombre]] if nd.nombre in pos else []
        else:
            d[id(nd)] = sum((d[id(h)] for h in nd.hijos), [])
            nd.hijos.sort(key=lambda h: np.mean(d[id(h)]) if d[id(h)] else 1e9)


def fig_tanglegramas(C):
    pares = [k for k, v in C["nivel_par"].items() if v == "terminal"]
    salidas = []
    for a, b in pares:
        ta = copiar_arbol(C["podados"][(f"{a}_{b}", a)])
        tb = copiar_arbol(C["podados"][(f"{a}_{b}", b)])
        ta, _ = enraizar_para_figura(C, ta, "terminal")
        tb, _ = enraizar_para_figura(C, tb, "terminal")
        escalerizar(ta)
        for _ in range(3):                                  # reducir cruces
            pa = {h.nombre: i for i, h in enumerate(hojas(ta))}
            _rotar_por_referencia(tb, pa)
            pb = {h.nombre: i for i, h in enumerate(hojas(tb))}
            _rotar_por_referencia(ta, pb)
        conf = C["conf_taxon"]

        def build(e, ta=ta, tb=tb, a=a, b=b):
            xa, ya, Ha = coordenadas(ta); xb, yb, Hb = coordenadas(tb)
            n = len(hojas(ta))
            maxlab = max(len(x) for x in nombres_hojas(ta))
            fig, axs = plt.subplots(1, 3, figsize=((6 + 0.15 * maxlab + 0.25 * (Ha + Hb)) * e, (2 + 0.2 * n) * e),
                                    **LAYOUT, gridspec_kw={"width_ratios": [1 + 0.08 * Ha, 0.6, 1 + 0.08 * Hb]},
                                    sharey=True)
            dibujar_ramas(axs[0], ta, xa, ya)
            dibujar_ramas(axs[2], tb, xb, yb, espejo=True, H=Hb)
            la = {h.nombre: ya[id(h)] for h in hojas(ta)}
            lb = {h.nombre: yb[id(h)] for h in hojas(tb)}
            orden_a = sorted(la, key=la.get); orden_b = sorted(lb, key=lb.get)
            axs[0].set_yticks([la[x] for x in orden_a], orden_a, fontsize=7)
            axs[0].yaxis.tick_right(); axs[0].tick_params(axis="y", length=0, pad=2)
            axs[2].yaxis.set_tick_params(labelleft=True, length=0, pad=2)
            sec = axs[2].secondary_yaxis("left")
            sec.set_yticks([lb[x] for x in orden_b], orden_b, fontsize=7)
            sec.tick_params(length=0, pad=2)
            sec.spines["left"].set_visible(False)
            axs[2].tick_params(axis="y", labelleft=False)
            cm = plt.get_cmap("YlOrRd")
            for x in la:
                c = conf.get(x, 0.0)
                c = 0.0 if c is None or not np.isfinite(c) else float(c)
                v = float(min(1.0, c * 2.0))                 # 0.5 de cuartetos discordantes = máximo
                axs[1].plot([0, 1], [la[x], lb[x]], color=cm(0.15 + 0.85 * v), lw=0.8 + 1.6 * v)
            axs[1].set_xlim(0, 1); axs[1].axis("off")
            for ax, nm in ((axs[0], a), (axs[2], b)):
                ax.set_xticks([])
                for s in ax.spines.values():
                    s.set_visible(False)
                ax.set_title(nm, fontsize=10)
            axs[0].set_ylim(n - 0.5, -0.5)
            fig.suptitle(f"Tanglegrama {a} vs {b} (n={n} terminales compartidos; color de conexión = "
                         f"fracción de cuartetos discordantes)", fontsize=9)
            return fig
        r = guardar_figura(C, build, f"F09_tanglegrama_{a}_vs_{b}")
        if r:
            salidas.append(r)
    return salidas


def fig_rogues(C):
    df = C.get("rogues")
    if df is None or df.empty or not _finito(df.indice_inestabilidad):
        return None
    d = df.head(30).iloc[::-1]

    def build(e):
        fig, ax = plt.subplots(figsize=((4 + 0.08 * max(len(x) for x in d.terminal)) * e, (1.8 + 0.24 * len(d)) * e),
                               **LAYOUT)
        col = ["#d7301f" if r else "#7f7f7f" for r in d.candidato_rogue]
        ax.barh(range(len(d)), d.indice_inestabilidad, color=col)
        ax.set_yticks(range(len(d)), d.terminal, fontsize=7)
        ax.axvline(0, color="black", lw=0.6)
        ax.set_xlabel("índice de inestabilidad (z combinado)")
        ax.set_title("Terminales más inestables entre árboles génicos", fontsize=10)
        leyenda_abajo(fig, [Patch(color="#d7301f", label="candidato rogue"),
                            Patch(color="#7f7f7f", label="no candidato")], ncol=2, fontsize=8)
        return fig
    return guardar_figura(C, build, "F10_taxones_inestables")


def etapa6_figuras(C):
    etapa("6. Figuras (PNG 300 dpi + PDF vectorial + SVG editable)")
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none", "axes.titlesize": 10})
    for f in (fig_composicion, fig_saturacion, fig_saturacion_suavizada, fig_presencia, fig_generos, fig_solapamiento,
              fig_congruencia, fig_monofilia, fig_superarbol, fig_tanglegramas, fig_rogues):
        try:
            f(C)
        except Exception as e:
            advertencia(f"{f.__name__} falló: {e}")
            plt.close("all")

# -----------------------------------------------------------------------------
# 12. Resumen final (resumen_hallazgos.txt)
# -----------------------------------------------------------------------------
def _tabla_txt(df, cols=None, max_filas=40):
    if df is None or df.empty:
        return "  (sin datos)\n"
    d = df[cols] if cols else df
    return textwrap.indent(d.head(max_filas).to_string(index=False), "  ") + "\n" + \
        (f"  ... ({len(d) - max_filas} filas más en el TSV)\n" if len(d) > max_filas else "")


def etapa7_resumen(C):
    etapa("7. Resumen de hallazgos")
    M = list(C["arboles"])
    o = []
    w = o.append
    w("=" * 78)
    w("RESUMEN DE HALLAZGOS — Análisis filogenético comparativo e integrador")
    w(f"Marcadores: {', '.join(M)}   |   Fecha: {datetime.datetime.now():%Y-%m-%d %H:%M}")
    w("Estrategia: comparación por subconjuntos compartidos + hipótesis integradora (superárbol).")
    w("Los marcadores NO se concatenaron y NO se calculó consenso estricto/mayoría sobre árboles")
    w("con distinto conjunto de hojas.")
    w("=" * 78)
    w("\n(1) MUESTREO Y COMPOSICIÓN POR MARCADOR")
    w(_tabla_txt(C["qc_resumen"], ["marcador", "n_secuencias", "n_hojas_arbol", "longitud_alineamiento",
                                   "pct_AT_media", "pct_GC_media", "pct_huecos_media", "RCFV",
                                   "n_composicion_heterogenea", "n_alertas_codificantes",
                                   "indicio_saturacion", "umbral_soporte"]))
    q = C["qc_resumen"].set_index("marcador")
    mito = [m for m in M if re.search(r"16S|CO[XI1]|COI|cytb|12S|ND", m, re.I)]
    nuc = [m for m in M if m not in mito]
    if mito and nuc:
        at_mito = ", ".join(f"{q.loc[m, 'pct_AT_media']:.1f}%" for m in mito)
        at_nuc = ", ".join(f"{q.loc[m, 'pct_AT_media']:.1f}%" for m in nuc)
        w(f"  Lectura: los marcadores mitocondriales ({', '.join(mito)}) muestran A+T medio de "
          f"{at_mito} frente a {at_nuc} en el nuclear ({', '.join(nuc)}). Esta heterogeneidad "
          f"composicional, junto con posibles indicios de saturación, justifica tratar las señales "
          f"por separado.")
    for k, s in C["saturacion"].items():
        w(f"  Saturación {k}: Ts/Tv distancias bajas={s['tstv_cuartil_bajo']:.2f}, altas="
          f"{s['tstv_cuartil_alto']:.2f}, p máx={s['p_max']:.2f} -> "
          f"{'INDICIO de saturación' if s['indicio_saturacion'] else 'sin indicio claro'} (heurístico)")
    al = C["alertas"]
    if not al.empty:
        w(f"  Alertas QC: " + ", ".join(f"{k}={v}" for k, v in al.tipo.value_counts().items()))
        cod = al[al.tipo == "codificante"]
        if not cod.empty:
            w("  Secuencias COI con anomalías de marco/paros (candidatas a NUMT o error; NO eliminadas):")
            for _, r in cod.head(20).iterrows():
                w(f"    - {r.secuencia}: {r.detalle}")
    w("\n(2) SOLAPAMIENTO DE TERMINALES Y GÉNEROS")
    for nivel in ("terminal", "especie", "genero", "linaje"):
        S = C["solap"][nivel]
        w(f"  Nivel {nivel:9s}: unión={len(S['union'])}, núcleo común={len(S['nucleo'])}, " +
          ", ".join(f"{a}∩{b}={len(v)}" for (a, b), v in S["pares"].items()))
    pa = C["pa_terminal"]
    w(f"  Terminales en los {len(M)} marcadores: {(pa.n_marcadores == len(M)).sum()}; en uno solo: "
      f"{(pa.n_marcadores == 1).sum()} ({100 * (pa.n_marcadores == 1).mean():.0f}% de la unión).")
    w("\n(3) CONGRUENCIA Y CONFLICTOS")
    w(_tabla_txt(C["tabla_cong"], ["par", "subconjunto", "nivel", "n_taxones", "nRF", "nRF_sd",
                                   "nRF_conflicto_soportado", "compatibilidad_cuartetos",
                                   "cuartetos_discordantes", "cuartetos_no_resueltos", "replicas"]))
    if not C["conflictos"].empty:
        cc = C["conflictos"]
        resumen = cc[cc.estado != "compartido"].groupby(["par", "estado"]).size().unstack(fill_value=0)
        w("  Biparticiones no compartidas por par, según su naturaleza:")
        w(textwrap.indent(resumen.to_string(), "    "))
        fuertes = cc[cc.estado == "conflicto_fuerte"]
        if not fuertes.empty:
            w("  Conflictos con soporte alto en AMBOS árboles (conflicto real, no falta de señal):")
            for _, r in fuertes.drop_duplicates("clado").head(15).iterrows():
                w(f"    - [{r.arbol} vs {r.otro}] clado {{{r.clado}}} soporte={r.soporte} rival={r.soporte_rival_max}")
        else:
            w("  No se detectaron conflictos con soporte alto en ambos árboles: la discordancia observada")
            w("  es atribuible principalmente a nodos poco soportados o no resueltos (falta de señal).")
    mono = C["monofilia"][C["monofilia"].nivel == "genero"]
    w("  Monofilia aparente de géneros (no enraizada): " +
      ", ".join(f"{k}={v}" for k, v in mono.consistencia_entre_marcadores.value_counts().items()))
    inc = mono[mono.consistencia_entre_marcadores.isin(["conflicto_fuerte", "inconsistente"])]
    for _, r in inc.iterrows():
        w(f"    - {r.grupo}: " + "; ".join(f"{m}={r[m]}" for m in M))
    w(_tabla_txt(C["jaccard"]))
    if not C.get("iqtree", pd.DataFrame()).empty:
        w("  Pruebas de topología (IQ-TREE, núcleo común):")
        w(_tabla_txt(C["iqtree"], ["matriz", "topologia_de", "modelo", "deltaL", "p_SH", "p_AU",
                                   "rechazada_AU_0_05"]))
    if C.get("rf_discrepancias"):
        w(f"  Discrepancias RF Python vs phangorn: {C['rf_discrepancias']}")
    w("\n(4) HIPÓTESIS INTEGRADORA (interpretación evolutiva cautelosa)")
    S = C.get("super")
    if S:
        df = S["traza"]
        w(f"  Método: {S['metodo']}")
        w(f"  Unidades terminales: {S['n']} (nivel '{S['nivel']}'); resolución = {S['resolucion']:.2f} "
          f"de lo máximo posible.")
        if S.get("info", {}).get("n_MPTs"):
            w(f"  MRP: longitud={S['info']['longitud']} pasos; {S['info']['n_MPTs']} árboles igualmente "
              f"parsimoniosos (se reporta su consenso estricto: SÓLO entre árboles con el mismo conjunto de hojas).")
        for nm, rf, nrf in S["comp_metodos"]:
            w(f"  Sensibilidad al método ({nm}): nRF={nrf:.3f}")
        if not df.empty:
            w("  Clados por categoría de respaldo: " +
              ", ".join(f"{k}={v}" for k, v in df.categoria.value_counts().items()))
            w("  Clados con respaldo de >=2 marcadores y sin conflicto (los más defendibles):")
            for _, r in df[df.categoria == "respaldo_multimarcador"].sort_values("n_lado_menor",
                                                                              ascending=False).head(12).iterrows():
                w(f"    + {{{r.clado}}}  " + " ".join(f"{m}:{r[m + '_estado']}" for m in M) +
                  (f"  BS-MRP={r['bootstrap_MRP']}" if "bootstrap_MRP" in df.columns else ""))
            enc = df[df.categoria.isin(["en_conflicto", "solo_conflicto"])]
            if not enc.empty:
                w("  Clados en conflicto entre marcadores (interpretar como hipótesis débiles):")
                for _, r in enc.head(12).iterrows():
                    w(f"    ! {{{r.clado}}}  " + " ".join(f"{m}:{r[m + '_estado']}" for m in M))
            uni = (df.categoria == "respaldo_unimarcador").sum()
            w(f"  {uni} clados dependen de un solo marcador (sin datos o sin resolución en los otros):")
            w("  su posición debe considerarse provisional hasta ampliar el muestreo de marcadores.")
        w(f"  Raíz de la figura: {S.get('raiz_figura', 'NA')} (sólo gráfica; el análisis es no enraizado).")
        w("  Advertencias interpretativas:")
        w("   - La hipótesis integradora resume la señal compatible entre árboles génicos; no es un")
        w("     árbol de especies ni un consenso: los soportes de cada clado provienen de la tabla de")
        w("     trazabilidad (A/A+ = apoyo; C/C+ = conflicto; NR = no resuelto; ND = sin datos).")
        w("   - La señal profunda de 16S/COI puede estar afectada por saturación y sesgo A+T; los nodos")
        w("     profundos apoyados sólo por marcadores mitocondriales merecen especial cautela.")
        w("   - Clados apoyados únicamente por 28S pueden reflejar su mayor conservación (útil a nivel")
        w("     de familia) pero poca resolución entre especies cercanas.")
    else:
        w("  No fue posible construir una hipótesis integradora defendible (solapamiento insuficiente).")
    w("\n(5) TAXONES INESTABLES Y SENSIBILIDAD")
    rg = C.get("rogues")
    if rg is not None and not rg.empty:
        w(_tabla_txt(rg, ["terminal", "genero", "delta_nRF_al_retirar", "fraccion_cuartetos_discordantes",
                          "indice_inestabilidad", "candidato_rogue"], 15))
    w(_tabla_txt(C.get("jackknife")))
    w(_tabla_txt(C.get("impacto_rogues")))
    w("\n(6) DECISIONES METODOLÓGICAS, ADVERTENCIAS Y AUTOCORRECCIONES")
    for k in ("decisiones", "advertencias", "autocorrecciones"):
        w(f"  {k.upper()} ({len(REGISTRO[k])}):")
        for x in REGISTRO[k]:
            w("    - " + x)
    w("\n(7) INVENTARIO DE ARCHIVOS GENERADOS")
    for raiz, _, archs in sorted(os.walk(C["salida"])):
        if "venv" in raiz or "__pycache__" in raiz:
            continue
        for a in sorted(archs):
            p = os.path.join(raiz, a)
            w(f"  {os.path.relpath(p, C['salida']):80s} {os.path.getsize(p) / 1024:9.1f} KB")
    w("=" * 78)
    ruta = os.path.join(C["dirs"]["resumen"], "resumen_hallazgos.txt")
    with open(ruta, "w") as fh:
        fh.write("\n".join(o) + "\n")
    validar_archivo(ruta, 100, "resumen")
    print("\n".join(o))


# -----------------------------------------------------------------------------
# 13. Datos de demostración (sintéticos) para probar el flujo completo
# -----------------------------------------------------------------------------
def generar_demo(dirsal, escenario="normal", semilla=7):
    rng = random.Random(semilla)
    os.makedirs(dirsal, exist_ok=True)
    fam = {"Scolopendridae": {"Scolopendra": ["polymorpha", "heros", "viridis", "subspinipes", "morsitans",
                                              "cingulata", "pomacea"],
                              "Cormocephalus": ["aurantiipes", "westwoodi"], "Hemiscolopendra": ["marginata"],
                              "Otostigmus": ["scaber", "politus"], "Rhysida": ["nuda", "longipes"],
                              "Ethmostigmus": ["rubripes"]},
           "Scolopocryptopidae": {"Scolopocryptops": ["sexspinosus", "mexicanus"], "Newportia": ["monticola",
                                                                                                "ernsti"]},
           "Cryptopidae": {"Cryptops": ["hortensis", "parisi", "iheringi"]},
           "Plutoniumidae": {"Theatops": ["posticus", "erythrocephalus"], "Plutonium": ["zwierleini"]}}

    def unir(items):
        items = list(items)
        while len(items) > 1:
            a, b = rng.sample(range(len(items)), 2)
            x, y = items[a], items[b]
            items = [it for k, it in enumerate(items) if k not in (a, b)] + [(x, y)]
        return items[0]
    vou = iter(range(100, 999))
    clados_fam = []
    for f, gens in fam.items():
        cg = []
        for g, sps in gens.items():
            tips = []
            for s in sps:
                tips.append(f"{g}_{s}_MX{next(vou)}")
                if s in ("polymorpha", "hortensis"):
                    tips.append(f"{g}_{s}_MX{next(vou)}")
            cg.append(unir(tips))
        clados_fam.append(unir(cg))
    verdad = (("Lithobius_forficatus_MX099", clados_fam[0]), (clados_fam[1], (clados_fam[2], clados_fam[3])))

    def a_nodo(x, padre=None):
        nd = Nodo(padre)
        if isinstance(x, str):
            nd.nombre = x
        else:
            for h in x:
                nd.hijos.append(a_nodo(h, nd))
        nd.long = rng.uniform(0.01, 0.12)
        return nd
    T = a_nodo(verdad)
    todos = nombres_hojas(T)

    def evolucionar(raiz, L, frec, tasa, codon=False):
        bases = "ACGT"
        def azar():
            return rng.choices(bases, frec)[0]
        if codon:
            sec = []
            while len(sec) < L:
                c = "".join(azar() for _ in range(3))
                if TABLA5.get(c) != "*":
                    sec.extend(c)
            raiz_s = sec[:L - L % 3]
        else:
            raiz_s = [azar() for _ in range(L)]
        L = len(raiz_s)
        r_sitio = [rng.gammavariate(0.5, 2.0) * (4.0 if codon and i % 3 == 2 else 1.0) for i in range(L)]
        out = {}
        pila = [(raiz, raiz_s)]
        while pila:
            nd, s = pila.pop()
            if nd.es_hoja():
                out[nd.nombre] = "".join(s); continue
            for h in nd.hijos:
                s2 = list(s)
                for i in range(L):
                    p = 0.75 * (1 - math.exp(-4 / 3 * h.long * tasa * r_sitio[i]))
                    if rng.random() < p:
                        s2[i] = azar()
                if codon:
                    for i in range(0, L - 2, 3):
                        if TABLA5.get("".join(s2[i:i + 3])) == "*":
                            s2[i + 2] = rng.choice("TC")
                pila.append((h, s2))
        return out

    def arbol_genico(taxa, n_nni, sop_fmt, rogue=None):
        t = podar(T, taxa)
        for _ in range(n_nni):                              # perturbaciones NNI
            internos = [nd for nd in recorrer(t) if not nd.es_hoja() and nd.padre is not None
                        and nd.padre.padre is not None]
            if not internos:
                break
            nd = rng.choice(internos)
            p = nd.padre
            her = [x for x in p.hijos if x is not nd]
            if not her or len(nd.hijos) < 2:
                continue
            a, b = rng.choice(her), rng.choice(nd.hijos)
            p.hijos[p.hijos.index(a)] = b; b.padre = p
            nd.hijos[nd.hijos.index(b)] = a; a.padre = nd
            nd.soporte = rng.uniform(30, 70)
        if rogue and rogue[0] in taxa:
            x, destino = rogue
            hx = [h for h in hojas(t) if h.nombre == x][0]
            hx.padre.hijos.remove(hx)
            t = suprimir_unarios(t)
            hd = [h for h in hojas(t) if h.nombre == destino][0]
            nuevo = Nodo(hd.padre); nuevo.hijos = [hd, hx]
            hd.padre.hijos[hd.padre.hijos.index(hd)] = nuevo
            hd.padre = nuevo; hx.padre = nuevo
            nuevo.long = 0.02; nuevo.soporte = 99
        for nd in recorrer(t):
            if not nd.es_hoja() and nd.soporte is None:
                nd.soporte = rng.uniform(75, 100) if rng.random() < 0.7 else rng.uniform(40, 80)
        def fmt(nd):
            v = nd.soporte
            if sop_fmt == "shufb":
                return f"{min(100, v - rng.uniform(0, 10)):.1f}/{int(v)}"
            if sop_fmt == "prop":
                return f"{v / 100:.2f}"
            return f"{int(v)}"
        def rec(nd):
            if nd.es_hoja():
                return nd.nombre
            s = "(" + ",".join(rec(h) for h in nd.hijos) + ")"
            if nd.padre is not None:
                s += fmt(nd)
            return s + (f":{nd.long:.4f}" if nd.long and nd.padre is not None else "")
        return rec(t) + ";"

    ing = [x for x in todos if not x.startswith("Lithobius")]
    s16 = sorted(rng.sample(ing, 20) + ["Lithobius_forficatus_MX099"])
    sCOI = sorted(rng.sample(ing, 24) + ["Lithobius_forficatus_MX099"])
    s28 = sorted(rng.sample(ing, 13) + ["Lithobius_forficatus_MX099"])
    crip = [x for x in ing if x.startswith("Cryptops_hortensis")][0]
    for s in (s16, sCOI, s28):
        if crip not in s:
            s.append(crip)
    dest = [x for x in ing if x.startswith("Scolopendra_heros")][0]
    datos = {"16S": (s16, 480, [0.34, 0.12, 0.17, 0.37], 1.6, False, "shufb", 3, None),
             "COI": (sCOI, 658, [0.30, 0.16, 0.15, 0.39], 2.2, True, "prop", 3, (crip, dest)),
             "28S": (s28, 900, [0.22, 0.28, 0.30, 0.20], 0.35, False, "pct", 2, None)}
    for m, (taxa, L, frec, tasa, codon, sfmt, nni, rogue) in datos.items():
        sec = evolucionar(T, L, frec, tasa, codon)
        def etq(x):
            if escenario == "bajo_solapamiento":
                g, e, v = x.split("_")
                return f"{g}_{e}_{m}{v[2:]}{rng.randint(10, 99)}"
            if m == "28S" and rng.random() < 0.25:            # otro espécimen de la misma especie
                g, e, v = x.split("_")
                return f"{g}_{e}_MX{rng.randint(1000, 1999)}"
            return x
        ren = {x: etq(x) for x in taxa}
        nw = arbol_genico(taxa, nni, sfmt, rogue)
        for a, b in sorted(ren.items(), key=lambda kv: -len(kv[0])):
            nw = re.sub(rf"(?<=[(,]){re.escape(a)}(?=[:,)])", b if m != "COI" else f"'{b.replace('_', ' ')}'", nw)
        regs = []
        for x in taxa:
            s = sec[x]
            if m != "COI":
                k = rng.randint(0, 40); s = "-" * k + s[k:]
                if rng.random() < 0.3:
                    i = rng.randint(50, L - 60); kk = rng.randint(2, 8); s = s[:i] + "-" * kk + s[i + kk:]
                    s = s[:L]
            regs.append([ren[x].replace("_", " ") if m == "COI" else ren[x], s])
        if m == "COI":
            numt = regs[3]; s = list(numt[1])
            for pos in (120, 333):
                s[pos - pos % 3:pos - pos % 3 + 3] = list("TAA")
            numt[1] = "".join(s)
            fs = regs[7]; i = 250
            fs[1] = fs[1][:i] + "-" + fs[1][i:-1]
        txt = "".join(f">{n}\n{s}\n" for n, s in regs)
        if m == "COI":
            txt = txt.replace("\n", "\r\n")
        with open(os.path.join(dirsal, f"{m}.fa"), "w", newline="") as fh:
            fh.write(txt)
        with open(os.path.join(dirsal, f"{m}.nwk"), "w", newline="") as fh:
            fh.write(nw + ("\r\n" if m == "COI" else "\n"))
    with open(os.path.join(dirsal, "LEEME_demo.txt"), "w") as fh:
        fh.write("Datos SINTÉTICOS (no biológicos) para probar el flujo: árbol verdadero simulado, "
                 "secuencias F81+Gamma, árboles génicos con NNI, un taxón rogue "
                 f"({crip} colocado junto a {dest} con soporte alto en COI), un NUMT simulado y un "
                 "cambio de marco en COI, CRLF y etiquetas con espacios en COI.\n")
    return dirsal


# -----------------------------------------------------------------------------
# 14. Programa principal
# -----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Análisis filogenético comparativo e integrador multimarcador")
    ap.add_argument("--entrada", default=".", help="Directorio con 16S.fa, 28S.fa, COI.fa y *.nwk")
    ap.add_argument("--salida", default="resultados_filogenia")
    ap.add_argument("--marcadores", default="16S,28S,COI")
    ap.add_argument("--umbral-soporte", type=float, default=None,
                    help="Umbral de soporte alto (0-100). Por defecto: 70 bootstrap; 95 UFBoot/PP")
    ap.add_argument("--min-solapamiento", type=int, default=4)
    ap.add_argument("--max-cuartetos", type=int, default=200000)
    ap.add_argument("--replicas-puente", type=int, default=100)
    ap.add_argument("--bootstrap-mrp", type=int, default=100)
    ap.add_argument("--mrp-soporte-min", type=float, default=50.0,
                    help="Biparticiones con soporte menor no se codifican en MRP")
    ap.add_argument("--mrp-sin-ponderar", action="store_true")
    ap.add_argument("--grupo-externo", default="", help="Taxones/géneros/linajes separados por coma (sólo figura)")
    ap.add_argument("--iqtree", default="auto", choices=["auto", "no"])
    ap.add_argument("--sin-R", action="store_true")
    ap.add_argument("--hilos", type=int, default=2)
    ap.add_argument("--semilla", type=int, default=12345)
    ap.add_argument("--demo", default="", choices=["", "normal", "bajo_solapamiento"])
    a = ap.parse_args()
    if a.demo:
        generar_demo(a.entrada, a.demo)
    S = os.path.abspath(a.salida)
    dirs = {k: os.path.join(S, v) for k, v in dict(
        bitacora="00_bitacora", qc="01_curaduria_qc", poda="02_solapamiento_y_poda",
        cong="03_congruencia_y_supertree", fig="04_figuras", resumen="05_resumen").items()}
    for d in dirs.values():
        os.makedirs(d, exist_ok=True)
    configurar_log(os.path.join(dirs["bitacora"], "analisis_filogenetico.log"))
    random.seed(a.semilla); np.random.seed(a.semilla % (2 ** 32))
    C = dict(entrada=os.path.abspath(a.entrada), salida=S, dirs=dirs,
             marcadores=[m.strip() for m in a.marcadores.split(",") if m.strip()],
             umbral_soporte=a.umbral_soporte, min_solap=max(4, a.min_solapamiento),
             max_cuartetos=a.max_cuartetos, replicas_puente=a.replicas_puente,
             bootstrap_mrp=a.bootstrap_mrp, mrp_soporte_min=a.mrp_soporte_min,
             mrp_ponderado=not a.mrp_sin_ponderar, grupo_externo=a.grupo_externo,
             iqtree_modo=a.iqtree, hilos=a.hilos, semilla=a.semilla)
    etapa("0. Configuracion")
    log(f"Python {sys.version.split()[0]} | numpy {np.__version__} | pandas {pd.__version__} | "
        f"matplotlib {matplotlib.__version__} | scipy {'sí' if HAVE_SCIPY else 'no (respaldo chi2 aproximado)'}")
    C["usar_R"] = (not a.sin_R) and r_disponible()
    log(f"R + phangorn: {'disponible' if C['usar_R'] else 'NO disponible -> respaldos Python'}; "
        f"IQ-TREE: {binario_iqtree() or 'no disponible'}")
    with open(os.path.join(dirs["bitacora"], "parametros_ejecucion.json"), "w") as fh:
        json.dump({k: v for k, v in C.items() if k != "dirs"}, fh, indent=2, ensure_ascii=False)
    etapa1_curaduria(C)
    etapa2_solapamiento(C)
    for f in (etapa3_congruencia, etapa4_superarbol, etapa5_inestables, etapa6_figuras):
        try:
            f(C)
        except SystemExit:
            raise
        except Exception as e:
            import traceback
            advertencia(f"{f.__name__} falló: {e}")
            LOG.debug(traceback.format_exc())
            for k, v in (("tabla_cong", pd.DataFrame()), ("conflictos", pd.DataFrame()),
                         ("monofilia", pd.DataFrame(columns=["nivel", "grupo", "consistencia_entre_marcadores"])),
                         ("jaccard", pd.DataFrame()), ("conf_taxon", {}), ("nivel_par", {}),
                         ("nucleo_valido", False), ("super", None), ("rogues", pd.DataFrame()),
                         ("jackknife", pd.DataFrame()), ("impacto_rogues", pd.DataFrame())):
                C.setdefault(k, v)
    etapa7_resumen(C)
    log("Análisis completado.")


if __name__ == "__main__":
    main()
EOF_MOTOR_PY

# Validación del motor generado (autocontrol antes de ejecutar)
"$PY" -m py_compile "$MOTOR" || { log ERROR "El motor Python generado no compila"; exit 1; }
log INFO "Motor escrito y validado: $MOTOR"

# ------------------------------ ejecución -------------------------------------
# El motor escribe en la misma bitácora (modo 'append'); su salida estándar se
# muestra en pantalla. Si falla, se reintenta en MODO SEGURO (sólo respaldos
# Python, sin herramientas externas) antes de declarar error.
ejecutar_motor() {
  "$PY" "$MOTOR" --entrada "$ENTRADA" --salida "$SALIDA" "$@"
}
set +e
ejecutar_motor ${ARGS_MOTOR[@]+"${ARGS_MOTOR[@]}"}
rc=$?
if [[ $rc -ne 0 ]]; then
  log WARNING "El motor terminó con código $rc; AUTOCORRECCIÓN: reintento en modo seguro (--sin-R --iqtree no)"
  SEGUROS=()
  for a in ${ARGS_MOTOR[@]+"${ARGS_MOTOR[@]}"}; do [[ "$a" == "--demo" || "$a" == "normal" || "$a" == "bajo_solapamiento" ]] || SEGUROS+=("$a"); done
  ejecutar_motor ${SEGUROS[@]+"${SEGUROS[@]}"} --sin-R --iqtree no
  rc=$?
fi
set -e
[[ $rc -eq 0 ]] || { log ERROR "El análisis no pudo completarse (ver $LOG)"; exit $rc; }

# ------------------------------ validación final ------------------------------
fallos=0
for f in "$SALIDA/05_resumen/resumen_hallazgos.txt" \
         "$SALIDA/01_curaduria_qc/resumen_qc_por_marcador.tsv" \
         "$SALIDA/02_solapamiento_y_poda/presencia_ausencia_terminales.tsv"; do
  [[ -s "$f" ]] || { log ERROR "Salida esperada ausente o vacía: $f"; fallos=$((fallos+1)); }
done
nnwk=$(find "$SALIDA/03_congruencia_y_supertree" -name '*.nwk' -size +0 | wc -l)
npng=$(find "$SALIDA/04_figuras" -name '*.png' -size +1k | wc -l)
npdf=$(find "$SALIDA/04_figuras" -name '*.pdf' -size +0 | wc -l)
vacios=$(find "$SALIDA" -type f -empty ! -path '*/venv/*' | wc -l)
log INFO "Validación final: $nnwk árboles Newick en 03/, $npng PNG y $npdf PDF en 04/, $vacios archivos vacíos"
[[ $npng -gt 0 ]] || log WARNING "No se generaron figuras"
[[ $vacios -eq 0 ]] || find "$SALIDA" -type f -empty ! -path '*/venv/*' | while read -r v; do log WARNING "Archivo vacío: $v"; done
[[ $fallos -eq 0 ]] && log INFO "Análisis completado. Resumen: $SALIDA/05_resumen/resumen_hallazgos.txt" \
                    || log WARNING "Análisis completado con $fallos salidas faltantes"
