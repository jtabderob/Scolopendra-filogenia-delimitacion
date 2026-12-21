#!/usr/bin/env bash
# correr_v4.sh — Termina el reanálisis v4 (descarga ampliada del 18 dic 2026).
# Ejecutar dentro de esta carpeta (reanalisis_v4/), FUERA de Google Drive para evitar
# errores de entrada/salida:   cp -r reanalisis_v4 ~/ && cd ~/reanalisis_v4 && bash correr_v4.sh
#
# Ya vienen hechos (no se repiten): descarga, curaduría, alineamientos, árboles ML de 16S,
# 28S-1 y 28S-2, y bPTP de 28S-1 y 28S-2.
# Cada paso se salta si su salida ya existe, así que puede interrumpir y volver a correr.
#
# Pasos: 1 árboles COI · 2 bPTP 16S y COI · 3 ASAP · 4 GMYC · 5 reconciliación ·
#        6 barcoding gap · 7 integrador
# Para correr sólo algunos:  PASOS="3 4" bash correr_v4.sh
set -uo pipefail
HILOS=${HILOS:-4}
PTP_DIR=${PTP_DIR:-$HOME/PTP}
PTP_PY=${PTP_PY:-$HOME/ptp_env/bin/python}
PASOS=${PASOS:-"1 2 3 4 5 6 7"}
S="$(cd "$(dirname "$0")" && pwd)/scripts"
cd "$(dirname "$0")"
corre() { [[ " $PASOS " == *" $1 "* ]]; }
bptp() { QT_QPA_PLATFORM=offscreen PYTHONPATH="$PTP_DIR" "$PTP_PY" -W ignore "$PTP_DIR/bin/bPTP.py" "$@"; }
log() { echo; echo "=== $* ($(date '+%H:%M'))"; }

# ---------- 1. Árboles ML de COI (todas las secuencias y haplotipos) ----------
if corre 1; then
  log "1. IQ-TREE COI"
  cd arboles
  [ -f COI_trim.fasta.treefile ] || iqtree2 -s ../datos/alineados/COI_trim.fasta -m MFP -B 1000 -alrt 1000 \
      -o Outgroup_Rhysida -T "$HILOS" -pre COI_trim.fasta -quiet
  [ -f COI_haplotipos_trim.fasta.treefile ] || iqtree2 -s ../datos/alineados/COI_haplotipos_trim.fasta -m MFP -B 1000 -alrt 1000 \
      -o Outgroup_Rhysida -T "$HILOS" -pre COI_haplotipos_trim.fasta -quiet
  grep -H -E "Input data|Best-fit model|parsimony informative" *.iqtree
  cd ..
fi

# ---------- 2. bPTP de 16S y COI (28S-1 y 28S-2 ya están) ----------
if corre 2; then
  log "2. bPTP"
  cd bptp
  [ -f COI_clean.treefile ] || sed -E 's/\)[0-9.]+\/[0-9.]+:/):/g' ../arboles/COI_trim.fasta.treefile > COI_clean.treefile
  [ -f resultados_bPTP_16S.PTPMLPartition.txt ] || bptp -t 16S_clean.treefile -o resultados_bPTP_16S -s 1234 -r -g Outgroup_Rhysida -i 500000 -b 0.1
  # COI: 2,000,000 generations (500,000 gave ESS 141); same ML partition, copied under the name used by the reconciliation
  [ -f resultados_bPTP_COI_2M.PTPMLPartition.txt ] || bptp -t COI_clean.treefile -o resultados_bPTP_COI_2M -s 1234 -r -g Outgroup_Rhysida -i 2000000 -b 0.1
  cp -f resultados_bPTP_COI_2M.PTPMLPartition.txt resultados_bPTP_COI.PTPMLPartition.txt
  "$PTP_PY" -W ignore "$S/convergencia_bPTP.py" resultados_bPTP_16S resultados_bPTP_28Sa resultados_bPTP_28Sb resultados_bPTP_COI_2M
  echo "Si algún marcador sale REVISAR (ESS < 200), repítalo con -i 2000000 y prefijo _2M, como se hizo con 28S-1 en v3."
  cd ..
fi

# ---------- 3. ASAP (K80, sin grupo externo) ----------
if corre 3; then
  log "3. ASAP"
  for m in 16S 28Sa 28Sb COI; do
    [ -f asap/${m}_trim_sin_outg.fasta.spart ] || asap -d 0 -o "$PWD/asap" "$PWD/asap/${m}_trim_sin_outg.fasta"
  done
  ls asap/*.spart
fi

# ---------- 4. GMYC (árboles de haplotipos ultramétricos) ----------
if corre 4; then
  log "4. GMYC"
  cd gmyc
  for m in 16S 28Sa 28Sb; do
    [ -f ${m}_haplotipos.fasta.treefile ] || iqtree2 -s ${m}_haplotipos.fasta -m MFP -T "$HILOS" -quiet
  done
  [ -f COI_haplotipos_trim.fasta.treefile ] || cp ../arboles/COI_haplotipos_trim.fasta.treefile .
  [ -f 16S_hap_ing_ultrametric.nwk ]  || Rscript "$S/hacer_ultrametrico.R" 16S_haplotipos.fasta.treefile 16S_hap Outgroup_Rhysida
  [ -f 28Sa_hap_ing_ultrametric.nwk ] || Rscript "$S/hacer_ultrametrico.R" 28Sa_haplotipos.fasta.treefile 28Sa_hap punto_medio mpl
  [ -f 28Sb_hap_ing_ultrametric.nwk ] || Rscript "$S/hacer_ultrametrico.R" 28Sb_haplotipos.fasta.treefile 28Sb_hap Outgroup_Rhysida_longipes_MF167897 mpl
  [ -f COI_hap_ing_ultrametric.nwk ]  || Rscript "$S/hacer_ultrametrico.R" COI_haplotipos_trim.fasta.treefile COI_hap Outgroup_Rhysida
  for m in 16S 28Sa 28Sb COI; do
    [ -f ${m}_hap_GMYC_spec.csv ] || Rscript "$S/GMYC_corregido.R" ${m}_hap_ing_ultrametric.nwk ${m}_hap
    Rscript -e "cat('${m}: ultramétrico =', ape::is.ultrametric(ape::read.tree('${m}_hap_ing_ultrametric.nwk')), '\n')"
  done
  echo "Revise *_hap_GMYC_resumen.txt: si el umbral cae en las puntas o casi todo se fusiona, deje ese marcador en SIN_GMYC (paso 5)."
  cd ..
fi

# ---------- 5. Reconciliación de MOTUs ----------
SIN_GMYC=${SIN_GMYC:-"16S 28Sa COI"}  # v4: GMYC sólo informativo en 28S-2 (umbral en las puntas en 16S y COI; 28S-1 fusiona 14 especies en 4)
SIN_ASAP=${SIN_ASAP:-"16S"}           # v4: en 16S la mejor partición de ASAP deja 241 grupos de 317 secuencias (sin gap); el linaje queda = bPTP
if corre 5; then
  log "5. Reconciliación (GMYC excluido en: $SIN_GMYC; ASAP excluido en: $SIN_ASAP)"
  for nivel in binomial trinomial; do
    sal=reconciliacion_v4_$nivel; rm -rf "$sal"
    for m in 16S 28Sa 28Sb COI; do
      eq="$S/equivalencias_nombres.tsv"; [ $nivel = binomial ] && eq="$S/equivalencias_nombres_binomial.tsv"
      args=(--marcador "$m" --salida "$sal" --renombrar "$eq" --excluir "$S/secuencias_mal_identificadas.txt"
            --bptp bptp/resultados_bPTP_${m}.PTPMLPartition.txt)
      if [[ " $SIN_ASAP " != *" $m "* ]]; then args+=(--asap asap/${m}_trim_sin_outg.fasta.spart); fi
      [ $nivel = trinomial ] && args+=(--trinomial)
      if [[ " $SIN_GMYC " != *" $m "* ]]; then args+=(--gmyc gmyc/${m}_hap_GMYC_spec.csv --gmyc-duplicados gmyc/${m}_duplicados.txt); fi
      echo "--- $m ($nivel)"; python3 "$S/reconciliar_motus2.py" "${args[@]}"
    done
  done
  column -t -s $'\t' reconciliacion_v4_binomial/resumen_MOTUs.tsv 2>/dev/null || cat reconciliacion_v4_binomial/resumen_MOTUs.tsv
fi

# ---------- 6. Barcoding gap (K2P, especie y linaje bPTP ∩ ASAP) ----------
if corre 6; then
  log "6. Barcoding gap"
  for m in 16S 28Sa 28Sb COI; do
    met="bPTP,ASAP"; [[ " $SIN_ASAP " == *" $m "* ]] && met="bPTP"
    python3 "$S/barcoding_gap.py" --alineamiento asap/${m}_trim_sin_outg.fasta --metodos "$met" \
        --motus reconciliacion_v4_binomial/${m}_MOTUs_por_secuencia.tsv \
        --excluir "$S/secuencias_mal_identificadas.txt" --marcador "$m" --salida barcoding_gap_v4
  done
fi

# ---------- 7. Integrador ----------
if corre 7; then
  log "7. Integrador"
  python3 "$S/preparar_integrador.py" --recon reconciliacion_v4_binomial --excluir "$S/secuencias_mal_identificadas.txt" \
      --salida entrada_integrador_v4 \
      --par 16S=datos/alineados/16S_trim.fasta,arboles/16S_trim.fasta.treefile \
      --par 28Sa=datos/alineados/28Sa_trim.fasta,arboles/28Sa_trim.fasta.treefile \
      --par 28Sb=datos/alineados/28Sb_trim.fasta,arboles/28Sb_trim.fasta.treefile \
      --par COI=datos/alineados/COI_trim.fasta,arboles/COI_trim.fasta.treefile || exit 1
  bash "$S/analisis_filogenetico_integrador.sh" -i entrada_integrador_v4 -o resultados_filogenia_v4 \
       --marcadores 16S,28Sa,28Sb,COI --grupo-externo Rhysida --hilos "$HILOS"
fi
log "Listo. Suba a Drive: arboles/, bptp/, asap/, gmyc/, reconciliacion_v4_*/, barcoding_gap_v4/, resultados_filogenia_v4/"
