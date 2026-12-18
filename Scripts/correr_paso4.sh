#!/usr/bin/env bash
# Paso 4: prepara la entrada con los datos corregidos y corre el script integrador.
# Ejecutar en mis_datos/ después de paso3/correr_paso3.sh
set -uo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
python3 "$D/preparar_integrador.py" "$@" || exit 1
bash "$D/analisis_filogenetico_integrador.sh" -i entrada_integrador -o resultados_filogenia_v3 \
     --marcadores 16S,28Sa,28Sb,COI --grupo-externo Rhysida --hilos 4
