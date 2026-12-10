#!/bin/bash
# Comparación TROPOMI–CHIMERE de un mes: perfiles del modelo y luego las órbitas.
# Uso: nohup ./correr_mes_s5p.sh YYYYMM urls.txt &   (en ~/S5P_HCHO_2024)
set -e
ym=$1; urls=$2
cd ~/S5P_HCHO_2024
PY=~/venv_viz/bin/python
nice -n 19 $PY ~/ARG30/visor/extraer_hcho_mes.py $ym ~/ARG30/visor/perfiles_hcho_$ym.npz ~/ARG30/visor/perfil_medio_hcho_$ym.npz
rm -f s5p_$ym.log
nice -n 19 $PY s5p_hcho_vs_chimere.py $ym $urls ~/ARG30/visor/perfiles_hcho_$ym.npz ~/ARG30/visor/visor_ene_datos.npz s5p_$ym.npz
echo "FIN $ym"
