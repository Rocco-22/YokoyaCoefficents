#!/usr/bin/env bash
# make_meshes.sh — Genera con GdfidL una malla por cada par A:H y la guarda,
# lista para el pipeline, en ../meshes/circ<A>_<H>/
#
# Uso (A = radio, H = paso de malla, ambos en metros):
#     ./make_meshes.sh 20e-3:50e-6 20e-3:25e-6 20e-3:12.5e-6
#
# Nombre de carpeta: circ<A en mm>_<H en um>, p. ej. 20e-3:50e-6 -> circ20_50
# (es la clave que va en RUNS de main.py).
#
# Variables de entorno opcionales:
#     GD1=/ruta/a/gd1     ejecutable de GdfidL          (por defecto: gd1)
#     FORCE=1             rehace mallas que ya existen  (por defecto: las saltea)
#
# Necesita, en esta misma carpeta (meshgen/):
#     BlaBla.gdf   con RAD = A y STPSZE = H (sin define() de A ni de H)
#     EpsData
#     ChargeData
#
# Para cada par:
#     1. corre GdfidL en una carpeta temporal meshgen/tmp_<nombre>/
#     2. copia a meshes/<nombre>/: Gitterfuellung, EpsData, ChargeData,
#        el BlaBla.gdf usado y el log de GdfidL (gdfidl.log)
#     3. borra la carpeta temporal (si GdfidL falla, la deja para revisar)

set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)          # .../YC/meshgen
OUT=$(dirname "$HERE")/meshes                # .../YC/meshes
GD1=${GD1:-gd1}
FORCE=${FORCE:-0}

if [ $# -eq 0 ]; then
    sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

for f in BlaBla.gdf EpsData ChargeData; do
    [ -f "$HERE/$f" ] || { echo "ERROR: falta $HERE/$f" >&2; exit 1; }
done
command -v "$GD1" >/dev/null || { echo "ERROR: no encuentro '$GD1' (usa GD1=/ruta/a/gd1)" >&2; exit 1; }

for pair in "$@"; do
    case "$pair" in
        *:*) ;;
        *) echo "ERROR: '$pair' no tiene la forma A:H" >&2; exit 1 ;;
    esac
    A=${pair%%:*}
    H=${pair##*:}

    name=$(awk -v A="$A" -v H="$H" 'BEGIN { printf "circ%g_%g", A*1e3, H*1e6 }')
    dest=$OUT/$name

    # El dominio es 2*1.05*A; si no es un número entero de pasos H,
    # GdfidL ajusta la grilla y el paso deja de ser exactamente H.
    awk -v A="$A" -v H="$H" 'BEGIN {
            n = 2.1*A/H
            if (n - int(n + 0.5) > 1e-6 || int(n + 0.5) - n > 1e-6)
                printf "AVISO: 2.1*A/H = %.4f no es entero: la grilla no tendra paso H exacto\n", n
        }' >&2

    if [ -f "$dest/Gitterfuellung" ] && [ "$FORCE" != 1 ]; then
        echo "== $name: ya existe en meshes/, la salteo (FORCE=1 para rehacerla)"
        continue
    fi

    echo "== $name: A=$A  H=$H"

    # 1. GdfidL en carpeta temporal (nombre único: si quedó una vieja sin
    #    borrar, no se mezcla con esta corrida)
    tmp=$(mktemp -d "$HERE/tmp_${name}.XXXXXX")
    ( cd "$tmp" && "$GD1" -DA="$A" -DH="$H" < "$HERE/BlaBla.gdf" > gdfidl.log 2>&1 ) || {
        echo "ERROR: GdfidL fallo para $name, mira $tmp/gdfidl.log" >&2
        exit 1
    }
    if [ ! -f "$tmp/Gitterfuellung" ]; then
        echo "ERROR: GdfidL no escribio Gitterfuellung, mira $tmp/gdfidl.log" >&2
        exit 1
    fi

    # 2. Copiar a meshes/<nombre>/
    mkdir -p "$dest"
    cp "$tmp/Gitterfuellung" "$tmp/gdfidl.log" "$dest/"
    cp "$HERE/EpsData" "$HERE/ChargeData" "$dest/"

    # 3. Limpiar. Si -volumeplot dejó abierta la ventana de gd1.3dplot, ésta
    #    mantiene abierto gdfidl.log y en NFS el borrado falla hasta que se
    #    cierre: no es un error, sólo queda la carpeta temporal para borrar.
    rm -rf "$tmp" 2>/dev/null || \
        echo "   AVISO: no pude borrar $tmp (seguramente sigue abierta la ventana de gd1.3dplot); borrala después" >&2

    echo "   ok -> $dest"
    echo "   $(head -1 "$dest/Gitterfuellung")"
done
