#!/usr/bin/env bash
# make_meshes.sh — Genera con GdfidL mallas circulares o rectangulares y las
# guarda, listas para el pipeline, en ../meshes/<nombre>/
#
# Uso (todo en metros):
#     ./make_meshes.sh circ:A:H  rect:a:b:H  ...
#     ./make_meshes.sh circ:20e-3:50e-6 rect:40e-3:20e-3:50e-6 rect:60e-3:20e-3:25e-6
#
#   circ:A:H     círculo de radio A (usa circ.gdf)         -> circ<A mm>_<H um>
#   rect:a:b:H   rectángulo de lados a (x) y b (y),        -> rect<a mm>x<b mm>_<H um>
#                centrado en el origen (usa rect.gdf)
#
# El nombre de la carpeta es la clave que va en RUNS de main.py.
#
# Variables de entorno opcionales:
#     GD1=/ruta/a/gd1     ejecutable de GdfidL                    (por defecto: gd1)
#     FORCE=1             rehace mallas que ya existen            (por defecto: las saltea)
#     MARGIN=n            celdas de metal alrededor del rectángulo (por defecto: 10)
#
# Para cada malla:
#     1. corre GdfidL en una carpeta temporal meshgen/tmp_<nombre>.XXXXXX/
#     2. copia a meshes/<nombre>/: Gitterfuellung, EpsData, ChargeData, el log
#        de GdfidL (gdfidl.log) y params.json (tipo y medidas en metros; en
#        Python: json.load(open(".../params.json")))
#     3. verifica la malla (paso h; en el rectángulo, que el vacío sea un
#        rectángulo de a/H x b/H celdas con las paredes en ±a/2, ±b/2)
#     4. borra la carpeta temporal (si GdfidL falla, la deja para revisar)

set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)          # .../YC/meshgen
OUT=$(dirname "$HERE")/meshes                # .../YC/meshes
GD1=${GD1:-gd1}
FORCE=${FORCE:-0}
MARGIN=${MARGIN:-10}

if [ $# -eq 0 ]; then
    sed -n '2,28p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

for f in circ.gdf rect.gdf EpsData ChargeData; do
    [ -f "$HERE/$f" ] || { echo "ERROR: falta $HERE/$f" >&2; exit 1; }
done
command -v "$GD1" >/dev/null || { echo "ERROR: no encuentro '$GD1' (usa GD1=/ruta/a/gd1)" >&2; exit 1; }
case "$MARGIN" in
    ''|*[!0-9]*) echo "ERROR: MARGIN='$MARGIN' tiene que ser un entero" >&2; exit 1 ;;
esac

# is_int X Y: sale con 0 si X/Y es entero (tolerancia relativa 1e-6)
is_int() {
    awk -v X="$1" -v Y="$2" 'BEGIN { n = X/Y; d = n - int(n + 0.5); exit !(d < 1e-6 && d > -1e-6) }'
}

# check_mesh DEST KIND H [a b]: verifica el Gitterfuellung generado
check_mesh() {
    python3 - "$@" <<'PYEOF'
import sys
dest, kind, H = sys.argv[1], sys.argv[2], float(sys.argv[3])
L = open(dest + "/Gitterfuellung").read().splitlines()
nx, ny, nz = (int(t) for t in L[0].split()[:3])
p = 2
X = [float(L[p+i].split()[0]) for i in range(nx+2)]; p += nx+2
Y = [float(L[p+i].split()[0]) for i in range(ny+2)]; p += ny+2
p += nz+2
dx = [b - a for a, b in zip(X, X[1:])] + [b - a for a, b in zip(Y, Y[1:])]
err_h = max(abs(d - H) for d in dx) / H
print(f"   grilla: {nx+1} x {ny+1} nodos, h = {H*1e6:g} um (desvío máx {err_h:.1e})")
ok = err_h < 1e-3

if kind == "rect":
    a, b = float(sys.argv[4]), float(sys.argv[5])
    rows = {}                                   # j -> [(i0, i1)] de vacío, plano nz/2
    for k in range(nz//2 + 1):
        for j in range(ny+1):
            i = 0
            while i <= nx:
                n, mat = (int(t) for t in L[p].split()[:2]); p += 1
                if k == nz//2 and mat == 0:
                    rows.setdefault(j, []).append((i, i + n - 1))
                i += n
    js = sorted(rows)
    runs = {tuple(rows[j]) for j in js}
    if len(runs) != 1 or len(next(iter(runs))) != 1 or js != list(range(js[0], js[-1] + 1)):
        print("   ERROR: el vacío no es un rectángulo alineado con la grilla")
        sys.exit(1)
    (i0, i1), = next(iter(runs))
    j0, j1 = js[0], js[-1]
    xw, yw = (X[i0], X[i1+1]), (Y[j0], Y[j1+1])     # celda i va de X[i] a X[i+1]
    print(f"   vacío: {i1-i0+1} x {j1-j0+1} celdas, paredes x = ({xw[0]*1e3:+.4f}, {xw[1]*1e3:+.4f}) mm,"
          f" y = ({yw[0]*1e3:+.4f}, {yw[1]*1e3:+.4f}) mm")
    tol = 1e-3 * H
    for got, want, lab in ((xw[0], -a/2, "x-"), (xw[1], a/2, "x+"), (yw[0], -b/2, "y-"), (yw[1], b/2, "y+")):
        if abs(got - want) > tol:
            print(f"   ERROR: pared {lab} en {got*1e3:+.6f} mm, esperaba {want*1e3:+.6f} mm")
            ok = False
    margin = min(i0, j0, nx - i1, ny - j1)
    if margin < 2:
        print(f"   ERROR: solo {margin} celdas de metal alrededor (hacen falta >= 2)")
        ok = False
sys.exit(0 if ok else 1)
PYEOF
}

for spec in "$@"; do
    IFS=: read -r kind p1 p2 p3 extra <<< "$spec"
    case "$kind" in
        circ)
            [ -n "$p2" ] && [ -z "$p3" ] || { echo "ERROR: '$spec' no tiene la forma circ:A:H" >&2; exit 1; }
            A=$p1; H=$p2
            gdf=circ.gdf
            defs=(-DA="$A" -DH="$H")
            name=$(awk -v A="$A" -v H="$H" 'BEGIN { printf "circ%g_%g", A*1e3, H*1e6 }')
            params=$(awk -v A="$A" -v H="$H" \
                'BEGIN { printf "{\"kind\": \"circ\", \"A\": %.10g, \"H\": %.10g}", A, H }')
            checkargs=(circ "$H")
            # El dominio es 2*1.05*A; si no es un número entero de pasos H,
            # GdfidL ajusta la grilla y el paso deja de ser exactamente H.
            is_int "$(awk -v A="$A" 'BEGIN{print 2.1*A}')" "$H" || \
                echo "AVISO: 2.1*A/H no es entero: la grilla no tendrá paso H exacto" >&2
            ;;
        rect)
            [ -n "$p3" ] && [ -z "$extra" ] || { echo "ERROR: '$spec' no tiene la forma rect:a:b:H" >&2; exit 1; }
            SA=$p1; SB=$p2; H=$p3
            gdf=rect.gdf
            defs=(-DSIDEA="$SA" -DSIDEB="$SB" -DH="$H" -DNMARGIN="$MARGIN")
            name=$(awk -v a="$SA" -v b="$SB" -v H="$H" 'BEGIN { printf "rect%gx%g_%g", a*1e3, b*1e3, H*1e6 }')
            params=$(awk -v a="$SA" -v b="$SB" -v H="$H" -v m="$MARGIN" \
                'BEGIN { printf "{\"kind\": \"rect\", \"a\": %.10g, \"b\": %.10g, \"H\": %.10g, \"MARGIN\": %d}", a, b, H, m }')
            checkargs=(rect "$H" "$SA" "$SB")
            # Las paredes caen sobre planos de la grilla solo si a/H y b/H son
            # enteros; si no, el rectángulo queda corrido medio paso o escalonado.
            for s in "$SA" "$SB"; do
                is_int "$s" "$H" || { echo "ERROR: $spec: $s/$H no es entero, las paredes no caen sobre la grilla" >&2; exit 1; }
            done
            ;;
        *)
            echo "ERROR: '$spec': el tipo tiene que ser circ o rect" >&2; exit 1 ;;
    esac

    dest=$OUT/$name

    if [ -f "$dest/Gitterfuellung" ] && [ "$FORCE" != 1 ]; then
        echo "== $name: ya existe en meshes/, la salteo (FORCE=1 para rehacerla)"
        continue
    fi

    echo "== $name: ${defs[*]}"

    # 1. GdfidL en carpeta temporal (nombre único)
    tmp=$(mktemp -d "$HERE/tmp_${name}.XXXXXX")
    ( cd "$tmp" && "$GD1" "${defs[@]}" < "$HERE/$gdf" > gdfidl.log 2>&1 ) || {
        echo "ERROR: GdfidL falló para $name, mirá $tmp/gdfidl.log" >&2
        exit 1
    }
    if [ ! -f "$tmp/Gitterfuellung" ]; then
        echo "ERROR: GdfidL no escribió Gitterfuellung, mirá $tmp/gdfidl.log" >&2
        exit 1
    fi

    # 2. Copiar a meshes/<nombre>/
    mkdir -p "$dest"
    cp "$tmp/Gitterfuellung" "$tmp/gdfidl.log" "$dest/"
    cp "$HERE/EpsData" "$HERE/ChargeData" "$dest/"
    printf '%s\n' "$params" > "$dest/params.json"

    # 3. Verificar
    if command -v python3 >/dev/null; then
        check_mesh "$dest" "${checkargs[@]}" || {
            echo "ERROR: la malla $name no pasó la verificación (quedó en $dest para revisar)" >&2
            exit 1
        }
    else
        echo "   AVISO: no hay python3, no verifico la malla" >&2
    fi

    # 4. Limpiar. Si -volumeplot dejó abierta la ventana de gd1.3dplot, ésta
    #    mantiene abierto gdfidl.log y en NFS el borrado falla.
    rm -rf "$tmp" 2>/dev/null || \
        echo "   AVISO: no pude borrar $tmp (seguramente sigue abierta la ventana de gd1.3dplot); borrala después" >&2

    echo "   ok -> $dest"
done
