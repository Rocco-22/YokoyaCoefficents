# Generación de mallas con GdfidL (`YC/meshgen/`)

## Uso

```bash
cd YC/meshgen
./make_meshes.sh circ:20e-3:50e-6 rect:40e-3:20e-3:50e-6     # todo en metros
GD1=/ruta/a/gd1 FORCE=1 MARGIN=4 ./make_meshes.sh ...         # opciones
```

| Especificación | Geometría | `.gdf` | Carpeta |
|---|---|---|---|
| `circ:A:H` | círculo de radio A | `circ.gdf` | `meshes/circ<A mm>_<H µm>/`, p. ej. `circ20_50` |
| `rect:a:b:H` | rectángulo de **lados completos** a (x) y b (y), centrado | `rect.gdf` | `meshes/rect<a mm>x<b mm>_<H µm>/`, p. ej. `rect40x20_50` |

- `gd1` está en la máquina claaccelerators02 (no en pc546).
- Variables de entorno: `GD1` (ejecutable, por defecto `gd1`), `FORCE=1` (rehace
  mallas que ya existen; si no, las saltea) y `MARGIN` (celdas de metal alrededor del
  rectángulo, por defecto 10; ver abajo).
- Para cada malla: corre `gd1 -D… < <tipo>.gdf` en una carpeta temporal única
  (`tmp_<nombre>.XXXXXX`) y copia a `meshes/<nombre>/` `Gitterfuellung`,
  `gdfidl.log`, `EpsData`, `ChargeData` y `params.json`. El `.gdf` **no** se copia.
  Después verifica la malla y borra la carpeta temporal.
- **`params.json`**: tipo y medidas en metros, para leer desde Python con
  `json.load(open(mesh_dir / "params.json"))`:
  - `{"kind": "circ", "A": 0.02, "H": 5e-05}`
  - `{"kind": "rect", "a": 0.04, "b": 0.02, "H": 0.0005, "MARGIN": 50}`

  Los números pasan por `printf %.10g` de awk, así que entradas como `.02` quedan
  como JSON válido. Los de `circ20_50` y `circ20_70` se escribieron a mano (12-16),
  con el mismo formato.
- **Verificación** (Python puro, sin numpy): lee el `Gitterfuellung` y comprueba el
  paso h (desvío relativo < 10⁻³). En el rectángulo además comprueba que el vacío sea
  un rectángulo de a/H × b/H celdas con las paredes en ±a/2 y ±b/2 (tolerancia
  10⁻³·H), y que haya al menos 2 celdas de metal alrededor. Si falla, corta y deja la
  malla en `meshes/` para revisar.

## Detalles

- **`-Dnombre=valor`** equivale a `define(nombre, valor)` en la primera línea del
  input. Por eso los `.gdf` **no** tienen que definir los parámetros que llegan por
  `-D`: un `define` posterior los pisaría. Fuente: tutorial de GdfidL,
  http://www.gdfidl.de/tutorial-SRRC/node38.html
- **`circ.gdf`** (es el ex-`BlaBla.gdf`, idéntico): `RAD = A`, `STPSZE = H`,
  `spacing = STPSZE`. El dominio va de −1.05·A a +1.05·A, así que **2.1·A/H tiene
  que ser entero**. Si no lo es, GdfidL ajusta la grilla y el paso deja de ser H; el
  script avisa y la verificación lo detecta.
- **`rect.gdf`**: recibe `SIDEA`, `SIDEB`, `H` y `NMARGIN`. Un brick de metal en todo
  el espacio y encima un brick de vacío en |x| < a/2, |y| < b/2. El dominio es
  [−a/2 − NMARGIN·H, a/2 + NMARGIN·H] (y lo mismo en y), así que las paredes caen
  sobre planos de la grilla si **a/H y b/H son enteros**; si no, el script corta.
  Verificado con el GdfidL real (12-16): cuando la cara del brick coincide con un
  plano, GdfidL llena las celdas bien (paredes exactas en ±a/2, ±b/2).
- **`MARGIN`**: celdas de metal alrededor del rectángulo. No cambia la física (el
  campo no entra en el conductor); hace falta ≥ 2 para que `NodeMasks` tenga metal
  profundo detrás de la pared. Con 2–4 alcanza. No va en el nombre de la carpeta, así
  que rehacer con otro margen (`FORCE=1`) pisa la malla anterior. En el círculo cumple
  ese papel el 1.05·A (20 celdas a 50 µm).
- **`-volumeplot`** lanza `gd1.3dplot` en segundo plano, que mantiene abierto
  `gdfidl.log`. En NFS eso hace fallar el `rm -rf` de la carpeta temporal; el script
  solo avisa. Está comentado en los dos `.gdf`.
- `FILE` está fijo dentro de cada `.gdf` (`CircularPipeGFTest`, `RectPipeGFTest`;
  `outfile` y `scratch` compartidos), así que no conviene correr varias instancias
  del mismo tipo en paralelo.
- `SIGMA`, `-fdtd` y `-lcharge` no afectan la malla. GdfidL genera la malla con
  `__mdoit` y termina en `end`.
- La malla `circ20_50` generada es idéntica byte a byte al `Gitterfuellung` original
  de `2DPoisson/`.

## Formato de `Gitterfuellung` (lo lee `ReadGrid`)

- Primera línea: `nx ny nz`. Después una línea de comentario.
- Después, una línea por plano: x(0..nx+1), y(0..ny+1) y z(0..nz+1).
- Después, para cada fila, tramos `nPop jMat`: cantidad de celdas seguidas y su
  material (0 = vacío, 4 = metal). El solver usa el plano iz = nz/2.
- La celda i va del plano x(i) al x(i+1). GdfidL pone el plano 1 en `pxlow` y agrega
  el plano 0 un paso afuera.

## Estado (2026-12-17)

| Malla | Nodos | Notas |
|---|---|---|
| `circ20_50` | 841 × 841 | A = 20 mm, h = 50 µm |
| `circ20_70` | 601 × 601 | A = 20 mm, h = 70 µm |
| `rect30x20_50` | 701 × 501 | 30 × 20 mm, h = 50 µm, `MARGIN=50` |
| `rect40x20_50` | 901 × 501 | 40 × 20 mm, h = 50 µm, `MARGIN=50` |
| `rect60x20_50` | 1301 × 501 | 60 × 20 mm, h = 50 µm, `MARGIN=50` |
| `rect80x20_50` | 1701 × 501 | 80 × 20 mm, h = 50 µm, `MARGIN=50` |

- La malla de prueba `rect40x20_500` (h = 500 µm, 12-16) ya no está en `meshes/`.
- **Centrado del rectángulo:** el vacío de `rect40x20_50` va de las columnas 51 a 851
  (x = −20.0 a +20.0 mm exactos), con centro en el índice 451 de 901. La grilla
  tiene un plano de más del lado negativo (Xp de −22.55 a +22.5 mm), así que el
  espejo en x es i ↔ 902 − i, no `[::-1]`.
- **Normalización:** ya es por malla, desde `params.json` (ver `pipeline.md` y
  `dipolar-cuadrupolar.md`).
- **Esquinas:** con h = 500 µm el stencil m = 20 las redondeaba (Σds = 113.3 mm
  contra 120, ∮D = −0.975). Con h = 50 µm los resultados quedan a < 0.2 % de la
  serie exacta. Ver `derivada-normal.md`.
- `MARGIN=50` es más de lo necesario (con 2–4 alcanza), pero solo agranda la grilla.
- Pendiente: mallas más finas para el estudio de convergencia (h = 25 µm, …; con
  2.1·A/H entero en el círculo y a/H, b/H enteros en el rectángulo).

## Historial

- **11-25 a 12-09:** se usaba una sola malla, el `Gitterfuellung` de `2DPoisson/`
  (círculo de 20 mm, h = 50 µm), copiada a mano en cada carpeta de prueba.
- **12-10:** `make_meshes.sh` y `BlaBla.gdf` parametrizado con `-DA=… -DH=…`. Se
  generan `circ20_50` (idéntica byte a byte a la original) y `circ20_70`.
- **12-16:** `make_meshes2.sh` reemplaza a `make_meshes.sh` (borrado) y después se
  renombra a `make_meshes.sh`: un solo script
  para `circ:A:H` y `rect:a:b:H`. `BlaBla.gdf` pasa a llamarse `circ.gdf` y aparece
  `rect.gdf`. Cada malla lleva `params.json` (tipo y medidas) y se verifica al
  generarse. Primera malla rectangular, `rect40x20_500`, con el GdfidL real: paredes
  exactas. Prueba del pipeline sobre ella: problemas de esquinas y de normalización.
- **12-16/17:** mallas rectangulares con h = 50 µm y b = 20 mm: `rect30x20_50`,
  `rect40x20_50`, `rect60x20_50` y `rect80x20_50` (w/h = 1.5, 2, 3, 4). Se verifica
  que el vacío está centrado y que φ1 es simétrico en x hasta ~10⁻¹⁰.
