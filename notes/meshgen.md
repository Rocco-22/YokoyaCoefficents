# Generación de mallas con GdfidL (`YC/meshgen/`)

## Uso

```bash
cd YC/meshgen
./make_meshes.sh 20e-3:50e-6 20e-3:70e-6        # pares A:H en metros
GD1=/ruta/a/gd1 FORCE=1 ./make_meshes.sh ...      # opciones
```

- `gd1` está en la máquina claaccelerators02.
- Para cada par corre `gd1 -DA=<A> -DH=<H> < BlaBla.gdf` en una carpeta temporal
  única (`tmp_<nombre>.XXXXXX`). Copia `Gitterfuellung` y `gdfidl.log`, junto con
  `EpsData` y `ChargeData` de `meshgen/`, a `YC/meshes/circ<A mm>_<H µm>/`, por
  ejemplo `circ20_50`. Después borra la carpeta temporal.
- Si una malla ya existe, la saltea, salvo con `FORCE=1`.

## Detalles

- **`-Dnombre=valor`** equivale a `define(nombre, valor)` en la primera línea del
  input. Por eso `BlaBla.gdf` **no** tiene que definir A ni H: un `define` posterior
  los pisaría. Fuente: tutorial de GdfidL, http://www.gdfidl.de/tutorial-SRRC/node38.html
- En `BlaBla.gdf`: `RAD = A`, `STPSZE = H` y `spacing = STPSZE`. El dominio va de
  −1.05·A a +1.05·A, así que **2.1·A/H tiene que ser entero**. Si no lo es, GdfidL
  ajusta la grilla y el paso deja de ser H; el script avisa. Igual conviene
  verificar h desde `Gitterfuellung` en el pipeline.
- **`-volumeplot`** lanza `gd1.3dplot` en segundo plano, que mantiene abierto
  `gdfidl.log`. En NFS eso hace fallar el `rm -rf` de la carpeta temporal. El script
  ahora solo avisa. Comentar `-volumeplot` evita el problema y también la necesidad
  de un display.
- `FILE` está fijo dentro del `.gdf` (`outfile` y `scratch` compartidos), así que no
  conviene correr varias instancias en paralelo.
- `SIGMA`, `-fdtd` y `-lcharge` no afectan la malla. GdfidL genera la malla con
  `__mdoit` y termina en `end`.
- La malla `circ20_50` generada es idéntica byte a byte al `Gitterfuellung` original
  de `2DPoisson/`.

## Formato de `Gitterfuellung` (lo lee `ReadGrid`)

- Primera línea: `nx ny nz`. Después una línea de comentario.
- Después, una línea por plano: x(0..nx+1), y(0..ny+1) y z(0..nz+1).
- Después, para cada fila, tramos `nPop jMat`: cantidad de celdas seguidas y su
  material (0 = vacío, 4 = metal). El solver usa el plano iz = nz/2.
