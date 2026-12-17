# Pipeline (`YC/main.py`)

Objetivo: volver a correr todo (solver + coeficientes) para varias mallas y varios
rs con un solo `python main.py`. GdfidL queda afuera; ver `meshgen.md`.

## Diseño acordado

- **Configuración arriba, en MAYÚSCULAS.** Incluye `RUNS = {"circ20_50": [rs, ...], ...}`,
  un dict con la lista de rs de cada malla. rs = (0, 0) tiene que estar siempre.
  Desde el 12-16 `RUNS_DIR = runs/swipe` y `RESULTS_DIR = results/swipe`, y hay
  bloques de `RUNS` predefinidos y comentados (circular, barrido en rs del círculo,
  rectangular, barrido en relación de aspecto).
- **`run_name(rs)`:** `f"rs_{xs*1e3:+.3f}_{ys*1e3:+.3f}"`, en mm con signo. Le suma
  `+ 0.0` a cada coordenada para que `-0.0` no genere una carpeta distinta.
- **`prepare_run(mesh_dir, rs)`:** crea `runs/<malla>/<run_name>/`, pone symlinks a
  los archivos de la malla y escribe `SourceData` **solo si cambió**, para no romper
  la regla de fechas de `solve`.
- **`solve(run_dir)`:** corre `YC/bin/a.out` (`EXE`) con `cwd=run_dir` si `PhiData` no existe o
  es más viejo que `SourceData`. Después borra `Material.mtv` y `Potential.mtv` con
  `missing_ok=True`.
- **Geometría, una vez por malla (`analyze_mesh`):** `ReadGrid`, `NodeMasks`,
  `WallLoops`, coordenadas de pared y `ContourField` (nx, ny, ds). No depende de rs
  ni de `PhiData`. Así se garantiza que el nodo k sea el mismo punto en todas las
  corridas. Desde el 12-16 lee `params.json` y guarda en `Mesh` la escala de
  normalización `a` (círculo: `A`; rectángulo: `min(a, b)/2`, ver
  `dipolar-cuadrupolar.md`) y `aspect_ratio = |a − b|/(a + b)` (None en el círculo).
  Reemplaza a la función `obtain_param` del 12-16, que tenía tres errores: clave
  `'a'` en vez de `'A'` para el círculo, `p['rect']` en vez de
  `p['kind'] == 'rect'` y una llamada sin `rs`. Además normalizaba con el lado
  completo y por dirección de rs.
- **Por corrida (`analyze_potential`):** lee `PhiData`, calcula D_k y lo devuelve.
  **D no se cachea** (decidido el 2026-12-15): recalcular desde `PhiData` tarda menos
  de 0.2 s (`ReadPhi` 0.14 s; gradiente + extrapolación 0.02 s en circ20_50), y un
  `Dn.npy` quedaría desactualizado sin aviso al cambiar `DEPTHS`, `M_STENCIL` o el
  método. Si la lectura se vuelve lenta (mallas finas), cachear `phi.npy` (el dato
  crudo, independiente del método) y no D.
- **Clases (`Mesh`, `Run`):** `analyze_mesh` devuelve un `Mesh`. `analyze_potential`
  lee rs de `SourceData` y `PhiData` y devuelve un `Run(mesh, rs, phi)`, que en
  `__post_init__` calcula ∇φ1, lo extrapola a la pared (`yc.ExtrapolateDerivative`,
  componente a componente, abscisa real) y arma D = n̂·(∇φ1 + ∇g_s), con g_s exacto
  en r_k. Propiedades: `Gx_s`, `Gy_s` (∇G_D en la pared) y `dphi_dn`.
- **Coeficientes:** `yc.Y_long(v0, m.a)` e `yc.Y_dip(v, v0, m.a)`. `Y_dip` hace
  `assert v.mesh is v0.mesh`.
- **Por malla, dentro de `main()`:** corre rs = (0, 0) (no está en `RUNS`, se agrega
  siempre) y después cada rs de `RUNS[malla]`. Escribe
  `results/swipe/<malla>/results.txt`: `Y_long = ...`, después un encabezado
  `xs [mm]\tys [mm]\tY_dip` (con columna `asp ratio` si es rectángulo) y una fila
  por rs.
- **Gráficos (`PlotTools.py`):** `mask_field` y `plot_field(v, ax=None)`, que
  devuelve `ax` y no llama a `show`. `main.py` hace `import PlotTools as pt` y por
  cada corrida guarda `results/swipe/<malla>/Figures_[<run_name>]/Field_<run_name>.png`
  y cierra la figura (`plt.close`). Con `python main.py` usa el backend `Agg`.
  `PlotTools` no importa `main`, para evitar un import circular.
  - `plot_field` grafica φ1 (contornos) y −∇φ1 (`streamplot`), no el campo total.
  - **La asimetría izquierda/derecha** de las líneas en las corridas con offset
    vertical **es del graficador**, no de la física. φ1 es simétrico en x hasta
    ~10⁻¹⁰ (verificado el 12-16 en rect40x20_50, con el espejo i ↔ 902 − i).
    `streamplot` siembra en espiral desde la esquina inferior izquierda y descarta
    semillas en celdas ya ocupadas (grilla de 30·density celdas por eje), y cerca
    del punto de ensilladura de φ1, debajo de la fuente, una semilla apenas corrida
    cambia el lado al que dobla la línea. Arreglos posibles: `start_points`
    simétricos ((x, y) y (−x, y)), o líneas del campo total −∇G_D sembradas en un
    círculo chico alrededor de rs con ángulos simétricos.
- **`main()` + `if __name__ == "__main__": main()`.** Así los notebooks pueden hacer
  `import main` sin disparar el barrido.
- **Notebooks** (`circ.ipynb`, `rect.ipynb`, `test.ipynb`):
  - `from main import *` lee `main.py` **una sola vez por kernel**. Si se edita
    `main.py` con el notebook abierto, el kernel sigue con la versión vieja hasta
    hacer Restart (o usar `%load_ext autoreload` + `%autoreload 2`; para constantes
    de módulo, mejor Restart). El 12-17 eso hizo que `rect.ipynb` creara
    `runs/rect40x20_50/` (el `RUNS_DIR` viejo, sin `swipe`) y volviera a resolver.
    La lógica de `solve` estaba bien: en esa carpeta no había `PhiData`.
  - **Constantes de módulo desde el notebook:** hay que asignarlas en el módulo,
    `import main; main.RUNS_DIR = ...; main.RUNS = {...}`. Con `from main import *`,
    `RUNS_DIR = ...` solo reasigna el nombre del notebook, y las funciones siguen
    leyendo los globales de `main`. Modificar en el lugar un objeto mutable
    (`RUNS["x"] = ...`) sí se ve desde los dos lados. Alternativa en el código:
    pasar `runs_dir=None` como argumento con valor por defecto.
  - Al comparar simetrías en x, el espejo del vacío no es `P[:, ::-1]`: la grilla
    tiene un plano de más del lado negativo y el centro del vacío cae en el índice
    451 de 901 (rect40x20_50). Con `::-1` aparece una asimetría falsa de ~10⁻³.

## Estado al 2026-12-15

- `python main.py` anda de punta a punta. Resultados (`DEPTHS = range(3, 9)`, m = 20):

  | malla | Y_long | Y_dip (0, 1 mm) | Y_dip (1 mm, 0) |
  |---|---|---|---|
  | circ20_50 | 0.9961000553 | 0.9999507245 | 0.9999507245 |
  | circ20_70 | 0.9954438903 | 0.9997645025 | 0.9997645025 |

  Exactos: 1 y 1/(1 − q²) = 1.00251. Y_dip es idéntico en x e y porque la malla es
  simétrica ante x ↔ y: φ(1, 0) = φ(0, 1)ᵀ hasta 2·10⁻¹⁵ (verificado).
- `a.out` se movió a `YC/bin/a.out` (mismo md5).
- Gráficos en `YC/PlotTools.py`. `main()` guarda un `Field_<run_name>.png` por corrida.
- Se borraron las carpetas de prueba viejas `rs00/` y `rs01/`.

## Estado al 2026-12-17

- **Corridas** en `runs/swipe/` y `runs/swipe_b/`, resultados en `results/swipe/` y
  `results/swipe_b/`:
  - `results/swipe/circ20_50`: barrido en rs = (0, y_s), 9 valores de 0.278 a
    2.5 mm.
  - `results/swipe/rect40x20_50`: rs = (0, 1), (0, 2), (1, 0) y (2, 0) mm.
  - `results/swipe_b/`: rect30x20_50, rect40x20_50, rect60x20_50 y rect80x20_50,
    con rs = (0, 1) y (1, 0) mm, más un `results.txt` general con todas las mallas
    (`asp rat  xs  ys  Y_long  Y_dip`).
  - Las carpetas viejas `runs/circ20_50`, `runs/circ20_70` y
    `results/circ20_50`, `results/circ20_70` son las del 12-15.
- Resultados y comparación con las series exactas: ver `dipolar-cuadrupolar.md` y
  `derivada-normal.md`. Resumen: rectángulos a < 0.2 % del exacto, círculo −0.26 %
  en Y_dip y −0.39 % en Y_long.
- **Cosas a revisar en `main.py`** (tal como estaba en disco el 12-17):
  - Todos los bloques de `RUNS` están comentados: `python main.py` tira
    `NameError: RUNS`. Hay que descomentar uno.
  - En el `results.txt` general de `swipe_b`, xs e ys están en metros (0.001), no en
    mm: la línea comentada que lo arma usa `v.rs[0]` sin `*1e3`.
  - En `analyze_mesh`, la rama de geometría desconocida no define `aspect_ratio`, así
    que fallaría al construir `Mesh`.

## Pendiente

1. Estudio de convergencia en h con varias mallas (Richardson). Con 50 y 70 µm,
   Y_long mejora al refinar (0.99544 → 0.99610).
2. Sensibilidad a `DEPTHS` y a `M_STENCIL`.
3. Y_quad (ver `dipolar-cuadrupolar.md`).
4. Opcional: columna con el valor exacto (círculo o serie del rectángulo) en
   `results.txt`.
5. Opcional: `start_points` simétricos en `plot_field`.

## Historial

- **12-09:** primer diseño (`YC/main_estructura.txt`) y primer `main.py`.
- **12-10:** diseño acordado (arriba): `RUNS`, `run_name`, `prepare_run`, `solve`,
  `analyze_mesh`, `analyze_potential`. Corridas en `runs/<malla>/rs_<xs>_<ys>/`.
- **12-11:** clase `Mesh` (dataclass con `__post_init__`).
- **12-15:**
  - Clase `Run`. `analyze_potential` lee rs de `SourceData` y devuelve un `Run`.
  - `yc.Y_long` e `yc.Y_dip` pasan a la librería.
  - `main()` completo, con resultados en `results/<malla>/results.txt`.
  - Se decide no cachear D.
  - `a.out` pasa a `YC/bin/`. Aparece `PlotTools.py`.
  - Primera corrida completa de las dos mallas.
- **12-16:**
  - `Mesh.theta_s` corregido a `atan2(y_s, x_s)`.
  - `obtain_param` (revisada: tres errores y normalización mal) y después la
    normalización por malla desde `params.json` dentro de `analyze_mesh`.
  - `RUNS_DIR`/`RESULTS_DIR` pasan a `swipe`. Figuras en `Figures_[<run_name>]/`.
  - Barrido en rs del círculo y primeras corridas del rectángulo.
  - La asimetría de las figuras se identifica como un artefacto de `streamplot`.
- **12-17:**
  - Barrido en relación de aspecto (`swipe_b`, columna `asp ratio`).
  - Notebooks: el kernel cachea `main` y las constantes de módulo se cambian con
    `main.X = ...`.

