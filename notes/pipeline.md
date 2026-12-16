# Pipeline (`YC/main.py`)

Objetivo: volver a correr todo (solver + coeficientes) para varias mallas y varios
rs con un solo `python main.py`. GdfidL queda afuera; ver `meshgen.md`.

## Diseño acordado

- **Configuración arriba, en MAYÚSCULAS.** Incluye `RUNS = {"circ20_50": [rs, ...], ...}`,
  un dict con la lista de rs de cada malla. rs = (0, 0) tiene que estar siempre.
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
  corridas.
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
- **Coeficientes:** `yc.Y_long(v0, A)` e `yc.Y_dip(v, v0, A)`. `Y_dip` hace
  `assert v.mesh is v0.mesh`.
- **Por malla, dentro de `main()`:** corre rs = (0, 0) (no está en `RUNS`, se agrega
  siempre) y después cada rs de `RUNS[malla]`. Escribe `results/<malla>/results.txt`:
  `Y_long = ...`, después un encabezado `xs [mm]\tys [mm]\tY_dip` y una fila por rs.
  Se hace una carpeta por malla para guardar figuras ahí más adelante.
- **Gráficos (`PlotTools.py`):** `mask_field` y `plot_field(v, ax=None)`, que
  devuelve `ax` y no llama a `show`. `main.py` hace `import PlotTools as pt` y por
  cada corrida guarda `results/<malla>/Field_<run_name>.png` y cierra la figura
  (`plt.close`). Con `python main.py` usa el backend `Agg`. `PlotTools` no importa
  `main`, para evitar un import circular.
- **`main()` + `if __name__ == "__main__": main()`.** Así `test.ipynb` puede hacer
  `import main` sin disparar el barrido.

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

## Pendiente

1. Estudio de convergencia en h con varias mallas (Richardson). Con 50 y 70 µm,
   Y_long mejora al refinar (0.99544 → 0.99610).
2. Sensibilidad a `DEPTHS` y a `M_STENCIL`.
3. Y_quad (ver `dipolar-cuadrupolar.md`).
4. `A` es global: con geometrías no circulares tiene que pasar a ser por malla.
5. Opcional: columna con el valor exacto del círculo en `results.txt`.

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

