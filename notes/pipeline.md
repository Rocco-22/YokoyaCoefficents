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
- **`solve(run_dir)`:** corre `bin/a.out` con `cwd=run_dir` si `PhiData` no existe o
  es más viejo que `SourceData`. Después borra `Material.mtv` y `Potential.mtv` con
  `missing_ok=True`.
- **Geometría, una vez por malla (`analyze_mesh`):** `ReadGrid`, `NodeMasks`,
  `WallLoops`, coordenadas de pared y `ContourField` (nx, ny, ds). No depende de rs
  ni de `PhiData`. Así se garantiza que el nodo k sea el mismo punto en todas las
  corridas.
- **Por corrida (`analyze_potential`):** lee `PhiData`, calcula D_k, lo guarda en
  `run_dir/Dn.npy` y lo devuelve.
- **Por malla (`combine`, falta):** Y_long a partir de D(0), e Y_dip para cada
  rs ≠ 0 (restando D(0) nodo a nodo). Escribe una fila por resultado en
  `results.csv` con pandas, con el valor exacto del círculo al lado.
- **`main()` + `if __name__ == "__main__": main()`.** Así `test.ipynb` puede hacer
  `import main` sin disparar el barrido.

## Estado al 2026-12-10

- Mallas generadas: `meshes/circ20_50` y `meshes/circ20_70`. Corridas preparadas en
  `runs/` para rs = (0, 0), (0, 1 mm) y (1 mm, 0).
- `prepare_run` y `solve` están revisados y bien.
- Cosas vistas en la última lectura, sin revisar a fondo:
  - **`main()`:** usa `main.RUNS` y `main.prepare_run` dentro del propio `main.py`.
    Ahí `main` es la función, no el módulo, así que tiene que ser `RUNS` y
    `prepare_run` a secas. Todavía no llama a `solve` ni a `analyze_*`.
  - **`analyze_mesh`:** mezcla `mesh_dir` y `run_dir` (que es el mismo path). Además,
    `mesh_dir / ...` falla si le llega un string.
  - **`analyze_potential`:** el término `dg_dn` está comentado, así que hoy devuelve
    solo ∂φ1/∂n, no D. No guarda `Dn.npy`.
  - Variables que no se usan: `phi_boundary`, `deep_boundary`, `fixed`, `near`.
  - Falta `import pandas as pd`. `json` sigue sin usarse.
- D todavía sale del gradiente en el nodo de pared. Hay que pasar al método de
  `derivada-normal.md`.

## Pendiente

1. Terminar `analyze_potential`: D completo, `Dn.npy` y `return`.
2. Escribir `combine` y `main()`.
3. ~~Pasar la extrapolación a la librería~~: `yc.NormalDerivative` (2026-12-11). Falta usarla en `analyze_potential`.
4. Estudio de convergencia en h con varias mallas (Richardson).
