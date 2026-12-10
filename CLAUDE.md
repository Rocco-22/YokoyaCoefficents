# YokoyaCoefficients

Cálculo de los factores de Yokoya (longitudinal, dipolar, cuadrupolar) de cámaras
de vacío con sección transversal arbitraria. Se usa el formalismo de T. F. Günzel
(nota de ALBA, `ResistiveWallDirichlet.pdf`, eqs. 46–48) y el potencial que calcula
el solver Fortran de `2DPoisson/`.

## Reglas de trabajo

- **No modificar archivos del usuario sin un OK explícito para ese archivo.** Ante
  "fijate / chequeá / ¿está bien?", revisar sin tocar nada y describir la corrección.
  Lo que se pida escribir va en archivos nuevos, sin pisar nada.
- El usuario escribe su propio código. Quiere revisiones, esqueletos, fuentes y
  chequeos numéricos. Responder en castellano rioplatense y de forma concisa.
- Si lo que hay en disco no coincide con lo que describe, puede que no haya guardado.
  Avisarle.
- Las pruebas que corren cosas se hacen sobre copias en el scratchpad.
- El estado detallado de cada frente está en `notes/`. Leer la nota que corresponda
  antes de seguir con un tema y actualizarla al cerrarlo.

## Estructura

| Ruta | Qué es |
|---|---|
| `2DPoisson/` | Solver Fortran (Bruns). `make a.out` con Intel `ifx` (`/opt/intel/oneapi/compiler/2026.2/bin/ifx`, no está en el PATH). |
| `bin/a.out` | El binario que usa el pipeline. Solo con la función de Green (ver `notes/solver-fortran.md`). |
| `YC/` | Pipeline en Python: `main.py`, `YokoyaCoefficients.py` (librería), `test.ipynb`. |
| `YC/meshgen/` | `BlaBla.gdf`, `EpsData`, `ChargeData` y `make_meshes.sh` (GdfidL → mallas). |
| `YC/meshes/circ<A mm>_<H µm>/` | Una malla por geometría y paso: `Gitterfuellung`, `EpsData`, `ChargeData`, `gdfidl.log`. |
| `YC/runs/<malla>/rs_<xs>_<ys>/` | Una corrida de `a.out` por rs (symlinks a la malla, `SourceData`, `PhiData`). |
| `rs00/`, `rs01/` | Carpetas de prueba viejas. `rs00/input/PhiData` es rs = (0, 0) y `rs01/input/PhiData` es rs = (0, +1 mm) (verificado). El notebook de `rs01` calcula Y_dip. |
| `FortranOldModule/`, `trash/` | Material viejo. |

## Solver (`a.out`)

- Lee del directorio actual `Gitterfuellung`, `EpsData`, `ChargeData` (0 cargas) y
  `SourceData` (`xs ys` en metros, solo la primera línea).
- Escribe `PhiData`, que es φ1, y `Potential.mtv` y `Material.mtv` (~190 MB, borrarlos).
- φ1 cumple Laplace con φ1 = (1/2π)·ln|r − rs| en los nodos adyacentes a metal.
  Los nodos de metal profundo quedan en 0.

## Física y convenciones (no cambiarlas sin avisar)

- G_D = g_s + φ1, con g_s = −(1/2π)·ln|r − rs|.
- En `YokoyaCoefficients.py`, `FSGF(X, Y, rs)` = (1/2π)·ln|r − rs| = −g_s y
  `dG(X, Y, rs)` = ∇FSGF = −∇g_s.
- D_k = ∂G_D/∂n en el nodo de pared k = n̂·∇φ1 − n̂·dG = n̂·∇φ1 + n̂·∇g_s.
- Indexado: `Phi[j, i]`. Las coordenadas de `PhiData` son `Xp[:-1]` y `Yp[:-1]` de
  `ReadGrid`. `WallLoops` devuelve nodos (j, i) recorridos con el vacío a la
  izquierda, así que la normal saliente es n̂ = (t_y, −t_x).
- Tangente con stencil ancho (m = 20) y ds = |Δr_k · t̂_k| proyectado. Sin proyectar,
  el staircase mide 8a = 1.273·2πa.
- Y_long = 2πa ∮ ds D(s; 0)².
- Y_dip (aproximación lineal en rs, acordada con el supervisor):
  Y_dip ≈ (πa³/|rs|²) Σ_k ds_k (D_k(rs) − D_k(0))².
  Restar nodo a nodo con el D(0) **numérico** de la misma malla.
- Y_quad: necesita el término de segundo orden en rs. Pendiente.

## Valores de referencia (círculo, a = 20 mm, h = 50 µm)

- Exactos: D(0) = −1/(2πa); Y_long = 1; Y_dip,aprox = 1/(1 − q²) con q = |rs|/a;
  Y_quad = 0; φ1(0) = (1/2π)·ln a = −0.622618 (el solver da −0.622726).
- D en el nodo de pared: Y_long = 0.836 e Y_dip = 0.651. Con D(0) analítico,
  Y_dip = 11.06: ese método no sirve.
- D extrapolado desde adentro (3h–8h → 0): Y_long = 0.996 e Y_dip = 1.0001
  (exacto 1.0025 para rs = 1 mm). Ver `notes/derivada-normal.md`.

## Notas por frente (`notes/`)

- `pipeline.md`: estado de `YC/main.py`.
- `derivada-normal.md`: cómo calcular D_k bien (staircase, extrapolación).
- `dipolar-cuadrupolar.md`: física de los coeficientes transversales.
- `meshgen.md`: GdfidL y `make_meshes.sh`.
- `solver-fortran.md`: `SpecifyPhiAtxy`, `SourceData` y la versión con condiciones de borde en derivadas.
