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
| `YC/` | Pipeline en Python: `main.py` (clases `Mesh` y `Run`, `main()`), `YokoyaCoefficients.py` (librería), `PlotTools.py` (gráficos), `test.ipynb`. `python main.py` corre todo. |
| `YC/bin/a.out` | El binario que usa el pipeline (`EXE`). Solo con la función de Green (ver `notes/solver-fortran.md`). |
| `YC/meshgen/` | `make_meshes.sh` (GdfidL → mallas, `circ:A:H` y `rect:a:b:H`), `circ.gdf`, `rect.gdf`, `EpsData`, `ChargeData`. |
| `YC/meshes/circ<A mm>_<H µm>/`, `YC/meshes/rect<a mm>x<b mm>_<H µm>/` | Una malla por geometría y paso: `Gitterfuellung`, `EpsData`, `ChargeData`, `gdfidl.log`, `params.json` (tipo y medidas en metros). |
| `YC/runs/<malla>/rs_<xs>_<ys>/` | Una corrida de `a.out` por rs (symlinks a la malla, `SourceData`, `PhiData`). |
| `YC/results/<malla>/` | Salida de `main()`: `results.txt` (`Y_long = …`, después `xs [mm]  ys [mm]  Y_dip`) y `Field_<run_name>.png`. |
| `FortranOldModule/`, `trash/` | Material viejo. |
| `Conversation_Claude_2026-12-04.pdf` | Primera sesión con Claude (revisión del método). Fuente de `notes/historial.md`. |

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
  ∇φ1 se extrapola a la pared desde adentro (`yc.ExtrapolateDerivative`, por
  componentes, `DEPTHS = range(3, 9)`) y ∇g_s se suma exacto en r_k (en `Run`).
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

## Valores de referencia (círculo, a = 20 mm; h = 50 µm salvo que se indique otra cosa)

- Exactos: D(0) = −1/(2πa); Y_long = 1; Y_dip,aprox = 1/(1 − q²) con q = |rs|/a;
  Y_quad = 0; φ1(0) = (1/2π)·ln a = −0.622618 (el solver da −0.622726).
- D en el nodo de pared: Y_long = 0.836 e Y_dip = 0.651. Con D(0) analítico,
  Y_dip = 11.06: ese método no sirve.
- Método actual (extrapolación desde 3h–8h, 2026-12-15), rs = 1 mm (exacto 1.00251):
  circ20_50: Y_long = 0.99610, Y_dip = 0.99995. circ20_70: Y_long = 0.99544,
  Y_dip = 0.99976. Y_dip,x = Y_dip,y porque la malla es simétrica ante x ↔ y.
  Ver `notes/derivada-normal.md`. La evolución completa está en `notes/historial.md`.

## Notas por frente (`notes/`)

Cada nota tiene al final una sección "Historial" con fechas. Al cerrar un tema,
actualizar el estado y agregar la entrada al historial de la nota y a `historial.md`.

- `historial.md`: cronología general del proyecto, evolución de los resultados y
  las ideas descartadas. El usuario la va a usar para la presentación final.
- `pipeline.md`: estado de `YC/main.py`.
- `derivada-normal.md`: cómo calcular D_k bien (staircase, extrapolación).
- `dipolar-cuadrupolar.md`: física de los coeficientes transversales.
- `meshgen.md`: GdfidL, `make_meshes.sh`, `circ.gdf` / `rect.gdf` y `params.json`.
- `solver-fortran.md`: `SpecifyPhiAtxy`, `SourceData` y la versión con condiciones de borde en derivadas.
