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
| `YC/` | Pipeline en Python: `main.py` (clases `Mesh` y `Run`, `main()`, bloques de `RUNS` predefinidos para descomentar), `YokoyaCoefficients.py` (librería), `PlotTools.py` (gráficos), notebooks `test.ipynb`, `circ.ipynb` y `rect.ipynb`. `python main.py` corre todo. |
| `YC/bin/a.out` | El binario que usa el pipeline (`EXE`). Solo con la función de Green (ver `notes/solver-fortran.md`). |
| `YC/meshgen/` | `make_meshes.sh` (GdfidL → mallas, `circ:A:H` y `rect:a:b:H`), `circ.gdf`, `rect.gdf`, `EpsData`, `ChargeData`. |
| `YC/meshes/circ<A mm>_<H µm>/`, `YC/meshes/rect<a mm>x<b mm>_<H µm>/` | Una malla por geometría y paso: `Gitterfuellung`, `EpsData`, `ChargeData`, `gdfidl.log`, `params.json` (tipo y medidas en metros). |
| `YC/meshes/` (hoy) | `circ20_50`, `circ20_70`, `rect30x20_50`, `rect40x20_50`, `rect60x20_50`, `rect80x20_50`. |
| `YC/runs/<barrido>/<malla>/rs_<xs>_<ys>/` | Una corrida de `a.out` por rs (symlinks a la malla, `SourceData`, `PhiData`). `<barrido>` = `swipe` (`RUNS_DIR`) o `swipe_b`. `runs/circ20_*/` son las del 12-15. |
| `YC/results/<barrido>/<malla>/` | Salida de `main()`: `results.txt` (`Y_long = …`, después `xs [mm]  ys [mm]  [asp ratio]  Y_dip`) y `Figures_[<run_name>]/Field_<run_name>.png`. `results/swipe_b/results.txt` junta todas las mallas del barrido en relación de aspecto. |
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
  izquierda, así que la normal saliente es n̂ = (t_y, −t_x). El vacío no está
  centrado en el array: en `rect40x20_50` el espejo en x es i ↔ 902 − i, no `[::-1]`.
- **Normalización (escala a):** una sola para todos los factores, el radio de la
  cámara redonda de referencia. Círculo: A. Rectángulo: la semi-apertura vertical
  b/2 (Yokoya, PAC 1993); `analyze_mesh` usa `min(a, b)/2` desde `params.json`.
- Tangente con stencil ancho (m = 20) y ds = |Δr_k · t̂_k| proyectado. Sin proyectar,
  el staircase mide 8a = 1.273·2πa.
- Y_long = 2πa ∮ ds D(s; 0)².
- Y_dip (aproximación lineal en rs, acordada con el supervisor):
  Y_dip ≈ (πa³/|rs|²) Σ_k ds_k (D_k(rs) − D_k(0))².
  Restar nodo a nodo con el D(0) **numérico** de la misma malla.
- Y_quad: pendiente. Camino propuesto: un solve extra con BC = D(s; 0) en la pared
  (extensión armónica H), Y_quad,y = −πa³·∂²_y H(0), e Y_quad,x = −Y_quad,y en
  cualquier geometría. Ver `notes/dipolar-cuadrupolar.md`.
- Chequeos sin solución exacta (cualquier geometría): ∮h·D(s; rs) ds = −h(rs) para
  h armónica (h = 1 da Gauss, ∮D = −1), D < 0 y reciprocidad φ1_0(rs) = φ1_rs(0).

## Valores de referencia (círculo, a = 20 mm; h = 50 µm salvo que se indique otra cosa)

- Exactos: D(0) = −1/(2πa); Y_long = 1; Y_dip,aprox = 1/(1 − q²) con q = |rs|/a;
  Y_quad = 0; φ1(0) = (1/2π)·ln a = −0.622618 (el solver da −0.622726).
- D en el nodo de pared: Y_long = 0.836 e Y_dip = 0.651. Con D(0) analítico,
  Y_dip = 11.06: ese método no sirve.
- Método actual (extrapolación desde 3h–8h, 2026-12-15), rs = 1 mm (exacto 1.00251):
  circ20_50: Y_long = 0.99610, Y_dip = 0.99995. circ20_70: Y_long = 0.99544,
  Y_dip = 0.99976. Y_dip,x = Y_dip,y porque la malla es simétrica ante x ↔ y.
  Ver `notes/derivada-normal.md`. La evolución completa está en `notes/historial.md`.
- El 0.99995 es una compensación: el barrido en rs da un error de **−0.255 %
  constante** en Y_dip (y −0.39 % en Y_long, por un déficit de carga del 0.24 %).

## Valores de referencia (rectángulo w × h, b = h/2 = 10 mm, h_malla = 50 µm)

- Exactos: series en sech²/csch² (`notes/dipolar-cuadrupolar.md`), con referencia
  también a rs finito. Placas paralelas: Y_long = 1, Y_dip,x = π²/24 = 0.41123,
  Y_dip,y = π²/12 = 0.82247, Y_quad,y = −Y_quad,x = π²/24. Cuadrado: Y_long = 1,
  Y_dip,x = Y_dip,y = 0.85940.
- w/h = 2 (`rect40x20_50`), rs = 1 mm: Y_long = 0.97630 (exacto 0.97662),
  Y_dip,x = 0.39906 (0.39957 a rs finito; 0.40064 a rs → 0), Y_dip,y = 0.83086
  (0.83143 a rs finito; 0.82232 a rs → 0). Errores a rs finito: −0.07 % (y),
  −0.11 % a −0.16 % (x) en las cuatro relaciones de aspecto.
- A rs = 1 mm la corrección finita es ~1 %, porque q = rs/b = 0.1: para dar
  Y_dip(rs → 0) hay que extrapolar en rs² o comparar con la serie a rs finito.

## Notas por frente (`notes/`)

Cada nota tiene al final una sección "Historial" con fechas. Al cerrar un tema,
actualizar el estado y agregar la entrada al historial de la nota y a `historial.md`.

- `historial.md`: cronología general del proyecto, evolución de los resultados y
  las ideas descartadas. El usuario la va a usar para la presentación final.
- `pipeline.md`: estado de `YC/main.py`, `PlotTools.py` y los notebooks (cacheo
  del kernel, `main.X = ...` para cambiar constantes de módulo, asimetría de
  `streamplot`).
- `derivada-normal.md`: cómo calcular D_k bien (staircase, extrapolación, normales,
  chequeos físicos).
- `dipolar-cuadrupolar.md`: física de los coeficientes transversales,
  normalización, identidades exactas y series del rectángulo.
- `meshgen.md`: GdfidL, `make_meshes.sh`, `circ.gdf` / `rect.gdf` y `params.json`.
- `solver-fortran.md`: `SpecifyPhiAtxy`, `SourceData` y la versión con condiciones de borde en derivadas.
