# Historial del proyecto (para la presentación final)

Cronología de cómo avanzó el proyecto. Fuentes: el log de git, las notas de `notes/`
y `Conversation_Claude_2026-12-04.pdf`. Antes del 2026-12-04, lo único que hay son
los mensajes de commit y los archivos de cada commit, así que esas entradas son más
escuetas. El detalle técnico de cada frente está en su nota. Esta es la vista general.

## Cronología

### 2026-11-25 a 2026-12-01: punto de partida y paso a Python
- **11-25** (`clean`): primer commit. Contiene el solver Fortran 2D de Bruns
  (`2DPoisson/`), un postproceso en Fortran (`Derivatives.f90`, `FileTools.f90`) y
  carpetas de prueba con el círculo de 20 mm (`circular20mm*`).
- **11-30:** se corrige un error en `BuildPoissonAndSolve`.
- **12-01** (`first pass to get rid of fortran`, `Clean up and switch to Python`): el
  postproceso Fortran pasa a `FortranOldModule/` y nace `YokoyaCoefficients.py`.
  **Decisión:** el solver sigue en Fortran y todo el análisis pasa a Python.

### 2026-12-02: lectura de la grilla y de la pared
- Aparecen `ReadPhi`, `ReadGrid` (port de `MakeMaterial`), `NodeMasks`, `gradient`
  (diferencias que nunca usan nodos de metal profundo) y `WallLoops`, que recorre la
  pared como polígonos cerrados con el vacío a la izquierda
  (`General Boundary obtained`).
- `TestingBrun.ipynb` (`Test for Bruns code`): primeras pruebas del solver.

### 2026-12-04: revisión del método con Claude (ver el PDF)
- Se confirma el formalismo: G_D = g_s + φ1, D = ∂G_D/∂n en la pared, eqs. 46–48 de
  Günzel.
- **Errores que se encontraron:**
  - `circular20mmFSGF0_1` estaba resuelto con rs = (0, 1 mm), pero el notebook usaba
    rs = 0. El chequeo del valor medio no lo podía detectar, porque el promedio de
    ln|a·e^{iθ} − rs| sobre el círculo es ln a para cualquier rs.
  - Índices transpuestos: `loops` daba (i, j) y `Phi` se indexa [j, i].
  - 940 de los 3200 vértices de la pared eran de metal profundo.
- **Problema detectado:** el staircase mide 8a en lugar de 2πa, así que la longitud
  de arco y las normales no pueden salir directo de la escalera.
- **Derivadas respecto de rs:** se propuso derivar la condición de borde. Por
  linealidad, resolver con BC = ∂ⁿf/∂rsⁿ da ∂ⁿφ1/∂rsⁿ. Quedó como
  `SpecifyPhiAtxy.f90.claude` y después se puso en pausa (ver 12-10).
- **Normales:** búsqueda bibliográfica (level set con scikit-fmm, marching squares,
  geometría digital, Shortley-Weller). Se recomendó el level set.
- **Regla de trabajo:** Claude no modifica archivos sin un OK explícito.

### 2026-12-08: primeras derivadas normales (`Normal Derivatives v1`)
- `node_flux` (el flujo de G por nodo de pared) y `smooth_closed_contour` (B-spline
  periódico que suaviza el staircase).
- Las dos se abandonaron después: quedaron comentadas en la librería.

### 2026-12-09: estructura (`finally some structure`)
- Nace `YC/` como lugar único de la librería. Las carpetas de prueba viejas pasan a
  `rs00/` (rs = 0) y `rs01/` (rs = (0, 1 mm)), y lo demás va a `trash/`.
- `SpecifyPhiAtxy.f90` (versión del usuario) lee rs de `SourceData`: **ya no hay que
  recompilar para cambiar rs.** El binario queda en `bin/a.out`.
- `YC/main_estructura.txt`: primer diseño del pipeline.

### 2026-12-10: mallas, pipeline y el método de la derivada normal
- **Mallas:** `make_meshes.sh` corre GdfidL con `-DA=… -DH=…` y genera
  `meshes/circ20_50` (h = 50 µm) y `meshes/circ20_70` (h = 70 µm).
- **Corridas:** `runs/<malla>/rs_<xs>_<ys>/`, con symlinks a la malla y `SourceData`.
- **Normales y arco:** `ContourField` reemplaza al B-spline. La tangente sale de un
  stencil ancho (m = 20) y ds se proyecta sobre la tangente. Así la longitud da 2πa
  (Σds/2πa = 0.99963) en lugar de 8a.
- **D en el nodo de pared no sirve:** Y_long = 0.836, y ⟨D(0)⟩ = −7.10 contra −7.96
  exacto (un 11 % de error, por la capa límite del staircase).
- **Dipolar:** se acuerda con el supervisor la aproximación lineal en rs,
  Y_dip ≈ (πa³/|rs|²) Σ ds (D(rs) − D(0))². La derivada en la BC queda en pausa.
  - Con D en el nodo de pared y el D(0) **analítico**, Y_dip = 11.06: el error del
    staircase se amplifica por 1/rs².
  - Con el D(0) **numérico** de la misma malla, Y_dip = 0.651.
- **El método que funciona: extrapolar desde adentro.** Se evalúa n̂·∇G_D a 3h–8h de
  la pared, sobre la normal, y se extrapola a la pared con una recta.
  Y_long = 0.996 e Y_dip = 1.0001 (exacto 1.0025).
- Se crean `CLAUDE.md` y `notes/`.

### 2026-12-11: el método pasa a la librería
- `NormalDerivative` en `YokoyaCoefficients.py`, que reproduce Y_long = 0.99639 e
  Y_dip = 1.00007 en circ20_50.
- Se prueba ajustar contra la profundidad real del nodo redondeado en lugar de j·h.
  No mejora (0.99574 / 0.99941): el redondeo no es lo que limita la precisión.
- Se define la clase `Mesh` en `main.py`.

### 2026-12-15: método final y pipeline completo
- **Variante final del método** (`ExtrapolateDerivative`):
  - Se extrapolan las **componentes** de ∇φ1, por separado, y se proyectan después.
    Por linealidad da exactamente lo mismo (diferencia de 3·10⁻¹⁶).
  - g_s se suma **exacto** en la pared en vez de extrapolarlo (diferencia ≲ 0.2 % de |D|).
  - La abscisa es la profundidad real.
- **Diagnóstico de dónde está el error:** con rs = 0, ∂ₙφ1 tendría que ser 0 exacto
  (φ1 es constante). Extrapolado da 0.0086 ± 0.168. Toda la dispersión de ~2 % de D
  viene del ∇φ1 numérico cerca del staircase, no de la extrapolación. La componente
  tangencial t̂·∇G_D (tendría que ser 0) da 0 ± 0.22.
- **Pipeline:** clases `Mesh` y `Run`, y `yc.Y_long` / `yc.Y_dip`. `python main.py`
  corre todo y escribe `results/<malla>/results.txt`. `a.out` se mueve a
  `YC/bin/a.out`. Aparece `PlotTools.py`, y `main()` guarda una figura del campo por
  corrida en `results/<malla>/`. Se borran las carpetas de prueba viejas `rs00/` y
  `rs01/`.
- **D no se cachea:** recalcularlo desde `PhiData` tarda < 0.2 s, y un caché
  quedaría desactualizado al cambiar los parámetros del método.
- **Resultados:** ver la tabla de abajo. Y_dip,x = Y_dip,y exacto, porque la malla
  es simétrica ante x ↔ y: φ(1, 0) = φ(0, 1)ᵀ hasta 2·10⁻¹⁵.

## Evolución de los resultados (círculo, a = 20 mm, rs = 1 mm)

Exactos: Y_long = 1, Y_dip = 1/(1 − q²) = 1.00251.

| Fecha | Método para D | Malla | Y_long | Y_dip |
|---|---|---|---|---|
| 12-10 | gradiente en el nodo de pared, D(0) analítico | circ20_50 | 0.836 | 11.06 |
| 12-10 | gradiente en el nodo de pared, D(0) numérico | circ20_50 | 0.836 | 0.651 |
| 12-10 | extrapolación de n̂·∇G_D (3h–8h) | circ20_50 | 0.996 | 1.0001 |
| 12-11 | ídem, en la librería (abscisa j·h) | circ20_50 | 0.99639 | 1.00007 |
| 12-11 | ídem, abscisa real | circ20_50 | 0.99574 | 0.99941 |
| 12-15 | solo φ1 extrapolado + g_s exacto (abscisa j·h) | circ20_50 | 0.99616 | 1.00001 |
| 12-15 | **final:** componentes de ∇φ1, abscisa real, g_s exacto | circ20_50 | **0.99610** | **0.99995** |
| 12-15 | final | circ20_70 | 0.99544 | 0.99976 |

## Ideas probadas y descartadas (o en pausa)

| Idea | Qué pasó |
|---|---|
| Postproceso en Fortran | Reemplazado por Python (12-01). |
| Longitud de arco del staircase sin proyectar | Da 8a = 1.273·2πa. Reemplazada por ds proyectado (12-10). |
| B-spline periódico para suavizar la pared | Reemplazado por la tangente con stencil ancho (12-10). |
| Level set / signed distance (scikit-fmm) | Recomendado el 12-04, no hizo falta. |
| Flujo por nodo (`node_flux`) | Abandonado. |
| D en el nodo de pared | Capa límite del staircase: 11 % de error en D (12-10). |
| D(0) analítico en Y_dip | El error del staircase se amplifica por 1/rs²: 11.06 (12-10). |
| BC con derivadas respecto de rs en el solver | En pausa por la aproximación lineal (12-10). Puede servir para Y_quad. |
| Cachear D en `Dn.npy` | Descartado (12-15): no ahorra tiempo y queda desactualizado. |

## Pendiente (al 2026-12-15)

- Convergencia en h con más mallas (Richardson).
- Sensibilidad a `DEPTHS` y a `M_STENCIL`.
- Y_quad.
- Geometrías no circulares (elipse, rectángulo, cámara plana: valores de Yokoya).
