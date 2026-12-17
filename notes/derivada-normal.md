# Derivada normal en la pared (D_k = ∂G_D/∂n)

## El problema

La pared es un staircase, el borde de celdas metálicas de la máscara de GdfidL.
El gradiente de φ1 calculado justo en el nodo de pared está contaminado por la capa
límite del escalonado.

- Con D en el nodo de pared: Y_long = 0.836 (exacto 1).
- El D(0) numérico promedia −7.10, contra −1/(2πa) = −7.96 exacto: un error de ~11 %.

## Normales y longitud de arco (resuelto)

- **Tangente con stencil ancho:** t̂_k ∝ (x_{k+m} − x_{k−m}, y_{k+m} − y_{k−m}), con
  m = 20 (`ContourField`, `M_STENCIL` en `main.py`).
- **Normal saliente:** n̂ = (t_y, −t_x), porque `WallLoops` recorre la pared con el
  vacío a la izquierda. La tangente es t̂ = (−n_y, n_x).
- **ds_k = |Δr_k · t̂_k|:** es el paso proyectado sobre la tangente. Sin proyectar,
  el staircase mide 8a en lugar de 2πa. Proyectado, Σds/(2πa) = 0.99963 (circ20_50).
- Antes se evaluaron como alternativas level-set / signed distance (scikit-fmm),
  marching squares, estimadores de geometría digital y Shortley-Weller. No se usan.

### Ruido de las normales (medido el 12-16, circ20_50, contra r̂ exacto)

| m | δθ rms | δθ máx | error rel. de n̂·∇g_s (rms / máx) | Σds/2πa |
|---|---|---|---|---|
| 5 | 68 mrad (3.9°) | 174 mrad | 4.4e−3 / 2.2e−2 | 0.99714 |
| 10 | 33 mrad | 84 mrad | 1.5e−3 / 7.2e−3 | 1.00032 |
| **20** | **18 mrad (1°)** | **44 mrad (2.5°)** | **6.7e−4 / 2.9e−3** | 0.99963 |
| 40 | 9 mrad | 22 mrad | 3.2e−4 / 1.1e−3 | 0.99996 |

circ20_70 da prácticamente igual.

- **En D el efecto es de segundo orden.** En la pared ∇G_D es exactamente normal,
  porque G_D = 0 sobre ella, así que D_num = |∇G_D|·cos δθ: un error de
  δθ²/2 ≈ 1.5·10⁻⁴. Queda muy por debajo del 2 % de ruido que viene de ∇φ1.
- **En ∂ₙφ1 y ∂ₙg_s por separado el error es de primer orden** (cada uno tiene parte
  tangencial ~q/(2πa) ≈ 0.4, así que ~0.4·δθ ≈ 0.007). En la suma se cancela. Por eso
  conviene graficar D y no las dos partes por separado.
- **δθ ∝ 1/m y no depende de h:** la cuerda mide ~m·h y el staircase se aparta ~h.
  Con m fijo, refinar la malla no mejora las normales. Para la convergencia en h
  conviene fijar la longitud física del stencil (m·h ≈ 1 mm), no m. El límite
  superior lo pone la curvatura de la pared (importa en las esquinas).
- **Muestreo de la extrapolación:** δθ corre p_j tangencialmente j·h·δθ ≤ 0.35h,
  menos que el redondeo al nodo (0.5h).
- El residuo tangencial t̂·∇G_D = 0 ± 0.22 no es todo ∇φ1: unos 0.14
  (δθ·|∇G_D| = 0.0176·7.96) salen de las normales.
- **Rectángulo:** en una pared recta alineada con la grilla la normal es exacta. El
  stencil solo redondea las esquinas, en una zona de ~m·h. Con h = 500 µm eso eran
  10 mm por esquina (Σds = 113.3 mm contra 120, ∮D = −0.975). Con h = 50 µm es
  1 mm y los resultados quedan a < 0.2 % de la serie exacta (abajo). En una esquina
  convexa de 90° D → 0 (E ∝ r), así que esa zona pesa poco.

## El método: extrapolar desde adentro (versión actual)

Función `yc.ExtrapolateDerivative(dPhi, deep, x, y, x_s, y_s, nx, ny, depths)`.
Devuelve (∂xφ1, ∂yφ1) extrapolados a cada nodo de pared. La usa `Run.__post_init__`
en `main.py`, con `DEPTHS = range(3, 9)`.

Para cada nodo de pared k:

1. **Puntos interiores:** p_j = r_k − j·h·n̂_k, con j en `depths`. Es una tabla (K, J)
   armada por broadcasting: columna (K, 1) por fila (1, J).
2. **Nodo más cercano:** `ii = rint((px − x0)/h)`, `jj = rint((py − y0)/h)`. Si algún
   punto cae fuera de la grilla o en metal profundo, tira un error.
3. **Muestras:** ∂xφ1 y ∂yφ1 en esos nodos (de `yc.gradient`).
4. **Abscisa real:** d = (r_k − r_nodo)·n̂_k, la profundidad del nodo redondeado.
5. **Ajuste:** con `_fit0` se ajusta, fila por fila y por mínimos cuadrados, una recta
   en d a cada componente, y se toma el valor en d = 0.
6. **Se arma D en `Run`:** ∇G_D = ∇φ1 extrapolado + ∇g_s **exacto en r_k**
   (∇g_s = −dG), y D = n̂·∇G_D.

### Por qué funciona

- A 3h–8h de la pared la capa límite del staircase ya decayó. j empieza en 3 para
  que el stencil centrado (±h) no toque la pared.
- n̂·∇G_D varía casi linealmente con la profundidad. En el círculo,
  D(d) = −1/(2π(a − d)): la pendiente relativa es h/a = 0.25 % por h, y el término
  cuadrático a 8h es (8h/a)² = 4·10⁻⁴.
- El ruido se amplifica poco: con j = 3…8, Var(A) ≈ 1.9·σ², o sea ×1.4 en desvío.
- **Componentes en lugar de la normal:** el ajuste es lineal y n̂_k es constante en
  cada fila, así que n̂·fit(∇φ1) = fit(n̂·∇φ1). Verificado: diferencia de 3·10⁻¹⁶.
  Tener las componentes permite graficar ∇G_D en la pared y su parte tangencial.
- **g_s exacto en lugar de extrapolado:** por linealidad, las dos variantes difieren
  solo en el error de extrapolar g_s. Es ≲ 0.017 (0.2 % de |D|), así que da casi lo
  mismo, pero el exacto es mejor por definición.
- **Abscisa real o j·h:** el error de la nominal es (error de abscisa ≲ 0.7h) ×
  (pendiente), ≲ 0.2 % de D en el círculo. Ninguna de las dos se impone en los
  números. Se dejó la real.

### Resultados actuales

| malla | Y_long | Y_dip (rs = 1 mm) |
|---|---|---|
| circ20_50 | 0.99610 | 0.99995 |
| circ20_70 | 0.99544 | 0.99976 |

Exactos: 1 y 1.00251.

### Dónde está el error que queda

- Con rs = 0, ∂ₙφ1 tendría que ser 0 exacto (φ1 = (1/2π)·ln a es constante).
  Extrapolado da 0.0086 ± 0.168. Toda la dispersión de D (std ≈ 0.17, ~2 % de |D|)
  y el sesgo de ⟨D⟩ (−7.948 contra −7.958) vienen del ∇φ1 numérico cerca del
  staircase, no de la extrapolación ni de g_s.
- t̂·∇G_D en la pared (tendría que ser 0) da 0.0000 ± 0.22, el mismo ruido.
- Para mejorar habría que actuar sobre φ1 cerca de la pared: mallas más finas,
  interpolar en lugar de redondear al nodo, más profundidades.

## Chequeos físicos (12-16)

Usan identidades que valen en cualquier geometría (ver `dipolar-cuadrupolar.md`),
así que sirven también donde no hay solución exacta. Script:
`/tmp/claude-70006/s/027787723770/scratchpad/checks.py` (y `checks2.py`), sobre los
`PhiData` existentes.

| Chequeo | Exacto | circ20_50 | circ20_70 |
|---|---|---|---|
| ∮D ds (Gauss), rs = 0 y rs = 1 mm | −1 | −0.99762 | −0.99741 |
| ∮ y·D ds, rs = (0, 1 mm) | −1.000e−3 | −0.99829e−3 | −0.99835e−3 |
| ∮ (x²−y²)·D ds, rs = (0, 1 mm) | 1.000e−6 | 0.99851e−6 | 0.99893e−6 |
| max D | < 0 | −7.45 | −7.36 |
| D contra Poisson (error rel. rms / máx / media) | 0 | 2.1 % / 9.4 % / +0.13 % | 2.5 % / 9.7 % / +0.17 % |
| reciprocidad φ1_0(rs) contra φ1_rs(0) | iguales | −0.622726 / −0.622726 | −0.622763 / −0.622763 |

**Test contra Poisson:** D nodo a nodo contra el núcleo de Poisson (eq. 35 de
Günzel), D_ex = −(a² − |rs|²)/(2πa|s − rs|²), evaluado en la posición real de cada
nodo. El rms y el máximo son ruido a escala de píxel. La media con signo es el sesgo,
que es lo que se ve en ∮D. Para la dipolar es más informativo comparar
(D(rs) − D(0))/rs contra −cos(θ − θ_s)/(πa²): da 3.75 % rms respecto del máximo.

**Qué sale de esto:**
1. **Falta un 0.24 % de carga, y eso explica todo el error de Y_long.**
   Y_long = 2πa·L·(⟨D⟩² + σ²) reproduce 0.99610 exacto. Reparto: −0.40 % por el
   déficit de carga, −0.04 % por L y +0.05 % por el ruido.
2. **Y_dip ≈ 1.0000 (rs = 1 mm) es en parte una compensación.** Los modos n ≤ 2 de
   ΔD dan 0.99947 contra 1.00251 exacto (amplitud dipolar 0.13 % baja). Lo empuja
   hacia 1 un +0.00048 de ruido a escala de píxel (n > 40). El error real es −0.26 %.
   El barrido en rs lo confirma: −0.255 % constante (ver `dipolar-cuadrupolar.md`).
3. **El déficit viene de la capa límite.** Físicamente, ∮∂ₙφ1 = 0 a cualquier
   profundidad. Numérico, a j = 1…8: +0.021, +0.0045, +0.0014, +0.0006, +0.0004,
   +0.0002, … En j = 3 la capa todavía no decayó y la recta de 3h–8h la arrastra a la
   pared. Esto da un criterio medible sin solución exacta para `DEPTHS`: elegir las
   profundidades que dejen |∮D ds + 1| mínimo.
4. **Radio efectivo:** el déficit equivale a un círculo de radio a − 0.27h, así que
   en Richardson hay que esperar orden p ≈ 1 en h.
5. **El espectro refleja la simetría C4 de la malla:** el error de D(0) aparece solo
   en los modos n ≡ 0 (mod 4), y el ruido de ΔD en los modos n = 4k ± 1.

**Errores comunes al graficar** (vistos en el notebook el 12-16):
- `PoissonKernel` con |r_pared|² en el numerador en lugar de |rs|² da ≈ 0 (ya
  corregido en la librería).
- Unir con `plot` el último punto (θ ≈ π) con el primero (θ ≈ −π) dibuja una recta
  horizontal espuria: ordenar por θ o graficar con puntos.
- Proyectar con cos θ / sin θ en vez de `nx, ny` de la malla: con signos mal puestos
  sale una curva tipo "sinc" (−7.96·cos²θ + 7.96·sin³θ). Va
  `nx*dg[0] + ny*dg[1]`.

## Rectángulos (12-17, h = 50 µm)

Contra las series exactas (`dipolar-cuadrupolar.md`):

| malla | w/h | Y_long num. | exacto | error |
|---|---|---|---|---|
| rect30x20_50 | 1.5 | 0.94403 | 0.94455 | −0.06 % |
| rect40x20_50 | 2 | 0.97630 | 0.97662 | −0.03 % |
| rect60x20_50 | 3 | 0.99772 | 0.99797 | −0.03 % |
| rect80x20_50 | 4 | 0.99962 | 0.99987 | −0.03 % |

Y_dip a rs finito: −0.07 % (y) y −0.11 % a −0.16 % (x). Diez veces mejor que el
círculo (−0.39 %), porque las paredes están alineadas con la grilla. Con
h = 500 µm (`rect40x20_500`, prueba del 12-16) los errores eran −2.7 % (Y_long),
−3.8 % (Y_dip,y) y −9.4 % (Y_dip,x), por las esquinas redondeadas por el stencil.

## Pendiente

- Sensibilidad a `depths` (criterio: |∮D ds + 1| mínimo) y a m.
- Convergencia con h (h, h/2, h/4) y Richardson (esperar p ≈ 1). Fijar m·h, no m.
- Opcional: interpolar ∇φ1 bilinealmente en p_j en lugar de redondear al nodo.
- Esquinas del rectángulo: m adaptativo o normales desde el borde del staircase.
  Con h = 50 µm no parece hacer falta.

## Historial

- **12-04:** se detecta que el staircase mide 8a y no 2πa. Búsqueda de métodos para
  las normales (se recomienda level set).
- **12-08:** `node_flux` y `smooth_closed_contour` (B-spline). Abandonados.
- **12-10:** `ContourField` (stencil m = 20, ds proyectado). D en el nodo de pared da
  Y_long = 0.836. Aparece la extrapolación de n̂·∇G_D desde 3h–8h: Y_long = 0.996 e
  Y_dip = 1.0001.
- **12-11:** `NormalDerivative(phi, deep, x, y, x_s, y_s, nx, ny, rs, depths,
  abscissa, samples)` en la librería. Abscisa nominal: 0.99639 / 1.00007. Abscisa
  real: 0.99574 / 0.99941.
- **12-15:** pasa a llamarse `ExtrapolateDerivative`. Extrapola las componentes de
  ∇φ1, usa la abscisa real, y g_s se suma exacto afuera, en `Run`. Variante
  intermedia (solo φ1 extrapolado + g_s exacto, abscisa nominal): 0.99616 / 1.00001.
  Final: 0.99610 / 0.99995. Diagnóstico ∂ₙφ1(rs = 0) = 0.0086 ± 0.168.
- **12-16:** chequeos físicos con identidades exactas (Gauss, momentos, Poisson,
  reciprocidad). El error de Y_long es el déficit de carga del 0.24 %, que viene de
  la capa límite a j = 3. Ruido de las normales: δθ ∝ 1/m, efecto de segundo orden en
  D. Prueba con `rect40x20_500`: problemas de esquinas.
- **12-17:** rectángulos con h = 50 µm: −0.03 % a −0.06 % en Y_long y < 0.2 % en
  Y_dip contra las series exactas.
