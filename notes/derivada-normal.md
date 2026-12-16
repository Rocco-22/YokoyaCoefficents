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

## Pendiente

- Sensibilidad a `depths` y a m.
- Convergencia con h (h, h/2, h/4) y Richardson.
- Opcional: interpolar ∇φ1 bilinealmente en p_j en lugar de redondear al nodo.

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
