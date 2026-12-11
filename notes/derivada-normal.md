# Derivada normal en la pared (D_k = ∂G_D/∂n)

## El problema

La pared es un staircase, el borde de celdas metálicas de la máscara de GdfidL.
El gradiente de φ1 calculado justo en el nodo de pared está contaminado por la capa
límite del escalonado.

- Con D en el nodo de pared: Y_long = 0.836 (exacto 1).
- El D(0) numérico promedia −7.10, contra −1/(2πa) = −7.96 exacto: un error de ~11 %.

## Normales y longitud de arco (resuelto)

- **Tangente con stencil ancho:** t̂_k ∝ (x_{k+m} − x_{k−m}, y_{k+m} − y_{k−m}), con
  m = 20 (`ContourField`).
- **Normal saliente:** n̂ = (t_y, −t_x), porque `WallLoops` recorre la pared con el
  vacío a la izquierda.
- **ds_k = |Δr_k · t̂_k|:** es el paso proyectado sobre la tangente. Sin proyectar,
  el staircase mide 8a en lugar de 2πa.
- Antes se evaluaron como alternativas level-set / signed distance (scikit-fmm),
  marching squares, estimadores de geometría digital y Shortley-Weller. Por ahora no
  se usan.

## El método que funciona: extrapolar desde adentro

Para cada nodo de pared k y cada profundidad j = 3, …, 8:

1. Ir al punto p = r_k − j·h·n̂_k, que está dentro del vacío.
2. Tomar el nodo de grilla más cercano: `ii = rint((px − x0)/h)`, `jj = rint((py − y0)/h)`.
3. Ahí calcular n̂_k · (∇φ1 − dG(nodo, rs)). Es el gradiente de G_D completo, con
   ∇φ1 por diferencias centradas (`yc.gradient`) y dG evaluado en ese nodo.
4. Ajustar una recta en j con mínimos cuadrados y quedarse con el valor en j = 0.
   Ese valor es D_k.

Resultados (círculo, a = 20 mm, h = 50 µm):
- Y_long(rs = 0) = 0.996.
- Y_dip(rs = (0, 1 mm)) = 1.0001, contra 1/(1 − q²) = 1.0025.
- Antes, con rs = 1 mm, la longitudinal también daba ≈ 1.000 contra (1 + q²)/(1 − q²) = 1.005.

Este método evalúa en el vacío el gradiente de G_D completo, no solo el de φ1,
porque G_D es suave lejos de la fuente y la extrapolación es casi lineal.

## Pendiente

- ~~Llevarlo a la librería~~. Hecho el 2026-12-11:
  `NormalDerivative(phi, deep, x, y, x_s, y_s, nx, ny, rs, depths=range(3, 9),
  abscissa='nominal', samples=False)` en `YokoyaCoefficients.py`. Reproduce
  Y_long = 0.99639 e Y_dip = 1.00007 en circ20_50. Con `abscissa='real'` (la
  profundidad real del nodo redondeado) da 0.99574 y 0.99941: no mejora.
  La dispersión de D(0) a lo largo de la pared es std = 0.17, ~2 % de |D|.
- Estudiar la sensibilidad a `depths` y a m, y la convergencia con h (h, h/2, h/4).
- Hay un script de referencia en el scratchpad (`ydip_check.py`), pero el scratchpad
  puede borrarse: lo que vale es la descripción de arriba.
