# Coeficientes transversales (dipolar y cuadrupolar)

## Fórmulas del paper (eqs. 46–48)

- Y_long = 2πa ∮ ds |∂G_D(0, s)/∂n|²
- Y_dip  = πa³ ∮ ds |∂²G_D/∂x_s∂n|²
- Y_quad = πa³ ∮ ds [∂³G_D/∂n∂r_w² · ∂G_D/∂n]

Círculo: Y_long = Y_dip = 1 e Y_quad = 0. Con la fuente corrida:
Z(rs)/Z(0) = (1 + q²)/(1 − q²), con q = |rs|/a.

## Dipolar: aproximación lineal (acordada con el supervisor)

Para rs chico, D(s; rs) ≈ D(s; 0) + rs · ∂_{rs}D, así que:

    Y_dip ≈ (πa³/|rs|²) Σ_k ds_k (D_k(rs) − D_k(0))²

- Hay que **restar D(0)**, porque D(0) ≠ 0: es la densidad de carga inducida, que en
  el círculo vale −1/(2πa).
- **Usar el D(0) numérico de la misma malla**, no el analítico. La resta nodo a nodo
  cancela el error del staircase. Con el analítico, ese error se amplifica por 1/rs²:
  Y_dip = 11.06 en lugar de ≈ 1.
- **Círculo:** la aproximación da exactamente 1/(1 − q²), porque los términos
  cruzados se anulan por ortogonalidad. Ese es el valor contra el que validar.
- **Error:** O(q²) si la cámara es simétrica respecto del eje del desplazamiento.
  En general es O(q).
- **Dirección:** rs = (x_s, 0) da Y_dip,x y rs = (0, y_s) da Y_dip,y.
- **Elegir rs:** si es grande, crece el error de la aproximación lineal. Si es chico,
  el ruido se amplifica por 1/rs². Lo recomendado es correr varios valores (0.5, 1,
  2 y 4 mm), graficar Y_dip contra rs² y extrapolar a 0.
- Comprobación de signos: (D(rs) − D(0))/rs ≈ −cos(θ − θ_s)/(πa²) en el círculo.

## Cuadrupolar (pendiente)

- La aproximación lineal no alcanza: hace falta el término de segundo orden.
  Por ejemplo, corridas con rs = 0 y ±rs, combinadas en una diferencia centrada.
- Por la simetría de G_D, derivar respecto de la fuente equivale a derivar respecto
  del testigo.
- Validación: tiene que dar ≈ 0 en el círculo. Lo que dé mide el ruido del método.
- Consultar con el supervisor cómo encararla.

## Alternativa descartada por ahora

Condiciones de borde con derivadas en el solver: resolver Laplace con BC
∂ⁿf/∂rsⁿ da directamente ∂ⁿφ1/∂rsⁿ. Ver `solver-fortran.md`. Se dejó para después,
a la espera del supervisor.
