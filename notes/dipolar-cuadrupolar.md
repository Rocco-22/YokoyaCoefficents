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

## Dipolar: estado actual (2026-12-15)

- Implementado en `yc.Y_dip(v, v0, a)`, con `v` y `v0` objetos `Run` de la **misma**
  malla (hay un `assert`). Usa |rs|² = `np.dot(v.rs, v.rs)`, así que sirve para rs
  en cualquier dirección.
- `main()` corre siempre rs = (0, 0) y después los rs de `RUNS[malla]`. Hoy son
  (0, 1 mm) y (1 mm, 0).

| malla | Y_dip,y (0, 1 mm) | Y_dip,x (1 mm, 0) | exacto |
|---|---|---|---|
| circ20_50 | 0.99995 | 0.99995 | 1.00251 |
| circ20_70 | 0.99976 | 0.99976 | 1.00251 |

- x e y dan idéntico porque la malla es simétrica ante x ↔ y: φ(1, 0) = φ(0, 1)ᵀ
  hasta 2·10⁻¹⁵ (verificado). Para el círculo, una de las dos corridas sobra; sirve
  de chequeo.
- **Falta:** el barrido en rs (0.5, 1, 2, 4 mm) con Y_dip contra rs² y extrapolación
  a 0. Hoy hay un solo rs.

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

## Historial

- **12-04:** se propone obtener las derivadas respecto de rs derivando la condición
  de borde en el solver (`SpecifyPhiAtxy.f90.claude`, ver `solver-fortran.md`).
  Tabla de órdenes: 1 0 y 0 1 para la dipolar, 2 0 para la cuadrupolar.
- **12-10 (a más tardar):** el supervisor propone la aproximación lineal en rs con
  corridas a rs finito. La BC con derivadas queda en pausa.
  - Con D en el nodo de pared y el D(0) analítico, Y_dip = 11.06. Con el D(0)
    numérico, 0.651.
  - Con la extrapolación desde adentro, Y_dip = 1.0001.
- **12-11:** con `NormalDerivative`, Y_dip = 1.00007 (circ20_50).
- **12-15:** `Y_dip` pasa a la librería. Método final: 0.99995 (circ20_50) y
  0.99976 (circ20_70). Se verifica la simetría x ↔ y.
