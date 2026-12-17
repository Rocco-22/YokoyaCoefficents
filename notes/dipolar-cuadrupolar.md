# Coeficientes transversales (dipolar y cuadrupolar)

## Fórmulas del paper (eqs. 46–48)

- Y_long = 2πa ∮ ds |∂G_D(0, s)/∂n|²
- Y_dip  = πa³ ∮ ds |∂²G_D/∂x_s∂n|²
- Y_quad = πa³ ∮ ds [∂³G_D/∂n∂r_w² · ∂G_D/∂n]

Círculo: Y_long = Y_dip = 1 e Y_quad = 0. Con la fuente corrida:
Z(rs)/Z(0) = (1 + q²)/(1 − q²), con q = |rs|/a.

## Normalización (escala a)

- **Convención de Yokoya:** todos los factores, el longitudinal y los cuatro
  transversales, se normalizan con **la misma** cámara redonda, de radio igual a la
  **semi-apertura vertical b** (gap 2b). Fuente: K. Yokoya, *Resistive Wall Wake
  Function for Arbitrary Pipe Cross Section*, PAC 1993, p. 3441
  (https://accelconf.web.cern.ch/p93/PDF/PAC1993_3441.PDF):
  - Fig. 4: "Normalized by the corresponding wake for a round pipe with radius b"
    (width 2a, gap height 2b).
  - Texto: "W_L is normalized by W_L of a round pipe of radius b, and the transverse
    wakes are normalized by ∂W_y/∂y_s for the round pipe."
  - Fig. 2: "vertical half aperture b is fixed in all cases".
  - Las citas salen de la capa OCR del PDF escaneado (con símbolos rotos). El paper
    largo, Part. Accel. 41, 221 (1993), no se pudo leer.
- **En nuestra notación** (lados completos a × b en `params.json`): la escala es
  `b/2`. `analyze_mesh` usa `min(a, b)/2`, que coincide mientras se generen los
  rectángulos con a ≥ b.
- **Una sola escala para x e y.** Y_dip ya elige la dirección a través de rs; no
  hay que normalizar cada dirección con su propio lado. Usar el lado completo en vez
  del semi-alto multiplica Y_long por 2 e Y_dip por 8.
- Belli et al. (arXiv:1609.03495, Fig. 3) grafican los factores de Yokoya contra
  (a − b)/(a + b) con a, b semiejes, pero no dicen explícitamente con qué
  normalizan. No sirve como cita para esto.

## Identidades exactas (cualquier geometría)

- **Interpretación:** D = σ/λ es la carga inducida en la pared por unidad de carga
  de la fuente, y también la corriente imagen. Es negativa (principio de Hopf) e
  integra −1 (Gauss). Y_long mide las pérdidas óhmicas ∮J² de esa corriente. Y_dip
  mide las del patrón que aparece al correr el haz. Que sea un cuadrado viene de la
  reciprocidad G_D(r, rs) = G_D(rs, r).
- **Momentos:** para cualquier h armónica, ∮ h·D(s; rs) ds = −h(rs). Sale de la
  segunda identidad de Green con G_D = 0 en la pared. Con h = 1, x, y, x² − y² y xy
  da chequeos que no necesitan solución exacta (ver `derivada-normal.md`).
- **Extensión armónica de D(s; 0):** sea H la función armónica con H = D(s; 0) en la
  pared. Entonces H(r) = −∮ D(s; 0)·D(s; r) ds, y:
  - Y_long = −2πa·H(0)
  - Y_quad,y = −πa³·∂²_y H(0) = πa³ ∮ D(s; 0)·∂²_{y_s} D(s; 0) ds

  Consecuencias:
  - Y_quad = 0 en el círculo, porque ahí D(s; 0) es constante.
  - **Y_quad,x = −Y_quad,y en cualquier geometría**, porque H es armónica.
  - Y_quad se puede calcular con **un solo solve extra** (Laplace con BC = D(s; 0)
    en la pared) y derivadas segundas de ese H en el origen, sin dividir por rs².
- **Cota de Cauchy-Schwarz:** Y_long ≥ 2πa/L, con L el perímetro. La igualdad vale
  solo si la corriente imagen es uniforme.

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
  En general es O(q). En el rectángulo, q = rs/(b/2): con rs = 1 mm y b = 20 mm,
  q = 0.1, y la corrección es de ~1 % (ver abajo).
- **Dirección:** rs = (x_s, 0) da Y_dip,x y rs = (0, y_s) da Y_dip,y.
- **Elegir rs:** si es grande, crece el error de la aproximación lineal. Si es chico,
  el ruido se amplifica por 1/rs². El barrido del círculo (abajo) muestra que con
  esta malla el ruido no domina ni a rs = 0.28 mm.
- Comprobación de signos: (D(rs) − D(0))/rs ≈ −cos(θ − θ_s)/(πa²) en el círculo.

## Rectángulo: solución exacta en series (derivada el 2026-12-16)

No está tomada de una fuente: sale de separar variables, con una serie de senos a
lo largo de cada pared, y se verificó numéricamente. Notación: w = ancho total
(`p['a']`), h = alto total (`p['b']`), b = h/2 (escala), k_n = nπ/w, q_m = mπ/h. En
cada fórmula, el primer término son las paredes de arriba y abajo y el segundo las
laterales. Convención: Y = πb³ ∮(∂_rs D)² ds.

- Y_long = πh · [ (1/w) Σ_{n impar} sech²(k_n h/2) + (1/h) Σ_{m impar} sech²(q_m w/2) ]
- Y_dip,y = πb³ · [ (1/w) Σ_{n impar} k_n² csch²(k_n h/2) + (1/h) Σ_{m par} q_m² sech²(q_m w/2) ]
- Y_dip,x = πb³ · [ (1/h) Σ_{m impar} q_m² csch²(q_m w/2) + (1/w) Σ_{n par} k_n² sech²(k_n h/2) ]
- Y_quad,y = −Y_quad,x = πb³ · [ (1/w) Σ_{n impar} k_n² sech²(k_n h/2) − (1/h) Σ_{m impar} q_m² sech²(q_m w/2) ]

Convergen muy rápido: con 3 o 4 términos alcanza.

| w/h | Y_long | Y_dip,x | Y_dip,y | Y_quad,y |
|---|---|---|---|---|
| 1 (cuadrado) | 1.00000 | 0.85940 | 0.85940 | 0 |
| 1.5 | 0.94455 | 0.42977 | 0.82156 | 0.39179 |
| 2 | 0.97662 | 0.40064 | 0.82232 | 0.42168 |
| 3 | 0.99797 | 0.40953 | 0.82247 | 0.41294 |
| 4 | 0.99987 | 0.41111 | 0.82247 | 0.41136 |
| ∞ (placas) | 1 | π²/24 = 0.41123 | π²/12 = 0.82247 | π²/24 |

**Controles:**
- El límite de placas da π²/24 y π²/12, porque las sumas pasan a integrales:
  ∫u² csch²u du = π²/6 y ∫u² sech²u du = π²/12.
- Gauss: con la misma serie, ∮D₀ ds = −1.0000000 para w/h = 1, 1.5, 2 y 5.
- Cuadrado: Y_quad = 0 e Y_dip,x = Y_dip,y.
- En las placas, Y_dip,x + Y_quad,x = 0 (invariancia de traslación en x).

**Detalles:** en el cuadrado Y_long da 1 a 5 decimales. Y_long no es monótono:
tiene un mínimo cerca de w/h ≈ 1.5. Con w/h ≳ 4 no se distingue de las placas.

**A rs finito:** la misma serie da la aproximación lineal *exacta* a rs finito,
(πb³/|rs|²) ∮(D(rs) − D(0))², aplicando Parseval pared por pared. Es la referencia
justa para comparar las corridas. Scripts:
`/tmp/claude-70006/s/027787723770/scratchpad/rect_series.py` (rs → 0) y
`/tmp/claude-70006/s/027787723770/scratchpad/rect_finite.py` (rs finito). Están en
el scratchpad: conviene copiarlos a `YC/` si se van a usar.

## Dipolar: estado actual (2026-12-17)

- Implementado en `yc.Y_dip(v, v0, a)`, con `v` y `v0` objetos `Run` de la **misma**
  malla (hay un `assert`). Usa |rs|² = `np.dot(v.rs, v.rs)`, así que sirve para rs
  en cualquier dirección. La escala `a` sale de `params.json` (`m.a`).

**Círculo** (rs = 1 mm, exacto 1.00251):

| malla | Y_dip,y | Y_dip,x |
|---|---|---|
| circ20_50 | 0.99995 | 0.99995 |
| circ20_70 | 0.99976 | 0.99976 |

x e y dan idéntico porque la malla es simétrica ante x ↔ y: φ(1, 0) = φ(0, 1)ᵀ hasta
2·10⁻¹⁵.

**Barrido en rs del círculo** (circ20_50, rs = (0, y_s), 9 valores de 0.278 a
2.5 mm, `results/swipe/circ20_50/`): el cociente numérico/exacto, con exacto
1/(1 − q²), es **−0.255 % constante** (de −0.255 % a −0.257 %). Conclusiones:
- El error no viene del ruido amplificado por 1/rs², que crecería a rs chico. Es
  un error sistemático de ∂_{rs}D, del mismo origen que el de Y_long.
- Coincide con la descomposición en modos: el dipolo de ΔD está 0.13 % bajo en
  amplitud, o sea −0.27 % en el cuadrado (ver `derivada-normal.md`).
- El valor "Y_dip ≈ 1.0000" a rs = 1 mm es la suma de ese −0.26 % y del +0.25 % de
  la corrección finita 1/(1 − q²). No es exactitud.

**Rectángulos** (h = 50 µm, b = 20 mm, rs = 1 mm, `results/swipe_b/` y
`results/swipe/rect40x20_50/`), contra la serie exacta a rs finito:

| malla | w/h | Y_dip,x num. | exacto (rs) | error | Y_dip,y num. | exacto (rs) | error |
|---|---|---|---|---|---|---|---|
| rect30x20_50 | 1.5 | 0.42945 | 0.43015 | −0.16 % | 0.83064 | 0.83125 | −0.07 % |
| rect40x20_50 | 2 | 0.39906 | 0.39957 | −0.13 % | 0.83086 | 0.83143 | −0.07 % |
| rect60x20_50 | 3 | 0.40789 | 0.40833 | −0.11 % | 0.83095 | 0.83152 | −0.07 % |
| rect80x20_50 | 4 | 0.40948 | 0.40992 | −0.11 % | 0.83096 | 0.83153 | −0.07 % |

Con rs = 2 mm (rect40x20_50): Y_dip,x = 0.39592 contra 0.39643 (−0.13 %) e
Y_dip,y = 0.85934 contra 0.85999 (−0.07 %).

- Contra el valor a rs → 0, Y_dip,y numérico queda ~+1 % alto (0.8309 contra
  0.8223). Es la corrección finita O(q²) con q = rs/(b/2) = 0.1, no error de malla:
  la serie a rs finito la reproduce. Para dar Y_dip(rs → 0) hay que extrapolar en
  rs² o restar la corrección exacta.
- Y_dip,x baja con rs (0.4006 → 0.3996 → 0.3964), Y_dip,y sube.
- El rectángulo tiene menos error que el círculo, porque las paredes están alineadas
  con la grilla (la normal es exacta lejos de las esquinas).

## Cuadrupolar (pendiente)

- La aproximación lineal no alcanza: hace falta el término de segundo orden.
  Opciones:
  1. Corridas con rs = 0 y ±rs, combinadas en una diferencia centrada.
  2. **Un solo solve extra** con BC = D(s; 0) y Y_quad,y = −πa³·∂²_y H(0) (ver
     "Identidades exactas"). No divide por rs² y da Y_quad,x = −Y_quad,y gratis.
- Por la simetría de G_D, derivar respecto de la fuente equivale a derivar respecto
  del testigo.
- **Validación:** ≈ 0 en el círculo (lo que dé mide el ruido del método) y la serie
  exacta del rectángulo (tabla de arriba; placas: Y_quad,y = π²/24).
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
- **12-16:**
  - Interpretación física de D y de los factores. Identidades exactas (momentos
    armónicos, extensión armónica H, Y_quad,x = −Y_quad,y, Y_quad con un solo solve
    extra, cota de Cauchy-Schwarz).
  - Normalización: referencia de Yokoya (PAC 1993), una sola escala, el semi-alto.
  - Series exactas del rectángulo para Y_long, Y_dip,x, Y_dip,y e Y_quad.
  - Barrido en rs del círculo: −0.255 % constante.
- **12-17:** primeras corridas de rectángulos con h = 50 µm (w/h = 1.5, 2, 3, 4).
  Contra la serie exacta a rs finito: −0.07 % en Y_dip,y y −0.11 % a −0.16 % en
  Y_dip,x. El +1 % aparente de Y_dip,y es la corrección finita O(q²).
