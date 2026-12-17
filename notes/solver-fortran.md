# Solver Fortran (`2DPoisson/`)

## Estado actual (solo función de Green)

`SpecifyPhiAtxy.f90` es la versión del usuario. La primera vez que se llama
(`FirstCall` + `SAVE`) lee `xs ys` de `SourceData`, y devuelve
φ = (1/2π)·ln|r − rs| en cada nodo adyacente a metal.

- Compila sin warnings con `ifx -warn all`.
- `make a.out`. El makefile ya no corre `./a.out` ni `./b.out` automáticamente.
- El binario que se usa es `YC/bin/a.out` (md5 b7c74da49076a960d235f1ffd196b290).
  Si se recompila, hay que copiarlo de nuevo a `YC/bin/`.
- Verificado: con rs = (0, 0) da φ1(0) = −0.622726, contra (1/2π)·ln a = −0.622618.
- **Reciprocidad** (12-16): φ1 de la corrida rs = 0 evaluado en rs = (0, 1 mm) es
  igual a φ1 de la corrida rs = (0, 1 mm) evaluado en 0: −0.622726 en los dos casos
  (circ20_50) y −0.622763 (circ20_70).
- **Simetría** (12-16): en `rect40x20_50` con rs sobre el eje y, φ1 es simétrico en
  x hasta ~10⁻¹⁰ relativo. El solver no introduce asimetrías.
- `a.out` lee todo del directorio actual. Ver `CLAUDE.md`.
- `SourceData`: solo se lee la primera línea, así que otras líneas no molestan.
- Se usa `-qopenmp`: para correr varios en paralelo, poner `OMP_NUM_THREADS=1`.

## Versión con condiciones de borde en derivadas (en pausa)

`2DPoisson/SpecifyPhiAtxy.f90.claude` (el original del usuario está en `.oirg`).
Lee una segunda línea de `SourceData` con `nxs nys` (nxs + nys ≤ 2), que es el orden
de la derivada respecto de x_s y de y_s. Por linealidad, resolver con
BC = ∂ⁿf/∂rsⁿ da ∂ⁿφ1/∂rsⁿ. Con r2 = |r − rs|², dx = x − xs, dy = y − ys:

| nxs nys | BC |
|---|---|
| 0 0 | log(r2)/(4π) |
| 1 0 | −dx/(2π r2) |
| 0 1 | −dy/(2π r2) |
| 2 0 | (dy² − dx²)/(2π r2²) |
| 0 2 | (dx² − dy²)/(2π r2²) |
| 1 1 | −dx·dy/(π r2²) |

Se dejó en pausa porque el supervisor propuso la aproximación lineal en rs para la
dipolar. Ver `dipolar-cuadrupolar.md`. Puede volver a servir para la cuadrupolar.

## Otros

- `2DPoisson/README`: describe a.out y b.out (b.out lee `PhiData`, es un ejemplo).
- `2DPoisson/WHAT-GDFIDL-DID-SPIT-OUT`: log de la corrida original de GdfidL.

## Historial

- **11-25:** el solver de Bruns entra al repo (`2DPoisson/`, multigrid + Gauss-Seidel).
  rs estaba fijo en el código: había que recompilar para cambiarlo.
- **11-30:** se corrige un error en `BuildPoissonAndSolve`.
- **12-04:** Claude reescribió `SpecifyPhiAtxy.f90` sin permiso. Se revirtió, y la
  versión con derivadas quedó aparte (`DerivativeBC/`, después
  `SpecifyPhiAtxy.f90.claude`). El original se guardó en `.f90.oirg`.
- **12-04 a 12-09:** la versión del usuario de `SpecifyPhiAtxy.f90` lee rs de
  `SourceData`: un solo binario sirve para cualquier rs. Se copia a `bin/a.out`.
- **12-10:** el makefile deja de correr `./a.out` automáticamente. La BC con derivadas
  queda en pausa.
- **12-15:** el binario se mueve a `YC/bin/a.out` (mismo md5).
- **12-16:** chequeos de reciprocidad (círculo) y de simetría en x (rectángulo).
  Los dos dan bien.

