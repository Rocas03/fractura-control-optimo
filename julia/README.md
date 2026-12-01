# Paquete `Fractura`

Escrito para el repositorio completo (github.com/Rocas03/fractura-control-optimo): las rutas `../final/` y
`../historial/` son de ahí. Para corregir no hace falta correr nada: basta el notebook `reproducir.ipynb`, ya ejecutado.

Todo el cómputo del proyecto. Los números y las figuras del informe, y los números del póster, salen de aquí: los scripts
escriben los json de `../final/resultados/` y `../historial/avance/resultados/`, y de esos json salen las cifras del texto.

## Qué hay en `src/`

Modelo y herramientas comunes:

- `modelo.jl`: los parámetros del caso base (`Par`) y el sistema adimensional en (ℓ, P).
- `integrador.jl`: Vern9 con tolerancias estrictas y un RK4 de paso fijo para el método directo y su adjunto.
- `raices.jl`: búsqueda de raíces por regula falsi (variante de Illinois).

Método directo, Pontryagin y HJB:

- `directo.jl`: control constante a trozos, costo y gradiente por adjunto, optimización con Ipopt.
- `disparo.jl`: disparo sobre el sistema extremal de Pontryagin (dos incógnitas).
- `comparaciones.jl`: inyecciones constantes y rampas contra el extremal.
- `hjb.jl`: esquema semi-Lagrangiano para la ecuación de HJB.

Un archivo por objetivo del proyecto:

- `objetivo1.jl`: dinámica sin control y con caudal constante.
- `objetivo2.jl`: linealización, gramianos, observabilidad midiendo solo la presión y LQ de seguimiento.
- `objetivo3.jl`: Pontryagin contra el método directo y contra controles simples.
- `objetivo4.jl`: HJB, retroalimentación y lazo cerrado.
- `dos_ramas.jl`: los dos extremales que coexisten con otros parámetros y la rama que elige HJB (§5.5 del informe).
- `acuerdo.jl`: el directo, el disparo y HJB en una misma tabla de convergencia.
- `at2.jl`, `at2_adjunto.jl`, `objetivo5.jl`: el modelo de daño AT2 en 1D, su adjunto discreto y el control del
  programa de carga.
- `sensibilidad.jl`, `fisher.jl`, `diseno.jl`: sensibilidades de la presión, matriz de Fisher y frontera entre
  costo de control e información (§7 del informe).

Verificación y salidas:

- `semilla.jl`: comprobaciones numéricas, en BigFloat, de las identidades del modelo.
- `regresion.jl`: compara cada resultado nuevo con el json que ya está en disco antes de sobrescribirlo.
- `cifras.jl`, `figuras.jl`, `datos_beamer.jl`: cifras, figuras y curvas del reporte de avance.
- `cifras_informe.jl`: cifras del informe final, una macro de LaTeX por valor de los json.

## Scripts

Se corren desde la raíz del repositorio, con Julia 1.11.4 (ver el README principal):

- `test/runtests.jl`: las pruebas.
- `regenerar.jl` (solo corre desde el commit `7bc8770`, el de la entrega de avance; no hace falta para corregir): resultados de la entrega de avance (objetivos 1, 3 y 4) y `../historial/semilla/`; además, cifras,
  figuras y curvas del reporte y del video de avance, en `../historial/avance/reporte/` y `../historial/avance/video/`.
- `regenerar_final.jl`: resultados y figuras de la entrega final (objetivos 2 y 5, acuerdo de métodos y
  diseño de Fisher); incluye `cruce_atribucion.jl`.
- `regenerar_ramas.jl`, `hjb_641.jl`, `calibracion_teniente.jl`: corridas aparte que escriben `dos_ramas.json` (y
  `cifras-ramas.tex`), `hjb_641.json` y `calibracion_teniente.json` en `../final/resultados/`.
- `nominal_directo_vs_disparo.jl`: linealiza el objetivo 2 en las dos nominales, el óptimo del directo y el
  extremal del disparo, y compara gramianos y factores del LQ (coinciden hasta la quinta cifra).
- `bin/jl`: envoltorio que llama al binario de Julia 1.11.4 en la ruta donde lo instala `juliaup` en un Mac
  con Apple Silicon; para otra ruta, se pasa en la variable `JULIA_BIN`.

Algunas cadenas del código y de los json, y el informe final, citan `docs/` o el reporte de avance: son notas de
trabajo del proyecto que no forman parte de este repositorio. El póster vivo no usa este paquete: tiene su propio
motor en JavaScript, contrastado con estos resultados.
