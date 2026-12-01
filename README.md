# Control óptimo de la tasa de inyección en un modelo reducido de fractura hidráulica

<h2 align="center"><a href="https://rocas03.github.io/fractura-control-optimo/poster-vivo/">▶ Abre el póster vivo</a></h2>
<p align="center"><b><a href="https://rocas03.github.io/fractura-control-optimo/poster-vivo/">Toca aquí</a></b>: cambia los parámetros del problema y mira cómo se recalculan en el celular la dinámica, el control LQ, Pontryagin y Hamilton–Jacobi–Bellman.</p>
<p align="center"><a href="entrega/hoja-formulacion.pdf"><b>Hoja de formulación</b></a> · <a href="entrega/poster-MA4703-Castellanos-Ibarra.pdf"><b>Póster</b></a> · <a href="entrega/informe-final.pdf"><b>Informe final</b></a></p>

---

Proyecto de MA4703-1 Control Óptimo: Teoría y Laboratorio (FCFM, Universidad de Chile, primavera 2026),
profesor Héctor Ramírez C.

Cristóbal Castellanos y Esteban Ibarra.

## Si llegaste por el QR del póster

- [Póster](entrega/poster-MA4703-Castellanos-Ibarra.pdf), en la versión A0 entregada.
- [Hoja de formulación](entrega/hoja-formulacion.pdf), la que se entrega en la presentación: en una página el
  modelo KGD (estados, control, parámetros, dinámica y problema, con su dibujo) y en la otra el modelo
  phase-field AT2.
- [Informe final](entrega/informe-final.pdf), 15 páginas: el modelo, las demostraciones, todas las cifras y lo
  que queda abierto.
- [Notebook del avance](notebook/fractura.ipynb), que GitHub muestra con sus salidas y figuras. Es el de la entrega de
  avance (objetivos 1, 3 y 4, 280 pruebas); las 753 pruebas y el resto de los objetivos están en `julia/`.
- [Póster vivo](https://rocas03.github.io/fractura-control-optimo/poster-vivo/): la página interactiva, un solo HTML que calcula en el navegador (su fuente está en `poster-vivo/index.html`).
- [Código](julia/): el paquete de Julia que calcula cada número del póster y del informe.

## El problema

La fractura se reduce a dos estados adimensionales, la semilongitud ℓ y la presión P, y el control es el caudal
inyectado U, con 0 ≤ U ≤ q<sub>max</sub>. Es el modelo KGD en la forma de Geertsma y de Klerk [5], en el
régimen dominado por la tenacidad [4], con una ley de propagación subcrítica de tipo potencia [1] y una
filtración hacia la roca de coeficiente η.

Se busca un programa de inyección que, en un horizonte T, lleve la fractura a una semilongitud objetivo ℓ<sub>d</sub>
manteniendo baja la presión y gastando poco fluido. El costo J suma el cuadrado del error de semilongitud en T y la integral de los
cuadrados de P y de U, con pesos w<sub>T</sub>, w<sub>P</sub> y w<sub>q</sub>. Los parámetros son sintéticos y
adimensionales; no hay calibración con datos reales.

## Qué se obtuvo

Los títulos siguen los objetivos del informe.

**Dinámica.** Con filtración positiva y sin inyectar, cada trayectoria termina detenida y despresurizada
en una semilongitud límite ℓ<sub>∞</sub>. Con caudal constante positivo nunca hay equilibrio.

**Control LQ.** El sistema linealizado en torno a la trayectoria nominal es controlable y, midiendo solo
la presión, observable. Si la presión inicial o η son un 20 % mayores que los nominales, el regulador LQ de
seguimiento reduce la desviación terminal respecto de la trayectoria nominal en un factor 56,7 y 3,9, respectivamente, frente al lazo abierto.

**Pontryagin.** El control óptimo es U\* = proy<sub>[0, q<sub>max</sub>]</sub>(ζ<sub>P</sub> / (w<sub>q</sub> D)),
donde ζ<sub>P</sub> es el precio sombra de la presión y D = c + ℓ² el almacenamiento. Por transversalidad
ζ<sub>P</sub>(T) = 0, así que el caudal óptimo se anula al final. En el caso base (n = 40) el extremal sube el
caudal de a poco, satura en q<sub>max</sub> entre τ = 1,300 y τ = 1,684 y se corta al final. Sobre su costo, la
mejor rampa cuesta 3,69 % más, la mejor inyección constante 9,0 % más, y una constante con el mismo volumen 11 % más.

**Dos extremales.** Con otros parámetros (n = 5, T = 4, η = 1) hay un rango de presión inicial en que coexisten dos
extremales, uno que inyecta al comienzo y otro que inyecta tarde. En P(0) = 0,45 sus costos difieren en 0,0002 y la
rama óptima cambia una sola vez al subir P(0); el lazo cerrado de HJB elige la rama global.

**HJB y acuerdo de métodos.** La ecuación de HJB se resuelve con un esquema semi-Lagrangiano en una malla
de (ℓ, P, τ), y de ella sale una retroalimentación. El método directo (Ipopt, N = 400), el disparo sobre el
sistema de Pontryagin y el lazo cerrado de HJB dan el mismo costo, con diferencia relativa máxima 1,8 · 10⁻⁴.

**Phase-field AT2.** El problema se traslada a un modelo de daño por gradiente AT2 en una barra 1D, con
un defecto de G<sub>c</sub> y daño irreversible. Ahí se controla el programa de carga, no el caudal. El
descenso proyectado, con el gradiente calculado por un adjunto discreto, queda a 0,53 % del óptimo cerrado.

**Diseño de Fisher.** Con 40 medidas de presión con ruido σ = 0,001, se agrega al costo un término
−γ log det M, con M la matriz de información de Fisher. En el codo de la frontera (γ = 0,03), la cota de
Cramér-Rao para n baja 1,9 veces y la de η, 1,4 veces, a cambio de 4 % más de costo. No se afirma identificabilidad.

**Lo que queda abierto.** Los tres métodos coinciden, pero no está probado que el extremal calculado sea el
minimizador. El modelo es reducido: entre él y el modelo phase-field hay una analogía, no un teorema.

## Dónde está cada cosa

- `entrega/`: el póster, la hoja de formulación de los dos modelos y el informe final, en PDF.
- `poster-vivo/`: el póster vivo, un solo `index.html` con su propio motor en JavaScript; parte del caso base
  del informe (§2.4) y está contrastado con los resultados de `julia/`.
- `julia/`: todo el cómputo, como paquete de Julia `Fractura`. Su [README](julia/README.md) dice qué
  archivo hace qué.
- `notebook/`: el notebook de la entrega de avance (26 de octubre), autocontenido; calcula los objetivos 1, 3
  y 4 y corre sus pruebas. `derivar.py` lo arma desde `julia/src/`, pero necesita el reporte de avance, que no
  está en este repositorio.
- `final/resultados/` y `final/figuras/`: los json y las figuras (pgfplots) del informe final.
- `avance/resultados/`: los json de la entrega de avance, que las pruebas usan como referencia.
- `semilla/`: comprobaciones numéricas de la lectura del modelo.

## Cómo reproducir los resultados

El `Manifest.toml` está fijado a Julia 1.11.4. Con [juliaup](https://github.com/JuliaLang/juliaup), desde la
raíz del repositorio:

```sh
juliaup add 1.11.4
julia +1.11.4 --project=julia -e 'using Pkg; Pkg.instantiate()'
julia +1.11.4 --project=julia julia/test/runtests.jl
```

La primera vez baja y precompila los paquetes. Con los paquetes ya instalados, las 753 pruebas pasan en menos
de un minuto.

Para regenerar los resultados del caso base actual (n = 40), desde la raíz del repositorio:

```sh
julia/bin/jl --project=julia julia/regenerar_final.jl
julia/bin/jl --project=julia julia/regenerar_ramas.jl
julia/bin/jl --project=julia julia/hjb_641.jl
julia/bin/jl --project=julia julia/calibracion_teniente.jl
```

El primero escribe los json y las figuras de `final/` y tarda unos cuatro minutos. Los otros tres son corridas
aparte: `regenerar_ramas.jl` escribe `dos_ramas.json`, su figura y `cifras-ramas.tex`; `hjb_641.jl` escribe
`hjb_641.json` (unos 200 s); `calibracion_teniente.jl` escribe `calibracion_teniente.json`.

`julia/regenerar.jl` rehace la entrega de avance (n = 2) y `semilla/`; con el caso base actual se detiene con un
mensaje, y se corre desde el commit 7bc8770. `regenerar_final.jl` y `regenerar_ramas.jl` escriben además las cifras del informe, `final/informe/cifras-*.tex`, que sí están
en el repositorio; el resto del informe (los `.tex` de las secciones), `avance/reporte/`, `avance/video/` y `docs/`, las notas de
trabajo que cita el código, no están.

## Referencias

Son las 13 del informe final, con su misma numeración, en orden alfabético.

1. B. K. Atkinson, Subcritical crack growth in geological materials, *Journal of Geophysical Research: Solid Earth*
   89(B6):4077–4114, 1984, [doi:10.1029/JB089iB06p04077](https://doi.org/10.1029/JB089iB06p04077).
2. B. Bourdin, G. A. Francfort, J.-J. Marigo, *The Variational Approach to Fracture*, Springer, 2008,
   [doi:10.1007/978-1-4020-6395-4](https://doi.org/10.1007/978-1-4020-6395-4).
3. B. Bourdin, A. Peirce, *Modeling seismicity induced by hydraulic fracturing in the El Teniente copper mine*,
   informe técnico no publicado, 20 de diciembre de 2018.
4. E. Detournay, Propagation regimes of fluid-driven fractures in impermeable rocks, *International Journal of
   Geomechanics* 4(1):35–45, 2004,
   [doi:10.1061/(ASCE)1532-3641(2004)4:1(35)](https://doi.org/10.1061/(ASCE)1532-3641(2004)4:1(35)).
5. J. Geertsma, F. de Klerk, A rapid method of predicting width and extent of hydraulically induced fractures,
   *Journal of Petroleum Technology* 21(12):1571–1581, 1969,
   [doi:10.2118/2458-PA](https://doi.org/10.2118/2458-PA).
6. Q. Gu, K. A. Hoo, Model-based closed-loop control of the hydraulic fracturing process, *Industrial & Engineering
   Chemistry Research* 54(5):1585–1594, 2015, [doi:10.1021/ie5024782](https://doi.org/10.1021/ie5024782).
7. C. Mejia, E. Azad, D. Roehl, J. A. Vallejos, E. Rojas, Stress shadowing effects during hydraulic fracturing in
   block caving operations, en Y. Potvin (ed.), *Caving 2022: Proceedings of the Fifth International Conference on
   Block and Sublevel Caving*, Australian Centre for Geomechanics, Perth, 2022, pp. 1211–1226,
   [doi:10.36487/ACG_repo/2205_84](https://doi.org/10.36487/ACG_repo/2205_84).
8. Y. Nara, N. Hiroyoshi, T. Yoneda, K. Kaneko, Effects of relative humidity and temperature on subcritical crack
   growth in igneous rock, *International Journal of Rock Mechanics and Mining Sciences* 47(4):640–646, 2010,
   [doi:10.1016/j.ijrmms.2010.04.009](https://doi.org/10.1016/j.ijrmms.2010.04.009).
9. Y. Navidtehrani, C. Betegón, J. Vallejos, E. Martínez-Pañeda, A phase field model for hydraulic fracture:
   Drucker–Prager driving force and a hybrid coupling strategy, *Computer Methods in Applied Mechanics and
   Engineering* 444:118155, 2025, [doi:10.1016/j.cma.2025.118155](https://doi.org/10.1016/j.cma.2025.118155).
10. I. Neitzel, T. Wick, W. Wollner, An optimal control problem governed by a regularized phase-field fracture
    propagation model, *SIAM Journal on Control and Optimization* 55(4):2271–2288, 2017,
    [doi:10.1137/16M1062375](https://doi.org/10.1137/16M1062375); se cita además el preprint del 21 de abril de
    2015 (17 pp.), cuya paginación es la que se usa al citar páginas.
11. E. Trélat, *Contrôle optimal: théorie & applications*, versión electrónica 2013 (1.ª ed.: Vuibert, Collection
    Mathématiques Concrètes, 2005),
    [www.ljll.fr/trelat/fichiers/livreopt.pdf](https://www.ljll.fr/trelat/fichiers/livreopt.pdf) (se citan los Teo.
    2.3.1, 4.3.1, 6.2.1, 7.2.1 y 8.3.1, el Lema 4.3.2, las Obs. 4.0.3, 4.3.3, 7.2.2, 8.3.3 y 14.1.3, las hipótesis
    (6.1)–(6.2) y las ecuaciones (4.16) y (7.23)).
12. A. Wächter, L. T. Biegler, On the implementation of an interior-point filter line-search algorithm for
    large-scale nonlinear programming, *Mathematical Programming* 106(1):25–57, 2006,
    [doi:10.1007/s10107-004-0559-y](https://doi.org/10.1007/s10107-004-0559-y).
13. R. Zepeda, G. Krstulovic, Fracture model for rockburst mitigation based on the strain energy concept, en W.
    Joughin (ed.), *Deep Mining 2019: Proceedings of the Ninth International Conference on Deep and High Stress
    Mining*, The Southern African Institute of Mining and Metallurgy, Johannesburg, 2019, pp. 245–252,
    [doi:10.36487/ACG_rep/1952_19_Zepeda](https://doi.org/10.36487/ACG_rep/1952_19_Zepeda).

## Licencia

MIT; ver [`LICENSE`](LICENSE).
