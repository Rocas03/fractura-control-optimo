# Figuras en pgfplots, escritas desde Julia. Las tres primeras son las del reporte de avance (comparación de
# controles, cota activa y retroalimentación), con el estilo de las de matplotlib que reemplazan: letra de 7
# y 8 pt, colores y trazos de matplotlib, grilla al 25 % y coma decimal. Cada figura es un tikzpicture con
# las coordenadas en línea, y los tamaños de eje (en pt) están calibrados para que midan lo mismo que antes.
const FIGURAS = joinpath(RAIZ, "avance", "reporte", "figuras")
const TAMANOS = (comparacion = (w = 130.9, h = 106.75, sep = 40.0), cota = (w = 168.6, h = 98.8),
                 retro = (w = 219.4, h = 99.5))

# Lo que dibujan las figuras, en vectores planos (sin soluciones de EDO adentro).
function datos_figuras(f3, f4, o4)
    p = Par()
    ts = range(0.0, p.T, length = 801)
    Y = f4.rd["sol"].(ts)
    tc, Uc = curva_extremal(f3.rp, p)
    td, Ud = curva_escalonada(f3.q200, p)
    (comparacion = [(nombre, c[1], c[2], c[3], c[4]) for (nombre, c) in f3.curvas],   # (nombre, t, U, ℓ, P)
     cota = (t = tc, U = Uc, td = td, Ud = Ud, N = length(f3.q200), qmax = p.qmax, T = p.T,
             conmutaciones = collect(Float64, f3.rp["conmutaciones"])),
     retro = (t = collect(ts), U = [ustar(x2(y), ζ2(y), p) for y in Y],
              niveles = [(t = lc.t, U = lc.U, nl = f["nl"], nt = f["nt"]) for (lc, f) in zip(f4.lcs, o4["niveles"])]))
end

const COLORES = raw"""\definecolor{C0}{HTML}{1F77B4}\definecolor{C1}{HTML}{FF7F0E}\definecolor{C2}{HTML}{2CA02C}%
\definecolor{rojo}{HTML}{D62728}\definecolor{gris40}{gray}{0.4}\definecolor{gris30}{gray}{0.3}%
"""
const EJE = raw"scale only axis, axis line style={line width=0.8pt}, tick style={black, line width=0.8pt}, " *
            raw"tick align=outside, major tick length=3.5pt, xtick pos=lower, ytick pos=left, grid=major, " *
            raw"grid style={black!31, opacity=0.25, line width=0.8pt}, label style={font=\footnotesize}, " *
            raw"tick label style={font=\scriptsize}, legend style={font=\scriptsize, draw=none, fill=none}, " *
            raw"legend cell align=left, /pgf/number format/use comma, /pgf/number format/1000 sep={}, " *
            raw"scaled ticks=false, enlarge x limits=0.05, enlarge y limits=0.05, xlabel={$\tau$}"
# Trazos de matplotlib: k- C0-- C1-. C2:
const TRAZO = Dict("k-" => "black, solid", "C0--" => "C0, dashed", "C1-." => "C1, dashdotted", "C2:" => "C2, dotted",
                   "C0:" => "C0, dotted", "C1--" => "C1, dashed", "C2--" => "C2, dashed",
                   "rojo-" => "rojo, solid")

# Una curva como \addplot, con sus coordenadas en línea.
function curva(io, trazo, x, y; ancho = 1.2, extra = "")
    print(io, "\\addplot[", TRAZO[trazo], ", line width=", ancho, "pt, no marks", extra, "] table[row sep=\\\\] {x y\\\\\n")
    for (a, b) in zip(x, y)
        @printf(io, "%.6g %.6g\\\\\n", a, b)
    end
    print(io, "};\n")
end

# Comparación de controles (C3): U, ℓ y P del extremal contra las inyecciones simples, en tres paneles.
function figura_comparacion(io, d)
    s = TAMANOS.comparacion
    print(io, COLORES, "\\begin{tikzpicture}\n\\begin{groupplot}[group style={group size=3 by 1, horizontal sep=",
          s.sep, "pt}, ", EJE, ", width=", s.w, "pt, height=", s.h, "pt]\n")
    trazos = ("k-", "C0--", "C1-.", "C2:")
    for (j, rotulo) in enumerate(("caudal \$U\$", "largo \$\\ell\$", "presión \$P\$"))
        print(io, "\\nextgroupplot[ylabel={", rotulo, "}", j == 2 ? ", legend pos=north west" : "", "]\n")
        for (c, trazo) in zip(d, trazos)
            curva(io, trazo, c[2], c[2 + j])
            j == 2 && print(io, "\\addlegendentry{", c[1], "}\n")
        end
    end
    print(io, "\\end{groupplot}\n\\end{tikzpicture}%\n")
end

# El arco en la cota q_max del caso base (n = 40): el disparo contra el directo, con las conmutaciones marcadas.
function figura_cota_activa(io, d)
    s = TAMANOS.cota
    print(io, COLORES, "\\begin{tikzpicture}\n\\begin{axis}[", EJE, ", width=", s.w, "pt, height=", s.h, "pt, ",
          "ylabel={caudal \$U\$}, enlarge y limits=false, ymin=-0.05, ymax=", d.qmax + 0.25, ", legend pos=south west]\n")
    curva(io, "k-", d.t, d.U)
    print(io, "\\addlegendentry{disparo}\n")
    curva(io, "C1--", d.td, d.Ud)
    print(io, "\\addlegendentry{directo, \$N=", d.N, "\$}\n")
    print(io, "\\draw[gris40, dotted, line width=0.8pt] ({rel axis cs:0,0} |- {axis cs:0,", d.qmax,
          "}) -- ({rel axis cs:1,0} |- {axis cs:0,", d.qmax, "});\n")
    print(io, "\\node[anchor=south east, xshift=-2pt, yshift=3pt, font=\\scriptsize, text=gris30] at (axis cs:",
          d.T, ",", d.qmax, ") {\$q_{\\max}\$};\n")
    for c in d.conmutaciones
        print(io, "\\draw[rojo, dashed, line width=0.8pt] ({axis cs:", c, ",0} |- {rel axis cs:0,0}) -- ({axis cs:",
              c, ",0} |- {rel axis cs:0,1});\n")
    end
    print(io, "\\end{axis}\n\\end{tikzpicture}%\n")
end

# Retroalimentación (C4): U* del PMP contra el lazo cerrado de HJB en tres mallas.
# En la entrega final la leyenda va sobre el eje, en dos columnas: dentro, la malla gruesa la atravesaba.
function figura_retroalimentacion(io, d; leyenda_arriba = false)
    s = TAMANOS.retro
    leyenda = leyenda_arriba ? "legend style={at={(0.5,1.03)}, anchor=south, legend columns=2, column sep=6pt}" :
              "legend pos=south west"
    print(io, COLORES, "\\begin{tikzpicture}\n\\begin{axis}[", EJE, ", width=", s.w, "pt, height=", s.h, "pt, ",
          "ylabel={caudal \$U\$}, ", leyenda, "]\n")
    curva(io, "k-", d.t, d.U; ancho = 1.8)
    print(io, "\\addlegendentry{\$U^*\$ del PMP}\n")
    for (n, trazo) in zip(d.niveles, ("C0:", "C1-.", "C2--"))
        curva(io, trazo, n.t, n.U; ancho = 1.0, extra = ", const plot")
        print(io, "\\addlegendentry{HJB, malla \$", n.nl, "^2\\times", n.nt, "\$}\n")
    end
    print(io, "\\end{axis}\n\\end{tikzpicture}%\n")
end

# Escribe las tres figuras del avance, una por archivo .tex.
function escribir_figuras(d, dir = FIGURAS; final = false)
    mkpath(dir)
    retro(io, x) = figura_retroalimentacion(io, x; leyenda_arriba = final)
    for (nombre, f, x) in (("comparacion", figura_comparacion, d.comparacion), ("cota-activa", figura_cota_activa, d.cota),
                           ("retroalimentacion", retro, d.retro))
        archivo = joinpath(dir, nombre * ".tex")
        open(archivo, "w") do io
            println(io, "% Escrito por julia/src (paquete Fractura). No editar a mano.")
            f(io, x)
        end
        println("figuras: $nombre.tex, $(round(Int, filesize(archivo) / 1024)) KB")
    end
end

# Figura del acuerdo entre los tres métodos (C4): los tres controles en un par de ejes y, en un recuadro con
# ejes propios, las diferencias punto a punto en escala logarítmica. El recuadro va en un panel aparte, debajo y
# con el mismo eje τ: arriba a la derecha tapaba el arco saturado. Cada curva se distingue por color y por trazo.
const TAM_ACUERDO = (w = 219.4, h = 96.0, hr = 34.0)
const EJE_CHICO = raw"scale only axis, axis line style={line width=0.6pt}, tick style={black, line width=0.6pt}, " *
                  raw"tick align=outside, major tick length=2pt, xtick pos=lower, ytick pos=left, grid=major, " *
                  raw"grid style={black!31, opacity=0.25, line width=0.6pt}, label style={font=\tiny}, " *
                  raw"tick label style={font=\tiny}, /pgf/number format/use comma, /pgf/number format/1000 sep={}, " *
                  raw"scaled ticks=false, axis background/.style={fill=white}, ymode=log"

# Escalera del directo: el control es constante en cada tramo, así que se dibuja con `const plot` y
# hay que repetir el último valor en el nodo final para que el último escalón se cierre.
escalera(t, q) = (collect(t), vcat(collect(q), q[end]))

function figura_acuerdo(io, d)
    s = TAM_ACUERDO
    print(io, COLORES, "\\begin{tikzpicture}\n\\begin{axis}[name=principal, ", EJE, ", width=", s.w, "pt, height=",
          s.h, "pt, ylabel={caudal \$U\$}, xlabel={}, xticklabels={}, xmin=0, xmax=", d.pmp.t[end],
          ", legend style={at={(0.01,0.98)}, anchor=north west}, legend image post style={xscale=0.6}]\n")
    curva(io, "k-", d.pmp.t, d.pmp.U; ancho = 1.8)
    # La leyenda dice qué disparo cerró: el simple tiene 2 incógnitas, ζ(0); el múltiple, M tramos.
    print(io, "\\addlegendentry{", d.pmp.metodo == "multiple" ? "disparo múltiple, \$M=$(TRAMOS_MULTIPLE)\$" :
          "disparo simple", "}\n")
    let (t, q) = escalera(d.directo.t, d.directo.q)
        curva(io, "C0--", t, q; ancho = 1.0, extra = ", const plot")
    end
    print(io, "\\addlegendentry{directo, \$N=", d.directo.N, "\$}\n")
    curva(io, "C2:", d.hjb.t, d.hjb.U; ancho = 1.0, extra = ", const plot")
    print(io, "\\addlegendentry{HJB, malla \$", d.hjb.nl, "^2\\times", d.hjb.nt, "\$}\n")
    print(io, "\\end{axis}\n")
    print(io, "\\begin{axis}[at={(principal.south west)}, anchor=north west, yshift=-6pt, ", EJE_CHICO,
          ", width=", s.w, "pt, height=", s.hr, "pt, ylabel={\$|\\Delta U|\$}, xlabel={\$\\tau\$}, ",
          "label style={font=\\footnotesize}, tick label style={font=\\scriptsize}, ",
          "xmin=0, xmax=", d.pmp.t[end], ", enlarge x limits=0.05, ytick={1e-15,1e-10,1e-5,1}]\n")
    # Piso de 1e-16 para que un cero exacto no rompa la escala logarítmica.
    curva(io, "C0--", d.dif_directo.t, max.(d.dif_directo.d, 1e-16); ancho = 0.8)
    curva(io, "C2:", d.dif_hjb.t, max.(d.dif_hjb.d, 1e-16); ancho = 0.8)
    print(io, "\\end{axis}\n\\end{tikzpicture}%\n")
end

function escribir_figura_acuerdo(d, dir)
    mkpath(dir)
    archivo = joinpath(dir, "acuerdo.tex")
    open(archivo, "w") do io
        println(io, "% Escrito por el paquete Fractura (src/figuras.jl). No editar a mano.")
        figura_acuerdo(io, d)
    end
    println("figuras: acuerdo.tex, $(round(Int, filesize(archivo) / 1024)) KB")
    archivo
end

# Figura de la frontera de Fisher, en dos paneles. El izquierdo no grafica log det M sino su consecuencia
# legible: la cota de Cramér–Rao relativa de cada parámetro contra el costo J, en escala logarítmica, con η
# en negro grueso. El derecho muestra los controles de los tres γ que cita el texto.
# Los puntos donde el gradiente proyectado quedó sobre UMBRAL_ITERADO van aparte, en rojo y hueco: son
# iterados y no óptimos. Cuáles son, y cuál es el extremo (el último γ), se lee del json.
const TAM_FRONTERA = (w = 152.0, h = 122.0, sep = 46.0)
# En el orden de PARS_SENS; `pars` del json lo confirma en tiempo de escritura.
const TRAZOS_PARS = ("C0--", "C2:", "k-", "C1-.")
const ANCHOS_PARS = (1.0, 1.0, 1.8, 1.0)
const ROTULOS_PARS = Dict("n" => "n", "c" => "c", "η" => "\\eta", "P0" => "P_0")

# El punto de la frontera con ese γ. La comparación es exacta porque los γ son los mismos literales de
# GAMMAS_FRONTERA.
punto_gamma(fr, γ) = fr[findfirst(r -> Float64(r["gamma"]) == γ, fr)]

# Como `curva`, pero con un marcador en cada punto.
function curva_marcada(io, trazo, x, y; ancho = 1.2, marca = "*", tam = 1.5, extra = "")
    print(io, "\\addplot[", TRAZO[trazo], ", line width=", ancho, "pt, mark=", marca, ", mark size=", tam,
          "pt, mark options={solid}", extra, "] table[row sep=\\\\] {x y\\\\\n")
    for (a, b) in zip(x, y)
        @printf(io, "%.6g %.6g\\\\\n", a, b)
    end
    print(io, "};\n")
end

marca_suelta(io, x, y, opciones) =
    print(io, "\\addplot[", opciones, ", only marks] table[row sep=\\\\] {x y\\\\\n",
          @sprintf("%.6g %.6g\\\\\n", x, y), "};\n")

function panel_cotas(io, o)
    fr = o["frontera"]
    pars = String.(o["diseno"]["pars"])
    J = [Float64(r["J"]) for r in fr]
    cota(k) = [100 * Float64(r["cota_relativa"][k]) for r in fr]
    k_eta = findfirst(isequal("η"), pars)
    r0, rc, rx = fr[1], punto_gamma(fr, GAMMA_CODO), fr[end]
    iterados = filter(r -> Float64(r["grad_proy"]) > UMBRAL_ITERADO, fr)
    eta(r) = 100 * Float64(r["cota_relativa"][k_eta])
    # El rango sale de los datos: abajo, un margen bajo la cota menor; arriba, una década libre para el
    # recuadro de texto y la leyenda, que van sobre las curvas.
    todas = [c for k in eachindex(pars) for c in cota(k)]
    ymin, ymax = minimum(todas) / 1.5, 10 * maximum(todas)
    marcas = filter(t -> ymin <= t <= ymax, [0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100])
    marca_texto(t) = isinteger(t) ? string(Int(t)) : string(t)
    rotulos = join((replace(marca_texto(t), "." => "{,}") for t in marcas), ",")
    print(io, "\\nextgroupplot[xlabel={costo de control \$J\$}, ylabel={cota relativa [\\%]}, ymode=log, ",
          "enlarge x limits=0.08, enlarge y limits=false, ",
          @sprintf("ymin=%.4g, ymax=%.4g, ", ymin, ymax), "ytick={", join(marca_texto.(marcas), ","), "}, ",
          "yticklabels={", rotulos, "}, legend style={at={(0.98,0.74)}, anchor=north east, font=\\scriptsize, draw=none, ",
          # La leyenda va en el hueco de arriba a la derecha y sin fondo: un fondo blanco semitransparente
          # destiñe las curvas que pasan por detrás, y en otras posiciones las muestras se leían como tramos
          # de curva.
          "fill=none, column sep=5pt}, legend columns=2]\n")
    for k in eachindex(pars)
        curva_marcada(io, TRAZOS_PARS[k], J, cota(k); ancho = ANCHOS_PARS[k])
        print(io, "\\addlegendentry{\$", ROTULOS_PARS[pars[k]], "\$}\n")
    end
    # El codo y los iterados, sobre la curva de η. Van después de las curvas para quedar encima, y
    # fuera de la leyenda (`forget plot`).
    marca_suelta(io, Float64(rc["J"]), eta(rc), "black, mark=square, mark size=3pt, line width=0.9pt, forget plot")
    for ri in iterados
        marca_suelta(io, Float64(ri["J"]), eta(ri), "rojo, mark=o, mark size=3pt, line width=0.9pt, forget plot")
    end
    print(io, "\\node[anchor=north west, align=left, font=\\scriptsize, inner sep=1pt] at (rel axis cs:0.015,0.985) {",
          "\$\\gamma=0\$ (a la izquierda): control puro\\\\\n",
          @sprintf("\$\\square\$ \$\\gamma=%s\$: \$J\$ \$+%d\$\\,\\%%, \$\\eta\$ %s\$\\times\$ mejor\\\\\n",
                   g(GAMMA_CODO), round(Int, 100 * (Float64(rc["J"]) / Float64(r0["J"]) - 1)), dec(eta(r0) / eta(rc), 1)),
          @sprintf("extremo \$\\gamma=%s\$: \$J\$ \$+%d\$\\,\\%%, \$\\eta\$ %s\$\\times\$ mejor",
                   g(Float64(rx["gamma"])), round(Int, 100 * (Float64(rx["J"]) / Float64(r0["J"]) - 1)),
                   dec(eta(r0) / eta(rx), 1)),
          isempty(iterados) ? "" :
          string("\\\\\n{\\color{rojo}\$\\circ\$} \$\\gamma=", join((g(Float64(r["gamma"])) for r in iterados), ";\\,"),
                 "\$: ", length(iterados) == 1 ? "iterado, no óptimo" : "iterados, no óptimos"),
          "};\n")
end

function panel_controles(io, o)
    p = Par()
    fr = o["frontera"]
    # Sobre q_max queda aire para la leyenda: un control saturado al comienzo pasaría por detrás de ella.
    print(io, "\\nextgroupplot[ylabel={caudal \$U\$}, enlarge y limits=false, ymin=-0.08, ymax=", p.qmax + 0.9,
          ", enlarge x limits=0.03, xtick={0,1,2}, legend style={at={(0.02,0.98)}, anchor=north west, ",
          "font=\\scriptsize, draw=none, fill=none}]\n")
    for (γ, trazo, rotulo, ancho) in ((0.0, "k-", "\$\\gamma=0\$: control puro", 1.6),
                                      (GAMMA_CODO, "C0--", "\$\\gamma=$(g(GAMMA_CODO))\$: el codo", 1.1),
                                      (Float64(fr[end]["gamma"]), "C1-.", "\$\\gamma=$(g(Float64(fr[end]["gamma"])))\$: diseño", 1.1))
        q = Float64.(punto_gamma(fr, γ)["q"])
        let (t, u) = escalera(malla(p, length(q)), q)
            curva(io, trazo, t, u; ancho, extra = ", const plot")
        end
        print(io, "\\addlegendentry{", rotulo, "}\n")
    end
    print(io, "\\draw[gris40, dotted, line width=0.8pt] ({rel axis cs:0,0} |- {axis cs:0,", p.qmax,
          "}) -- ({rel axis cs:1,0} |- {axis cs:0,", p.qmax, "});\n")
    # Sobre la línea y a la derecha: debajo, el escalón del codo en τ ≈ 1,75 lo cruzaba.
    print(io, "\\node[anchor=south east, xshift=-1pt, yshift=1pt, font=\\scriptsize, text=gris30] at (axis cs:",
          p.T, ",", p.qmax, ") {\$q_{\\max}\$};\n")
end

function figura_frontera(io, o)
    s = TAM_FRONTERA
    print(io, COLORES, "\\begin{tikzpicture}\n\\begin{groupplot}[group style={group size=2 by 1, horizontal sep=",
          s.sep, "pt}, ", EJE, ", width=", s.w, "pt, height=", s.h, "pt]\n")
    panel_cotas(io, o)
    panel_controles(io, o)
    print(io, "\\end{groupplot}\n\\end{tikzpicture}%\n")
end

function escribir_figura_frontera(o, dir)
    mkpath(dir)
    archivo = joinpath(dir, "frontera.tex")
    open(archivo, "w") do io
        println(io, "% Escrito por el paquete Fractura (src/figuras.jl). No editar a mano.")
        figura_frontera(io, o)
    end
    println("figuras: frontera.tex, $(round(Int, filesize(archivo) / 1024)) KB")
    archivo
end

# Figura del LQ de seguimiento (C2): una columna por perturbación (P(0) o η un 20 % arriba) y dos filas,
# ℓ(τ) arriba y U(τ) abajo. En cada panel van la nominal, el lazo abierto sobre el sistema perturbado y el
# LQ de seguimiento; el panel de ℓ lleva escrito el error terminal, que es el resultado. Las series vienen
# de `datos_figura_lq`, que usa la misma lista de casos que el json.
const TAM_LQ = (w = 150.0, h = 92.0, sep = 44.0, vsep = 26.0)
const ROTULOS_CASOS = Dict("P0" => "\$P(0)\$ un 20\\,\\% arriba", "eta" => "\$\\eta\$ un 20\\,\\% arriba")

function figura_lq(io, d)
    s = TAM_LQ
    print(io, COLORES, "\\begin{tikzpicture}\n\\begin{groupplot}[group style={group size=2 by 2, horizontal sep=",
          s.sep, "pt, vertical sep=", s.vsep, "pt, x descriptions at=edge bottom}, ", EJE, ", width=", s.w,
          "pt, height=", s.h, "pt]\n")
    for (fila, campo) in ((1, :ell), (2, :u))
        for (col, c) in enumerate(d.casos)
            rotulo = fila == 1 ? "largo \$\\ell\$" : "caudal \$U\$"
            extra = fila == 2 ? ", enlarge y limits=false, ymin=-0.08, ymax=$(d.qmax + 0.3)" : ""
            print(io, "\\nextgroupplot[ylabel={", rotulo, "}", extra,
                  fila == 2 && col == 1 ? ", legend style={at={(0.91,0.0)}, anchor=south east, font=\\scriptsize, draw=none, " *
                                     "fill=none, row sep=-1pt}, legend image post style={xscale=0.5}" : "",
                  fila == 1 ? ", title={\\scriptsize " * ROTULOS_CASOS[c.cual] * "}" : "", "]\n")
            curva(io, "k-", d.t, getfield(d.nominal, campo); ancho = 1.6)
            fila == 2 && col == 1 && print(io, "\\addlegendentry{nominal}\n")
            curva(io, "C1-.", d.t, getfield(c.ab, campo); ancho = 1.1)
            fila == 2 && col == 1 && print(io, "\\addlegendentry{lazo abierto}\n")
            curva(io, "C0--", d.t, getfield(c.ce, campo); ancho = 1.1)
            fila == 2 && col == 1 && print(io, "\\addlegendentry{LQ de seguimiento}\n")
            if fila == 1
                # El error terminal casi no se ve en la curva de ℓ(τ), así que va escrito, con el factor de
                # mejora del LQ sobre el lazo abierto.
                da = abs(c.ab.xT[1] - d.ellT_nominal)
                dc = abs(c.ce.xT[1] - d.ellT_nominal)
                print(io, "\\node[anchor=north west, align=left, font=\\scriptsize, inner sep=1pt] at (rel axis cs:0.03,0.97) {",
                      "desviación relativa en \$\\tau=T\$:\\\\\n{\\color{C1}lazo abierto \$", dec(100 * da / d.ellT_nominal, 2),
                      "\$\\,\\%} · {\\color{C0}LQ \$", dec(100 * dc / d.ellT_nominal, 2), "\$\\,\\%}\\\\\n",
                      "factor \$", dec(da / dc, 1), "\$};\n")
            else
                print(io, "\\draw[gris40, dotted, line width=0.8pt] ({rel axis cs:0,0} |- {axis cs:0,", d.qmax,
                      "}) -- ({rel axis cs:1,0} |- {axis cs:0,", d.qmax, "});\n")
            end
        end
    end
    print(io, "\\end{groupplot}\n\\end{tikzpicture}%\n")
end

function escribir_figura_lq(d, dir)
    mkpath(dir)
    archivo = joinpath(dir, "lq-seguimiento.tex")
    open(archivo, "w") do io
        println(io, "% Escrito por el paquete Fractura (src/figuras.jl). No editar a mano.")
        figura_lq(io, d)
    end
    println("figuras: lq-seguimiento.tex, $(round(Int, filesize(archivo) / 1024)) KB")
    archivo
end

# Figura del objetivo 5 (C5), en dos paneles del mismo experimento sobre la barra con defecto: a la
# izquierda el programa de carga d_k (el óptimo cerrado, el descenso proyectado y el punto de partida) y a
# la derecha el daño α(x) que produce, etapa por etapa. El recuadro compara |Λ − blanco| del cerrado y del
# descenso en escala logarítmica. No se usa groupplot porque el recuadro necesita anclarse a un eje con
# nombre.
const TAM_AT2 = (w = 148.0, h = 122.0, sep = 50.0, wr = 60.0, hr = 40.0)
# Las seis etapas, de la más clara a la más oscura, distintas por color y por trazo.
const TRAZOS_AT2 = ("C0:", "C2:", "C0--", "C2--", "C1--", "k-")
const ANCHOS_AT2 = (0.8, 0.8, 0.9, 0.9, 1.0, 1.6)

function panel_programa_at2(io, d)
    s = TAM_AT2
    k = collect(1.0:length(d.blancos))
    print(io, "\\begin{axis}[name=programa, ", EJE, ", width=", s.w, "pt, height=", s.h,
          "pt, xlabel={etapa \$k\$}, ylabel={carga \$d_k/(\\varepsilon_c L)\$}, ",
          "xtick={1,2,3,4,5,6}, enlarge x limits=0.06, enlarge y limits=false, ymin=0, ymax=0.85, ",
          "ytick={0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8}, yticklabels={0,,0{,}2,,0{,}4,,0{,}6,,0{,}8}, ",
          # La leyenda va sobre el eje, en una fila: adentro chocaba con el recuadro o con la curva de partida.
          "legend style={at={(0.5,1.02)}, anchor=south, font=\\scriptsize, draw=none, fill=none, legend columns=3, ",
          "column sep=4pt}, legend image post style={xscale=0.6}]\n")
    curva(io, "C0:", k, d.carga_inicial ./ d.escala; ancho = 1.0, extra = ", mark=none")
    print(io, "\\addlegendentry{partida}\n")
    curva_marcada(io, "C1--", k, d.carga_descenso ./ d.escala; ancho = 1.0, marca = "o", tam = 2.0)
    print(io, "\\addlegendentry{descenso}\n")
    curva_marcada(io, "k-", k, d.carga_cerrada ./ d.escala; ancho = 1.4, marca = "*", tam = 1.4)
    print(io, "\\addlegendentry{cerrado}\n")
    print(io, "\\end{axis}\n")
    # El recuadro muestra el error de seguimiento por etapa, que el gráfico grande no deja ver porque las
    # dos cargas se superponen. Va arriba a la izquierda, en el hueco sobre las curvas: abajo tapaba la de
    # partida.
    print(io, "\\begin{axis}[at={(programa.north west)}, anchor=north west, xshift=33pt, yshift=-5pt, ",
          EJE_CHICO, ", width=", s.wr, "pt, height=", s.hr,
          "pt, ylabel={\$|\\Lambda_k-\\Lambda^\\ast_k|\$}, ",
          "ylabel style={yshift=-2pt, fill=white, inner sep=1pt}, ",
          "tick label style={font=\\tiny, fill=white, inner sep=1pt}, ",
          "xtick={1,3,6}, enlarge x limits=0.08, ymin=1e-16, ymax=1e-2, ytick={1e-14,1e-8,1e-4}]\n")
    curva(io, "C1--", k, max.(abs.(d.lambda_descenso .- d.blancos), 1e-16); ancho = 0.8)
    curva(io, "k-", k, max.(abs.(d.lambda_cerrada .- d.blancos), 1e-16); ancho = 0.8)
    print(io, "\\end{axis}\n")
end

function panel_dano_at2(io, d)
    s = TAM_AT2
    print(io, "\\begin{axis}[at={(programa.south east)}, anchor=south west, xshift=", s.sep, "pt, ",
          EJE, ", width=", s.w, "pt, height=", s.h, "pt, xlabel={\$x/L\$}, ylabel={daño \$\\alpha\$}, ",
          "xtick={0,0.25,0.5,0.75,1}, xticklabels={0,,0{,}5,,1}, enlarge x limits=0.03, ",
          "ytick={0,0.05,0.1,0.15,0.2}, yticklabels={0,0{,}05,0{,}10,0{,}15,0{,}20}, ",
          "enlarge y limits=false, ymin=0, ymax=0.30, ",
          "legend style={at={(0.02,0.98)}, anchor=north west, font=\\scriptsize, draw=none, fill=none, ",
          "legend columns=3, column sep=3pt}, legend image post style={xscale=0.6}]\n")
    x = d.x ./ d.p.L
    for k in eachindex(d.alphas)
        curva(io, TRAZOS_AT2[k], x, d.alphas[k]; ancho = ANCHOS_AT2[k])
    end
    for k in eachindex(d.alphas)
        print(io, "\\addlegendentry{\$k=", k, "\$}\n")
    end
    # La flecha del tiempo, sobre el centro de la barra: el daño solo puede crecer.
    a1, aK = d.alphas[1], d.alphas[end]
    c = length(a1) ÷ 2 + 1
    print(io, "\\draw[gris40, ->, line width=0.7pt] (axis cs:0.5,", @sprintf("%.4f", a1[c] + 0.012),
          ") -- (axis cs:0.5,", @sprintf("%.4f", aK[c] - 0.012), ");\n")
    # A la derecha, bajo la leyenda: la campana de α cae a cero en x = L, así que esa zona queda libre en
    # todas las etapas. Abajo a la derecha, que es donde iría por costumbre, pisa las primeras.
    print(io, "\\node[anchor=north east, align=right, font=\\scriptsize, inner sep=1pt] ",
          "at (rel axis cs:0.985,0.80) {defecto de \$G_c\$:\\\\\n",
          "\$-$(round(Int, 100 * d.p.defecto))\$\\,\\% en \$x/L=0{,}5\$,\\\\\n",
          "ancho \$", dec(d.p.ancho / d.p.L, 2), "\\,L\$};\n")
    print(io, "\\end{axis}\n")
end

function figura_at2_control(io, d)
    print(io, COLORES, "\\begin{tikzpicture}\n")
    panel_programa_at2(io, d)
    panel_dano_at2(io, d)
    print(io, "\\end{tikzpicture}%\n")
end

function escribir_figura_at2_control(d, dir)
    mkpath(dir)
    archivo = joinpath(dir, "at2-control.tex")
    open(archivo, "w") do io
        println(io, "% Escrito por el paquete Fractura (src/figuras.jl). No editar a mano.")
        figura_at2_control(io, d)
    end
    println("figuras: at2-control.tex, $(round(Int, filesize(archivo) / 1024)) KB")
    archivo
end

# Figura del objetivo 1 (C1): dos paneles en el mismo plano de fase (ℓ, P). A la izquierda, sin inyectar,
# cuatro presiones iniciales que terminan en su equilibrio (ℓ_∞, 0), marcado junto con su cota explícita.
# A la derecha, cuatro caudales constantes, ninguno con equilibrio, y el umbral U_c que llega justo a ℓ_d
# en τ = T. La familia libre nunca cruza la línea ℓ_d y la forzada solo la cruza por encima del umbral:
# por eso el problema de control no es trivial.
const TAM_OBJ1 = (w = 152.0, h = 116.0, sep = 46.0)
const TRAZOS_OBJ1 = ("C0:", "k-", "C1-.", "C2--")
const ANCHOS_OBJ1 = (1.0, 1.6, 1.1, 1.1)

# La línea vertical ℓ = ℓ_d, el largo objetivo.
linea_objetivo(io, ℓd) =
    print(io, "\\draw[gris40, dashed, line width=0.8pt] ({axis cs:", ℓd, ",0} |- {rel axis cs:0,0}) -- ",
          "({axis cs:", ℓd, ",0} |- {rel axis cs:0,1});\n")

# El rótulo ℓ_d va como tick extra del eje y no como nodo adentro, porque pgfplots dibuja la leyenda al
# final y lo taparía.
rotulo_objetivo(ℓd) = "extra x ticks={$ℓd}, extra x tick labels={\$\\ell_d\$}, " *
                      "extra x tick style={grid=none, tick style={gris40}, " *
                      "tick label style={font=\\scriptsize, text=gris30}}, "

function panel_libre_obj1(io, d)
    print(io, "\\nextgroupplot[xlabel={largo \$\\ell\$}, ylabel={presión \$P\$}, ", rotulo_objetivo(d.p.ℓd),
          "legend style={at={(0.97,0.97)}, anchor=north east, font=\\scriptsize, draw=none, ",
          "fill=white}, ",
          # El eje llega hasta pasado ℓ_d, para que se vea que ninguna trayectoria lo alcanza.
          "title={\\scriptsize sin inyectar, \$U\\equiv0\$}, xmax=", round(d.p.ℓd + 0.03; digits = 2), "]\n")
    for (k, c) in enumerate(d.libres)
        curva(io, TRAZOS_OBJ1[k], c.ℓ, c.P; ancho = ANCHOS_OBJ1[k])
        print(io, "\\addlegendentry{\$P_0=", dec(c.P0, 2), "\$: \$\\ell_\\infty=", dec(c.ell_inf, 3), "\$}\n")
    end
    for c in d.libres
        marca_suelta(io, c.ell_inf, 0.0, "black, mark=*, mark size=1.5pt, forget plot")
        marca_suelta(io, c.cota, 0.0, "gris40, mark=|, mark size=3pt, line width=0.9pt, forget plot")
    end
    linea_objetivo(io, d.p.ℓd)
end

# El caudal entero se escribe entero: «U = 0,0» es ruido donde «U = 0» dice lo mismo.
rot_caudal(U) = U == round(U) ? string(round(Int, U)) : dec(U, 1)

function panel_forzada_obj1(io, d)
    print(io, "\\nextgroupplot[xlabel={largo \$\\ell\$}, ylabel={presión \$P\$}, ", rotulo_objetivo(d.p.ℓd),
          "legend style={at={(0.97,0.03)}, anchor=south east, font=\\scriptsize, draw=none, ",
          "fill=white}, ",
          "title={\\scriptsize \$U\$ constante, hasta \$\\tau=T\$}]\n")
    for (k, c) in enumerate(d.forzadas)
        curva(io, TRAZOS_OBJ1[k], c.ℓ, c.P; ancho = ANCHOS_OBJ1[k])
        print(io, "\\addlegendentry{\$U=", rot_caudal(c.U), "\$: \$\\ell(T)=", dec(c.ellT, 3), "\$}\n")
        marca_suelta(io, c.ellT, c.PT, "black, mark=*, mark size=1.5pt, forget plot")
    end
    # El umbral se dibuja como una trayectoria más, la única que termina justo sobre la línea ℓ_d.
    curva(io, "rojo-", d.umbral.ℓ, d.umbral.P; ancho = 1.3)
    print(io, "\\addlegendentry{\$U_{\\mathrm{c}}=", dec(d.Ustar, 3), "\$: \$\\ell(T)=\\ell_d\$}\n")
    marca_suelta(io, d.umbral.ellT, d.umbral.PT, "rojo, mark=*, mark size=1.5pt, forget plot")
    linea_objetivo(io, d.p.ℓd)
end

function figura_obj1(io, d)
    s = TAM_OBJ1
    print(io, COLORES, "\\begin{tikzpicture}\n\\begin{groupplot}[group style={group size=2 by 1, horizontal sep=",
          s.sep, "pt}, ", EJE, ", width=", s.w, "pt, height=", s.h, "pt]\n")
    panel_libre_obj1(io, d)
    panel_forzada_obj1(io, d)
    print(io, "\\end{groupplot}\n\\end{tikzpicture}%\n")
end

function escribir_figura_obj1(d, dir)
    mkpath(dir)
    archivo = joinpath(dir, "obj1-plano-fase.tex")
    open(archivo, "w") do io
        println(io, "% Escrito por el paquete Fractura (src/figuras.jl). No editar a mano.")
        figura_obj1(io, d)
    end
    println("figuras: obj1-plano-fase.tex, $(round(Int, filesize(archivo) / 1024)) KB")
    archivo
end
