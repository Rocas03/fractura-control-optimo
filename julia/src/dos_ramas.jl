# julia/src/dos_ramas.jl
# Dos extremales que compiten (§5.5 del informe final). En la familia n=5, η=1, T=4, ℓd=1,5, wq=0,05 (el
# resto como el caso base) Pontryagin tiene dos extremales: la rama temprana (inyectar al inicio y cortar) y
# la tardía (esperar y pulsar al final). Cuál es la global depende de la presión inicial P0, y el óptimo salta
# de una a otra. Cada rama se calcula dos veces: el método directo arrancado tibio desde un pulso temprano o
# uno tardío, y el disparo desde el adjunto que deja ese directo. HJB, que no depende del arranque, decide.
# El caso base del informe no cambia: esta familia usa `con(Par(); …)`.

const P0S_RAMAS = (0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8)
const N_RAMAS = 400
# El empate: las dos ramas casi cuestan lo mismo y son estrategias opuestas. Es el panel derecho de la figura.
const P0_EMPATE = 0.45
# HJB en un P0 donde gana cada rama; la malla es la más fina de objetivo4.
const P0S_HJB_RAMAS = (baja = 0.3, alta = 0.7)
const MALLA_HJB_RAMAS = (nl = 161, nP = 161, nt = 40, nu = 81)
# Tolerancias fijadas antes de medir: directo contra disparo en cada rama, y HJB contra la rama global.
const TOL_RAMA_J = 1e-4
const TOL_HJB_RAMAS = 1e-2

familia_ramas(P0) = con(Par(); n = 5.0, η = 1.0, T = 4.0, ℓd = 1.5, wq = 0.05, P0 = P0)

# El arranque del directo: un pulso a tope en el primer cuarto del horizonte, o entre el 60 % y el 95 %.
function arranque_rama(p, N, tipo)
    tm = collect(malla(p, N))
    t = (tm[1:end-1] .+ tm[2:end]) ./ 2
    tipo === :temprana ? [s < 0.25p.T ? p.qmax : 0.0 for s in t] : [0.6p.T < s < 0.95p.T ? p.qmax : 0.0 for s in t]
end

# Inicio de la primera celda con caudal: separa las ramas (la temprana inyecta desde τ=0).
primera_inyeccion(q, p) = (k = findfirst(>(1e-4), q); k === nothing ? Float64(p.T) : collect(malla(p, length(q)))[k])
rama_de(ini, p) = ini < p.T / 4 ? :temprana : :tardia

function rama_extremal(p, tipo; N = N_RAMAS)
    d = optimizar(p, N; q0 = arranque_rama(p, N, tipo))
    _, tramos = avance(d.x, p)
    _, ζs = adjunto(d.x, p, tramos)
    r = resolver(p, collect(x2(ζs[1].u[end])))
    ini = primera_inyeccion(d.x, p)
    (; arranque = tipo, rama = rama_de(ini, p), Jd = d.fun, Js = Float64(r["J"]), exito = r["exito"] === true,
       ini, conm = collect(Float64, r["conmutaciones"]), r, p)
end

# Las dos arrancadas en un P0, agrupadas por la rama en que cayeron. Si las dos caen en la misma, hay una sola.
function ramas_en(P0)
    p = familia_ramas(P0)
    rs = [rama_extremal(p, :temprana), rama_extremal(p, :tardia)]
    porrama = Dict{Symbol, Any}()
    for x in rs
        (!haskey(porrama, x.rama) || x.Js < porrama[x.rama].Js) && (porrama[x.rama] = x)
    end
    (; P0, p, rs, temprana = get(porrama, :temprana, nothing), tardia = get(porrama, :tardia, nothing))
end

Jo(x) = x === nothing ? nothing : x.Js
global_de(f) = f.temprana === nothing ? :tardia : f.tardia === nothing ? :temprana :
               (f.temprana.Js < f.tardia.Js ? :temprana : :tardia)

# El salto: interpolación lineal de J_temprana − J_tardía entre los dos P0 de la grilla donde cambia de signo.
function salto_ramas(fs)
    for (a, b) in zip(fs[1:end-1], fs[2:end])
        any(isnothing, (a.temprana, a.tardia, b.temprana, b.tardia)) && continue
        da, db = a.temprana.Js - a.tardia.Js, b.temprana.Js - b.tardia.Js
        sign(da) != sign(db) && return a.P0 + (b.P0 - a.P0) * da / (da - db)
    end
    nothing
end

function hjb_ramas(f)
    m = MALLA_HJB_RAMAS
    p = f.p
    sol = hjb_fractura(p, m.nl, m.nP, m.nt, m.nu)
    x0 = [p.ℓ0, p.P0]
    V0 = valor(sol, 0, x0)
    u0 = feedback(sol, 0.0, x0)
    lc = lazo_cerrado(p, sol)
    k = findfirst(>(1e-9), lc.U)
    g = global_de(f)
    Jg = g === :temprana ? f.temprana.Js : f.tardia.Js
    otra = g === :temprana ? f.tardia : f.temprana
    (; P0 = f.P0, V0, u0, J_lazo = lc.J, primera_inyeccion_lazo = k === nothing ? Float64(p.T) : lc.t[k],
       J_global = Jg, rama_global = g, J_otra = Jo(otra),
       dif_rel = abs(V0 - Jg) / Jg, elige_la_global = otra === nothing || abs(V0 - Jg) < abs(V0 - otra.Js),
       u0_calza = (g === :tardia) == (u0 < p.qmax / 2))
end

ficha_rama(x) = Dict("J" => x.Js, "J_directo" => x.Jd, "primera_inyeccion" => x.ini, "conmutaciones" => x.conm)

function dos_ramas(; P0s = P0S_RAMAS)
    fs = [ramas_en(P0) for P0 in P0s]
    iemp = findfirst(f -> f.P0 == P0_EMPATE, fs)
    exigir(iemp !== nothing, "dos_ramas: P0_EMPATE = $P0_EMPATE no está en la grilla")
    emp = fs[iemp]
    hb = hjb_ramas(fs[findfirst(f -> f.P0 == P0S_HJB_RAMAS.baja, fs)])
    ha = hjb_ramas(fs[findfirst(f -> f.P0 == P0S_HJB_RAMAS.alta, fs)])
    todas = [x for f in fs for x in f.rs]
    difs = [abs(x.Jd - x.Js) / x.Js for x in todas]
    globales = [global_de(f) for f in fs]
    cambios = count(i -> globales[i] != globales[i + 1], 1:length(globales) - 1)
    s = salto_ramas(fs)
    ficha_hjb(h) = Dict("P0" => h.P0, "V0" => h.V0, "u0" => h.u0, "J_lazo" => h.J_lazo, "J_global" => h.J_global,
                        "rama_global" => string(h.rama_global), "dif_rel" => h.dif_rel,
                        "primera_inyeccion_lazo" => h.primera_inyeccion_lazo)
    o = Dict(
        "parametros" => comodict(familia_ramas(P0_EMPATE)),
        "N_directo" => N_RAMAS,
        "serie" => Dict("P0" => collect(Float64, P0s), "J_temprana" => [Jo(f.temprana) for f in fs],
                        "J_tardia" => [Jo(f.tardia) for f in fs], "global" => string.(globales)),
        "salto" => Dict("P0" => s),
        "empate" => Dict("P0" => P0_EMPATE, "temprana" => ficha_rama(emp.temprana), "tardia" => ficha_rama(emp.tardia),
                         "diferencia_J" => abs(emp.temprana.Js - emp.tardia.Js)),
        "hjb" => Dict("baja" => ficha_hjb(hb), "alta" => ficha_hjb(ha), "malla" => collect(Int, values(MALLA_HJB_RAMAS))),
        "directo_contra_disparo_max_rel" => maximum(difs),
        "criterios" => Dict(
            "disparo_converge_en_cada_arrancada" => all(x -> x.exito, todas),
            "directo_y_disparo_coinciden_en_cada_rama" => maximum(difs) <= TOL_RAMA_J,
            "en_el_empate_coexisten_las_dos_ramas" => emp.temprana !== nothing && emp.tardia !== nothing,
            "el_optimo_global_cambia_de_rama_una_vez" => cambios == 1 && first(globales) === :tardia &&
                                                         last(globales) === :temprana && s !== nothing,
            "hjb_queda_cerca_de_la_global" => max(hb.dif_rel, ha.dif_rel) <= TOL_HJB_RAMAS,
            "hjb_elige_la_rama_global" => hb.elige_la_global && ha.elige_la_global,
            "la_primera_accion_de_hjb_es_la_de_la_rama_global" => hb.u0_calza && ha.u0_calza))
    ts = range(0.0, emp.p.T, length = 801)
    d = (P0 = collect(Float64, P0s), Jt = [Jo(f.temprana) for f in fs], Jl = [Jo(f.tardia) for f in fs], salto = s,
         hjb = [(hb.P0, hb.V0), (ha.P0, ha.V0)], t = collect(ts),
         Ut = control_pmp(emp.temprana.r, emp.p).(ts), Ul = control_pmp(emp.tardia.r, emp.p).(ts),
         qmax = emp.p.qmax, T = emp.p.T, P0emp = P0_EMPATE)
    o, d
end

# Las cifras del §5.5: un \newcommand por número de dos_ramas.json, con prefijo `ram` y el mismo recorrido que
# cifras_informe (los criterios, los strings y las series largas quedan fuera).
function cifras_ramas(o)
    c = Pair{String, String}[]
    fuera = Tuple{String, String}[]
    _recorrer!(c, fuera, "ram", String[], o)
    # Los parámetros de diseño (la familia y los P0 elegidos) se escriben como parámetro: 0,45 y no 0,4500.
    diseno = Dict("ramParametros" * trozo_nombre(k) => v for (k, v) in o["parametros"])
    diseno["ramEmpatePCero"] = o["empate"]["P0"]
    diseno["ramHjbBajaPCero"] = o["hjb"]["baja"]["P0"]
    diseno["ramHjbAltaPCero"] = o["hjb"]["alta"]["P0"]
    [k => (haskey(diseno, k) ? g(diseno[k]) : v) for (k, v) in c]
end

const TAM_RAMAS = (w = 150.0, h = 98.8, sep = 52.0)

# Figura del §5.5: a la izquierda, J de cada rama contra P0, con el salto y el valor de HJB; a la derecha, el
# caudal de las dos ramas en el empate, dos estrategias opuestas con casi el mismo costo.
function figura_dos_ramas(io, d)
    s = TAM_RAMAS
    sel(y) = [(a, b) for (a, b) in zip(d.P0, y) if b !== nothing]
    print(io, COLORES, "\\begin{tikzpicture}\n\\begin{axis}[", EJE, ", width=", s.w, "pt, height=", s.h, "pt, ",
          "xlabel={presión inicial \$P_0\$}, ylabel={costo \$J\$}, ",
          "legend style={at={(0.5,1.03)}, anchor=south, legend columns=3}]\n")
    for (y, trazo, rotulo) in ((d.Jt, "k-", "temprana"), (d.Jl, "C1--", "tardía"))
        xy = sel(y)
        curva(io, trazo, first.(xy), last.(xy); extra = ", mark=*, mark size=1.1pt, mark options={solid}")
        print(io, "\\addlegendentry{", rotulo, "}\n")
    end
    print(io, "\\addplot[rojo, only marks, mark=square*, mark size=1.8pt] table[row sep=\\\\] {x y\\\\\n")
    for (a, b) in d.hjb
        @printf(io, "%.6g %.6g\\\\\n", a, b)
    end
    print(io, "};\n\\addlegendentry{HJB}\n")
    if d.salto !== nothing
        print(io, "\\draw[gris40, dotted, line width=0.8pt] ({axis cs:", d.salto, ",0} |- {rel axis cs:0,0}) -- ({axis cs:",
              d.salto, ",0} |- {rel axis cs:0,1});\n")
    end
    print(io, "\\end{axis}\n\\begin{axis}[", EJE, ", at={(", s.w + s.sep, "pt,0pt)}, width=", s.w, "pt, height=", s.h, "pt, ",
          "ylabel={caudal \$U\$}, enlarge y limits=false, ymin=-0.05, ymax=", d.qmax + 0.25, ", ",
          "legend style={at={(0.5,1.03)}, anchor=south, legend columns=2}]\n")
    curva(io, "k-", d.t, d.Ut)
    print(io, "\\addlegendentry{temprana}\n")
    curva(io, "C1--", d.t, d.Ul)
    print(io, "\\addlegendentry{tardía}\n")
    print(io, "\\draw[gris40, dotted, line width=0.8pt] ({rel axis cs:0,0} |- {axis cs:0,", d.qmax,
          "}) -- ({rel axis cs:1,0} |- {axis cs:0,", d.qmax, "});\n")
    # Bajo la línea, en τ = 3T/8: entre el corte de la rama temprana y la subida de la tardía no pasa ninguna curva,
    # y sobre la línea el rótulo chocaba con el borde del eje a tamaño de póster (28-nov).
    print(io, "\\node[anchor=north, yshift=-2pt, font=\\scriptsize, text=gris30] at (axis cs:",
          3d.T / 8, ",", d.qmax, ") {\$q_{\\max}\$};\n")
    print(io, "\\end{axis}\n\\end{tikzpicture}%\n")
end

function escribir_figura_dos_ramas(d, dir)
    mkpath(dir)
    archivo = joinpath(dir, "dos-ramas.tex")
    open(archivo, "w") do io
        println(io, "% Escrito por el paquete Fractura (src/dos_ramas.jl). No editar a mano.")
        figura_dos_ramas(io, d)
    end
    println("figuras: dos-ramas.tex, $(round(Int, filesize(archivo) / 1024)) KB")
    archivo
end
