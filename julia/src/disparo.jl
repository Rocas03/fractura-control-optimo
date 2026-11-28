# Pontryagin por disparo: se adivina ζ(0), se integra el sistema extremal con U = U*(x, ζ) y se ajusta ζ(0)
# con Newton hasta cumplir las condiciones en T. Si el disparo simple no llega a la tolerancia, que con n grande
# pasa porque la sensibilidad a ζ(0) crece como exp(∫ nF/P), se sigue con disparo múltiple desde donde se estancó.
const TOL_RESIDUO = 1e-10
const TRAMOS_MULTIPLE = 20

# Lado derecho del sistema extremal en (x, ζ), sin el costo corriente.
function campo_extremal(y, p)
    x, ζ = x2(y), ζ2(y)
    u = ustar(x, ζ, p)
    vcat(f(x, u, p), -∂f(x, u, p)' * ζ + ∂L(x, p))
end

# Estado, adjunto y costo corriente acumulado, desde y0 = (x, ζ, costo) en el intervalo tspan.
function extremal_desde(y0, p, tspan)
    integrar(SVector{5}(y0), tspan) do y, _
        x, ζ = x2(y), ζ2(y)
        u = ustar(x, ζ, p)
        vcat(f(x, u, p), -∂f(x, u, p)' * ζ + ∂L(x, p), SVector(L(x, u, p)))
    end
end

# Lo mismo desde x(0) y ζ(0) = z0 en todo [0, T].
extremal(z0, p) = extremal_desde(SVector(p.ℓ0, p.P0, z0[1], z0[2], 0.0), p, (0.0, p.T))

# Extremal armado con los tramos del disparo múltiple, cada uno integrado desde su nodo. Con n grande un solo
# tramo desde ζ(0) se aparta del extremal aunque ζ(0) sea el bueno, así que lo que se reporta sale de acá.
struct ExtremalTramos{S}
    tk::Vector{Float64}
    tramos::Vector{S}
end

(e::ExtremalTramos)(τ) = e.tramos[clamp(searchsortedlast(e.tk, τ), 1, length(e.tramos))](τ)

function extremal_tramos(z, tk, p)
    M = length(tk) - 1
    y = SVector(p.ℓ0, p.P0, z[1], z[2], 0.0)
    tramos = []
    for k in 1:M
        s = extremal_desde(y, p, (tk[k], tk[k+1]))
        push!(tramos, s)
        k < M && (y = SVector(z[3+4(k-1):2+4k]..., s.u[end][5]))
    end
    ExtremalTramos(collect(float.(tk)), identity.(tramos))
end

# Condiciones en T sobre el vector (ℓ, P, ζℓ, ζP) final. Penalizado: ζℓ(T) = -wT(ℓ(T) - ℓd). Terminal
# (ℓ(T) = ℓd fijo): ζℓ(T) libre. En ambos, ζP(T) = 0 por transversalidad.
condicion_T(yT, p, variante) =
    variante == :penalizado ? SVector(yT[3] + p.wT * (yT[1] - p.ℓd), yT[4]) : SVector(yT[1] - p.ℓd, yT[4])

residuo(z0, p, variante) = condicion_T(extremal(z0, p).u[end], p, variante)

# Disparo múltiple con M tramos iguales: las incógnitas son ζ(0) y (x, ζ) en los M - 1 nodos interiores; el
# residuo junta los saltos en los nodos y las condiciones en T. Los nodos se siembran con el extremal desde z0.
function multiple(z0, p, variante; M = TRAMOS_MULTIPLE, tol = 1e-12, maxit = 40)
    tk = range(0.0, p.T, length = M + 1)
    g = (y, _) -> campo_extremal(y, p)
    s = integrar(g, SVector(p.ℓ0, p.P0, z0[1], z0[2]), (0.0, p.T))
    z = vcat(collect(z0), reduce(vcat, [collect(s(t)) for t in tk[2:end-1]]))
    function res(z)
        y = SVector(p.ℓ0, p.P0, z[1], z[2])
        out = Float64[]
        for k in 1:M
            yT = integrar(g, y, (tk[k], tk[k+1])).u[end]
            if k < M
                yn = SVector{4}(z[3+4(k-1):2+4k])
                append!(out, yT - yn)
                y = yn
            else
                append!(out, condicion_T(yT, p, variante))
            end
        end
        out
    end
    r = res(z)
    for _ in 1:maxit
        maximum(abs, r) < tol && break
        Jm = reduce(hcat, [(e = zeros(length(z)); δ = 1e-7 * max(1.0, abs(z[j])); e[j] = δ;
                            (res(z + e) - res(z - e)) / 2δ) for j in eachindex(z)])
        Δ = Jm \ r
        t = 1.0
        while t > 1e-6
            zn = z - t * Δ
            rn = try res(zn) catch; fill(Inf, length(r)) end
            if maximum(abs, rn) < maximum(abs, r)
                z, r = zn, rn
                break
            end
            t /= 2
        end
        t <= 1e-6 && break
    end
    (; u = z[1:2], residuo = maximum(abs, r), z, tk)
end

# Instantes en que el caudal libre ζP / (wq D) cruza 0 o qmax, es decir, donde la proyección empieza o deja de
# actuar. Se descarta el cruce en T, que siempre existe porque ζP(T) = 0.
function conmutaciones(s, p; npts = 4001)
    t = range(0.0, p.T, length = npts)
    w(τ) = (y = s(τ); ulibre(x2(y), ζ2(y), p))
    W = w.(t)
    out = Float64[]
    for nivel in (0.0, p.qmax), i in 1:npts-1
        sign(W[i] - nivel) * sign(W[i+1] - nivel) < 0 && push!(out, raiz(τ -> w(τ) - nivel, t[i], t[i+1]))
    end
    sort(filter(τ -> p.T - τ > 1e-6, out))
end

# Resuelve el disparo y reporta J, el residuo y cuánto oscila H, que en un extremal autónomo debe ser constante.
# "norma_residuo" es el del método que cerró: el simple, o el múltiple si hizo falta ("metodo" lo dice);
# "residuo_simple" es siempre el del disparo simple desde el ζ(0) final. Si cerró el múltiple, la solución densa,
# J, el estado final y H salen de sus tramos.
function resolver(p, semilla, variante = :penalizado)
    variante in (:penalizado, :terminal) || throw(ArgumentError(string(variante)))
    r = newton2(z -> residuo(z, p, variante), semilla)
    z0, metodo, mensaje = r.u, "simple", r.retcode
    res_simple = maximum(abs, residuo(z0, p, variante))
    norma = res_simple
    s = extremal(z0, p)
    if res_simple >= TOL_RESIDUO
        m = multiple(z0, p, variante)
        z0, metodo, norma = m.u, "multiple", m.residuo
        mensaje = norma < TOL_RESIDUO ? "Success" : "Stalled"
        res_simple = maximum(abs, residuo(z0, p, variante))
        s = extremal_tramos(m.z, m.tk, p)
    end
    yT = s(p.T)
    J = yT[5] + (variante == :penalizado ? Φ(yT, p) : 0.0)
    Hs = [(y = s(τ); H(x2(y), ζ2(y), ustar(x2(y), ζ2(y), p), p)) for τ in range(0.0, p.T, length = 401)]
    Dict("exito" => norma < TOL_RESIDUO, "mensaje" => mensaje, "metodo" => metodo, "z0" => z0, "J" => J,
         "ell_T" => yT[1], "P_T" => yT[2], "zeta_ell_T" => yT[3], "norma_residuo" => norma,
         "residuo_simple" => res_simple, "H_oscilacion" => maximum(Hs) - minimum(Hs),
         "conmutaciones" => conmutaciones(s, p), "sol" => s)
end
