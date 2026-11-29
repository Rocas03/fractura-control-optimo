# julia/hjb_641.jl
# La cuarta malla de HJB (641 × 641, 160 pasos, 321 controles), corrida aparte porque tarda unos 200 s y la suite
# no la necesita. Escribe final/resultados/hjb_641.json, que cifras_informe.jl publica con el prefijo `hjbf`.
# Va después de regenerar_final.jl: compara contra la malla 321 de final/resultados/objetivo4_hjb.json.
# Uso, desde la raíz del repositorio: julia/bin/jl --project=julia julia/hjb_641.jl
using Fractura, JSON, Test
const F = Fractura

p = F.Par()
x0 = [p.ℓ0, p.P0]
rd = F.resolver(p, F.SEMILLA)
Jstar = rd["J"]
o4 = JSON.parsefile(joinpath(F.RES_FINAL, "objetivo4_hjb.json"))
fina = o4["niveles"][end]

nl, nP, nt, nu = 641, 641, 160, 321
sol, lc, t_hjb, t_lc = F.correr_nivel(p, nl, nP, nt, nu)
i0 = argmin(abs.(sol.ejes[1] .- x0[1]))
j0 = argmin(abs.(sol.ejes[2] .- x0[2]))
es_nodo = abs(sol.ejes[1][i0] - x0[1]) < 1e-12 && abs(sol.ejes[2][j0] - x0[2]) < 1e-12
V0 = sol.V[1][i0, j0]
us = [F.ustar(F.x2(y), F.ζ2(y), p) for y in rd["sol"].(lc.t)]

res = Dict{String, Any}("nl" => nl, "nP" => nP, "nt" => nt, "n_controles" => nu, "J_disparo" => Jstar,
                        "V0" => V0, "V0_menos_J" => V0 - Jstar, "e_V" => abs(V0 - Jstar),
                        "J_lc" => lc.J, "dJ_lc" => lc.J - Jstar, "sup_dU" => maximum(abs, lc.U .- us),
                        "max_U_lc" => maximum(lc.U))
res["criterios"] = Dict{String, Any}(
    "x0_es_nodo" => es_nodo,
    "mismo_J_que_objetivo4" => Jstar == o4["J_disparo"],
    # La serie 161/321 baja por arriba; la malla 641 sigue por arriba y más cerca.
    "valor_por_arriba_y_mas_cerca_que_321" => V0 > Jstar && abs(V0 - Jstar) < fina["e_V"],
    "lazo_mas_cerca_que_321" => abs(lc.J - Jstar) < abs(fina["dJ_lc"]),
)
println("hjb_641: ", round(t_hjb, digits = 1), " s · V0 − J* = ", V0 - Jstar, " · J_lc − J* = ", lc.J - Jstar)
@testset "criterios de la malla 641" begin
    for (k, v) in sort(collect(res["criterios"]); by = first)
        @testset "$k" begin
            @test v === true
        end
    end
end;
open(joinpath(F.RES_FINAL, "hjb_641.json"), "w") do io
    write(io, JSON.json(res; pretty = 2), "\n")
end
println("escrito: ", joinpath("final", "resultados", "hjb_641.json"))
