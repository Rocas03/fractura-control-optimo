# julia/calibracion_teniente.jl
# Por qué el caso base queda adimensional: con los datos de El Teniente que hay publicados, la estimación de
# tenacidad de una grieta plana (KGD, sin filtración) da una semilongitud muy superior al supuesto de diseño de la mina.
# Apertura de la KGD con presión neta p uniforme: w(x) = (4p/E')√(L² − x²), área (2π/E') p L²; propagación en
# K_I = p√(πL) = K_Ic. Con V = H·área queda L^{3/2} = V E' / (2√π H K_Ic).
# Entradas con fuente: E y ν (Zepeda y Krstulovic 2019, p. 247), caudal (Mejia et al. 2022, Tabla 1).
# Supuestos sin fuente: K_Ic, la altura H y los 30 min de inyección. Escribe final/resultados/calibracion_teniente.json.
# Uso, desde la raíz del repositorio: julia/bin/jl --project=julia julia/calibracion_teniente.jl
using Fractura, JSON, Test
const F = Fractura

E, ν = 53e9, 0.2
Ep = E / (1 - ν^2)
Q, t_iny = 0.0063, 30 * 60.0
V = Q * t_iny
H, KIc = 40.0, 2e6
L_diseno = 20.0

L = (V * Ep / (2 * sqrt(pi) * H * KIc))^(2 / 3)
p_neta(ℓ) = KIc / sqrt(pi * ℓ)
# La tenacidad aparente que haría falta para que la misma inyección se detenga en la semilongitud de diseño.
KIc_para_diseno = V * Ep / (2 * sqrt(pi) * H * L_diseno^1.5)

res = Dict{String, Any}("E_GPa" => E / 1e9, "nu" => ν, "E_prima_GPa" => Ep / 1e9, "caudal_L_s" => 1000Q,
                        "minutos" => t_iny / 60, "volumen_m3" => V, "H_m" => H, "KIc_MPa_raiz_m" => KIc / 1e6,
                        "L_m" => L, "L_diseno_m" => L_diseno, "p_neta_en_L_diseno_MPa" => p_neta(L_diseno) / 1e6,
                        "factor_KIc_para_diseno" => KIc_para_diseno / KIc, "cociente_L" => L / L_diseno)
res["criterios"] = Dict{String, Any}(
    # La fórmula, de vuelta: con L, la presión de propagación y el volumen de la elipse reproducen V.
    "volumen_de_vuelta" => isapprox(H * 2pi * p_neta(L) * L^2 / Ep, V; rtol = 1e-12),
    "factor_es_cociente_a_la_tres_medios" => isapprox(KIc_para_diseno / KIc, (L / L_diseno)^1.5; rtol = 1e-12),
)
println("calibracion_teniente: V = ", V, " m³, L = ", L, " m, factor K_Ic = ", KIc_para_diseno / KIc)
@testset "criterios de la calibración" begin
    for (k, v) in sort(collect(res["criterios"]); by = first)
        @testset "$k" begin
            @test v === true
        end
    end
end;
open(joinpath(F.RES_FINAL, "calibracion_teniente.json"), "w") do io
    write(io, JSON.json(res; pretty = 2), "\n")
end
println("escrito: ", joinpath("final", "resultados", "calibracion_teniente.json"))
