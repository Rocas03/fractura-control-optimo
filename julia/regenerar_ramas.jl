# julia/regenerar_ramas.jl
# Regenera el §5.5 del informe final, las dos ramas: final/resultados/dos_ramas.json, final/figuras/dos-ramas.tex
# y final/informe/cifras-ramas.tex. No toca los otros json de final/ ni avance/.
# Uso, desde la raíz del repositorio: julia/bin/jl --project=julia julia/regenerar_ramas.jl
# RAMAS_SALIDA cambia la raíz de escritura.
using Fractura, JSON, Test
const F = Fractura

# Si el módulo no trae dos_ramas, se carga el archivo indicado en RAMAS_FUENTE.
isdefined(F, :dos_ramas) || Base.include(F, ENV["RAMAS_FUENTE"])

const SALIDA = get(ENV, "RAMAS_SALIDA", F.RAIZ)

t = @elapsed (o, d) = F.dos_ramas()
println("dos_ramas: ", round(t, digits = 1), " s · criterios:")
for (k, v) in sort(collect(o["criterios"]); by = first)
    println("  ", rpad(k, 52), v)
end

# La corrida se detiene si un criterio da falso, antes de escribir nada.
@testset "criterios de las dos ramas" begin
    for (k, v) in sort(collect(o["criterios"]); by = first)
        @testset "$k" begin
            @test v === true
        end
    end
end;

res = joinpath(SALIDA, "final", "resultados")
mkpath(res)
open(joinpath(res, "dos_ramas.json"), "w") do io
    write(io, JSON.json(o; pretty = 2), "\n")
end
println("escrito: ", joinpath(res, "dos_ramas.json"))
F.escribir_figura_dos_ramas(d, joinpath(SALIDA, "final", "figuras"))
F.escribir_cifras(F.cifras_ramas(o), joinpath(SALIDA, "final", "informe", "cifras-ramas.tex"); etiqueta = "cifras_ramas")
