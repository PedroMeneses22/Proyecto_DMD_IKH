# Reconstruye E(t) en los casos δ = 0.2 simulados antes de corregir la fórmula
# de la energía (faltaba el factor K²). La enstrofía guardada sí es correcta, y
#     dE/dt = -2ν Z',   Z' = Z - <ω>²/2   (sin el modo medio, que no aporta a u)
# así que E(t) = E(0) - 2ν ∫ Z' dt, con E(0) y Z(0) de la condición inicial.

using FFTW
using DelimitedFiles
using Plots
using Printf

const N, L, U0, δ, ε = 256, 2π, 1.0, 0.2, 0.01

function valores_iniciales()
    x = [L * i / N for i in 0:N-1]
    y = [L * j / N - L/2 for j in 0:N-1]
    ω = [(-U0/δ + ε * cos(xi)) * sech(yj/δ)^2 for yj in y, xi in x]
    k = fftfreq(N, N)
    K2 = [ky^2 + kx^2 for ky in k, kx in k]
    K2[1, 1] = Inf                       # descarta el modo medio
    E0 = 0.5 * sum(abs2.(fft(ω)) ./ K2) / N^4
    Z0 = 0.5 * sum(abs2, ω) / N^2
    Zm = 0.5 * (sum(ω) / N^2)^2
    return E0, Z0, Zm
end

function reconstruir(t, Z, ν)
    E0, Z0, Zm = valores_iniciales()
    E = similar(Z)
    ta, Za, Ea = 0.0, Z0, E0
    for i in eachindex(t)
        Ea -= 2ν * (t[i] - ta) * ((Za + Z[i]) / 2 - Zm)
        E[i] = Ea
        ta, Za = t[i], Z[i]
    end
    return E
end

# Validación: este caso se simuló con la fórmula ya corregida
ref = readdlm(joinpath(@__DIR__, "delta0.2_eps0.01_nu0.0001", "diagnosticos.dat"), comments=true)
err = maximum(abs.(reconstruir(ref[:, 1], ref[:, 3], 1e-4) .- ref[:, 2]))
@printf("Error máximo contra la simulación con ν=1e-4: %.2e\n", err)
err < 1e-6 || error("La reconstrucción no coincide con la simulación de referencia")

# (carpeta, archivo de datos, ν, gráficas de energía)
casos = [
    ("delta0.2_eps0.01_nu0.01",   "diagnosticos.dat",          1e-2, ["en_delta0.2_eps0.01.png"]),
    ("delta0.2_eps0.01_nu0.001",  "diagnosticos.dat",          1e-3, ["en_delta0.2_eps0.01_nu0.001.png"]),
    ("delta0.2_eps0.01_nu0.0001", "diagnosticos_nu0.0001.dat", 1e-4, ["en_delta0.2_eps0.01.png"]),
    ("delta0.2_eps0.01_nu1.0e-5", "diagnosticos.dat",          1e-5, ["en_delta0.2_eps0.01.png", "en_delta0.2_eps0.01_nu1.0e-5.png"]),
]

for (carpeta, archivo, ν, graficas) in casos
    ruta = joinpath(@__DIR__, carpeta, archivo)
    data = readdlm(ruta, comments=true)
    t, Z = data[:, 1], data[:, 3]
    E = reconstruir(t, Z, ν)
    open(ruta, "w") do io
        println(io, "# t     E(t)    Z(t)")
        println(io, "# nu = $(ν)  delta = $(δ)  eps = $(ε)  U0 = $(U0)")
        println(io, "# E(t) reconstruida a partir de Z(t) con reconstruir_energia.jl")
        for i in eachindex(t)
            @printf(io, "%.6f  %.10e  %.10e\n", t[i], E[i], Z[i])
        end
    end
    p = plot(t, E, xlabel="Tiempo", ylabel="Energía cinética E(t)",
             title="Evolución de la energía cinética", lw=2, color=:steelblue,
             legend=false, yscale=:log10, size=(700, 400))
    for g in graficas
        savefig(p, joinpath(@__DIR__, carpeta, g))
    end
    @printf("ν = %.0e:  E(0.1) = %.5f  →  E(%.0f) = %.5f\n", ν, E[1], t[end], E[end])
end
