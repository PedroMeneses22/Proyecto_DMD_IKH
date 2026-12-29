# =============================================================================
# Simulación de Inestabilidad de Kelvin-Helmholtz
# Método pseudo-espectral 2D con vorticidad
# Por Pedro Damian Meneses Orozco
# Facultad de Ciencias 
#
# Uso:
#   julia --project=. inestabilidad_kh.jl [caso] [carpeta_de_salida]
# Sin argumentos corre el caso "base". Los casos se definen en CASOS.
# =============================================================================

using FFTW
using LinearAlgebra
using Printf
using Plots

# =============================================================================
# PARÁMETROS
# =============================================================================

Base.@kwdef struct Parametros
    n_vortices::Int  = 1        # Longitudes de onda de la perturbación en Lx
    Nx::Int          = 256      # Puntos en x
    Ny::Int          = 256      # Puntos en y
    Lx::Float64      = 2π       # Longitud del dominio en x (periódico)
    Ly::Float64      = 2π       # Longitud del dominio en y (periódico)
    ν::Float64       = 1e-4     # Viscosidad cinemática
    U0::Float64      = 1.0      # Velocidad de cizallamiento
    δ::Float64       = 0.1      # Espesor de la capa de mezcla
    ε::Float64       = 0.01     # Amplitud de la perturbación inicial
    ε_sub::Float64   = 0.0      # Amplitud del subarmónico (una onda en Lx)
    φ_sub::Float64   = 0.0      # Fase del subarmónico
    h_capas::Float64 = 0.0      # Separación entre dos capas opuestas (0 = una capa)
    φ_capa2::Float64 = π        # Desfase de la segunda capa (π = vórtices alternados)
    dt::Float64      = 5e-4     # Paso temporal
    T::Float64       = 25.0     # Tiempo total de simulación
    dt_save::Float64 = 0.1      # Tiempo entre datos (y cuadros) guardados
    cuadros::Vector{Float64} = Float64[]  # Tiempos para la figura cuadros.png
end

# Con n_vortices > 1 y ε_sub = 0 los vórtices son copias exactas y nunca se
# fusionan: hace falta el subarmónico para romper esa simetría. Un dominio
# más alto (Ly mayor que la separación entre vórtices) adelanta la fusión.
const CASOS = Dict(
    "base"    => Parametros(),
    "nu1e-2"  => Parametros(δ=0.2, ν=1e-2, T=20.0),
    "nu1e-3"  => Parametros(δ=0.2, ν=1e-3, T=20.0),
    "nu1e-4"  => Parametros(δ=0.2, ν=1e-4, T=20.0),
    "nu1e-5"  => Parametros(δ=0.2, ν=1e-5, T=20.0),
    "2v"      => Parametros(n_vortices=2, Nx=512, Lx=4π),
    "fusion"  => Parametros(n_vortices=2, Ny=512, Ly=4π, δ=0.2, ε=0.05,
                            ε_sub=0.05, φ_sub=0.0, dt=4e-3, T=40.0, dt_save=0.2,
                            cuadros=[8.0, 12.0, 16.0, 40.0]),
    "chorro"  => Parametros(n_vortices=2, Ny=512, Ly=4π, δ=0.15, ε=0.05,
                            ε_sub=0.02, h_capas=1.0, ν=4e-4, dt=4e-3, T=40.0,
                            dt_save=0.2, cuadros=[6.0, 10.0, 20.0, 27.0]),
)

function carpeta_salida(p)
    sub = p.ε_sub == 0 ? "" : "_sub$(p.ε_sub)"
    capas = p.h_capas == 0 ? "" : "_h$(p.h_capas)"
    return "resultados/$(p.n_vortices)v_delta$(p.δ)_eps$(p.ε)$(sub)$(capas)_nu$(p.ν)_t$(p.T)"
end

# =============================================================================
# GRILLA, NÚMEROS DE ONDA Y ARREGLOS DE TRABAJO
# El campo ω[j,i] es real, así que se usa rfft: solo se guardan los modos con
# ky ≥ 0 y los demás son sus complejos conjugados.
# =============================================================================

struct Malla{P,Q}
    x::Vector{Float64}
    y::Vector{Float64}
    KX::Matrix{Float64}
    KY::Matrix{Float64}
    K2::Matrix{Float64}
    K2inv::Matrix{Float64}      # 1/K², con 0 en el modo medio
    mask::BitMatrix             # Dealiasing (regla de los 2/3)
    peso::Matrix{Float64}       # 2 en los modos que representan a su conjugado
    plan_fwd::P
    plan_inv::Q
    esp::Matrix{ComplexF64}     # Arreglo de trabajo espectral
    u::Matrix{Float64}
    v::Matrix{Float64}
    dωdx::Matrix{Float64}
    dωdy::Matrix{Float64}
end

function Malla(p::Parametros)
    (; Nx, Ny, Lx, Ly) = p
    x = [Lx * i / Nx for i in 0:Nx-1]
    y = [Ly * j / Ny - Ly/2 for j in 0:Ny-1]  # centrado en 0

    kx_vec = fftfreq(Nx, Nx / Lx) .* 2π
    ky_vec = rfftfreq(Ny, Ny / Ly) .* 2π
    KX = [kx for ky in ky_vec, kx in kx_vec]
    KY = [ky for ky in ky_vec, kx in kx_vec]
    K2 = KX.^2 .+ KY.^2
    K2inv = [k2 == 0 ? 0.0 : 1/k2 for k2 in K2]

    # Elimina los modos altos que generan aliasing en los productos no lineales
    mask = (abs.(KX) .<= 2/3 * maximum(abs, kx_vec)) .&
           (abs.(KY) .<= 2/3 * maximum(abs, ky_vec))

    peso = fill(2.0, size(K2))
    peso[1, :] .= 1.0                       # ky = 0
    iseven(Ny) && (peso[end, :] .= 1.0)     # Nyquist

    real0() = zeros(Ny, Nx)
    esp = zeros(ComplexF64, size(K2))
    return Malla(x, y, KX, KY, K2, K2inv, mask, peso,
                 plan_rfft(real0(); flags=FFTW.MEASURE),
                 plan_irfft(copy(esp), Ny; flags=FFTW.MEASURE),
                 esp, real0(), real0(), real0(), real0())
end

# =============================================================================
# CONDICIÓN INICIAL
# Perfil de tangente hiperbólica + perturbación con n_vortices ondas en el
# dominio (k = 2π*n_vortices/Lx) + subarmónico opcional (k = 2π/Lx).
# Ojo: el modo más inestable es k* ≈ 0.45/δ.
# =============================================================================

# Vorticidad de una capa centrada en y = 0; φ desfasa su perturbación
function capa(p, x, y, φ)
    (; U0, δ, ε, ε_sub, φ_sub, Lx, n_vortices) = p
    # Vorticidad base: -dU/dy = -U0/δ * sech²(y/δ)
    return (-U0 / δ + ε * cos(n_vortices*2π * x / Lx + φ) +
            ε_sub * cos(2π * x / Lx + φ_sub + φ)) * sech(y / δ)^2
end

# Con h_capas > 0 hay dos capas opuestas (un chorro):
#   U = U0 [tanh((y + h/2)/δ) - tanh((y - h/2)/δ) - 1]
# Este perfil sí es periódico en y. El de una sola capa no lo es: al descartar
# el modo medio de ω se le suma un flujo lineal de fondo.
function condicion_inicial(p, m)
    h = p.h_capas
    h == 0 && return [capa(p, x, y, 0.0) for y in m.y, x in m.x]
    return [capa(p, x, y + h/2, 0.0) - capa(p, x, y - h/2, p.φ_capa2)
            for y in m.y, x in m.x]
end

# =============================================================================
# DERIVADA TEMPORAL (lado derecho de ∂ω/∂t), en espacio espectral
# Ecuación de vorticidad: ∂ω/∂t = - u·∇ω + ν∇²ω
# En espectral: û = ∂ψ/∂y, v̂ = -∂ψ/∂x, ψ̂ = ω̂/K²
# =============================================================================

function rhs!(dω_hat, ω_hat, m, ν)
    (; KX, KY, K2, K2inv, mask, plan_fwd, plan_inv, esp, u, v, dωdx, dωdy) = m

    # Velocidades y gradiente de vorticidad: derivar en espectral, ir al físico
    # (la transformada inversa sobrescribe esp)
    @. esp =  im * KY * K2inv * ω_hat;  mul!(u, plan_inv, esp)
    @. esp = -im * KX * K2inv * ω_hat;  mul!(v, plan_inv, esp)
    @. esp =  im * KX * ω_hat;          mul!(dωdx, plan_inv, esp)
    @. esp =  im * KY * ω_hat;          mul!(dωdy, plan_inv, esp)

    # Término advectivo (no lineal) u·∇ω en físico, y de vuelta al espectral
    @. u = u * dωdx + v * dωdy
    mul!(esp, plan_fwd, u)

    # -(advección con dealiasing) + difusión
    @. dω_hat = -esp * mask - ν * K2 * ω_hat
    return nothing
end

# =============================================================================
# INTEGRADOR RK4
# =============================================================================

function rk4_step!(ω_hat, k, tmp, suma, dt, m, ν)
    rhs!(k, ω_hat, m, ν);  @. suma  = k;      @. tmp = ω_hat + dt/2 * k
    rhs!(k, tmp, m, ν);    @. suma += 2 * k;  @. tmp = ω_hat + dt/2 * k
    rhs!(k, tmp, m, ν);    @. suma += 2 * k;  @. tmp = ω_hat + dt * k
    rhs!(k, tmp, m, ν);    @. suma += k
    @. ω_hat = (ω_hat + dt/6 * suma) * m.mask
    return nothing
end

# =============================================================================
# DIAGNÓSTICOS (promedios sobre el dominio)
# =============================================================================

# Energía de cada modo: ½K²|ψ̂|² = ½|ω̂|²/K²
energia_modos(ω_hat, m) =
    0.5 .* m.peso .* m.K2inv .* abs2.(ω_hat) ./ (length(m.x) * length(m.y))^2

energia_cinetica(ω_hat, m) = sum(energia_modos(ω_hat, m))

enstrofia(ω_hat, m) =
    0.5 * sum(m.peso .* abs2.(ω_hat)) / (length(m.x) * length(m.y))^2

function espectro_energia(ω_hat, m; n_bins=59)
    E_hat = energia_modos(ω_hat, m)
    k_mag = sqrt.(m.K2)
    ancho = maximum(k_mag) / n_bins
    E_k = zeros(n_bins)
    for i in eachindex(E_hat)
        E_k[min(floor(Int, k_mag[i] / ancho) + 1, n_bins)] += E_hat[i]
    end
    return [(i - 0.5) * ancho for i in 1:n_bins], E_k
end

# =============================================================================
# SIMULACIÓN
# =============================================================================

function simular(p::Parametros; data_file=devnull, mostrar=true)
    m = Malla(p)
    ω_hat = m.plan_fwd * condicion_inicial(p, m)
    k, tmp, suma = similar(ω_hat), similar(ω_hat), similar(ω_hat)

    Nt     = round(Int, p.T / p.dt)
    n_save = round(Int, p.dt_save / p.dt)
    tiempos, energias, enstrofias = Float64[], Float64[], Float64[]
    frames = Matrix{Float32}[]

    println(data_file, "# t     E(t)    Z(t)")
    println(data_file, "# nu = $(p.ν)  delta = $(p.δ)  eps = $(p.ε)  U0 = $(p.U0)")
    p.ε_sub == 0 || println(data_file, "# eps_sub = $(p.ε_sub)  fase_sub = $(p.φ_sub)")
    p.h_capas == 0 || println(data_file, "# h_capas = $(p.h_capas)  fase_capa2 = $(p.φ_capa2)")

    t_inicio = time()
    for n in 1:Nt
        rk4_step!(ω_hat, k, tmp, suma, p.dt, m, p.ν)
        if n % n_save == 0
            t = n * p.dt
            E = energia_cinetica(ω_hat, m)
            Z = enstrofia(ω_hat, m)
            isfinite(E) || error("La simulación divergió en t = $t; reduce dt")
            push!(tiempos, t); push!(energias, E); push!(enstrofias, Z)
            push!(frames, m.plan_inv * copy(ω_hat))
            @printf(data_file, "%.6f  %.10e  %.10e\n", t, E, Z)
            mostrar && @printf("  t = %6.2f  |  E = %.4e  |  Z = %.4e  |  %.1f s\n",
                               t, E, Z, time() - t_inicio)
        end
    end
    return (; m, ω_hat, tiempos, energias, enstrofias, frames)
end

# =============================================================================
# GRÁFICAS
# =============================================================================

function graficar_vorticidad(p, m, frame, t; kwargs...)
    escala = max(p.Lx, p.Ly)
    clim = p.U0 / p.δ       # |ω| no puede superar por mucho su valor inicial
    return heatmap(m.x, m.y, frame;
        clim=(-clim, clim), color=:RdBu, xlabel="x", ylabel="y",
        title=@sprintf("ω(x,y)   t = %.2f", t), aspect_ratio=:equal,
        xlims=(0, p.Lx), ylims=(-p.Ly/2, p.Ly/2), colorbar_title="ω",
        size=(round(Int, 200 + 450*p.Lx/escala), round(Int, 120 + 480*p.Ly/escala)),
        kwargs...)
end

function graficar_espectro(ω_hat, m)
    k_centers, E_k = espectro_energia(ω_hat, m)
    valid = E_k .> 0
    k_val, E_val = k_centers[valid], E_k[valid]
    p3 = plot(k_val, E_val,
        xlabel="Número de onda k", ylabel="E(k)",
        title="Espectro de energía (t final)",
        lw=2, color=:darkorange, legend=false,
        xscale=:log10, yscale=:log10, size=(700, 400))
    # Referencia ley k^(-3) (turbulencia 2D)
    if length(k_val) > 10
        k_ref = k_val[5:end-5]
        plot!(p3, k_ref, E_val[5] .* (k_ref ./ k_val[5]).^(-3),
              lw=1.5, ls=:dash, color=:gray, label="k⁻³")
    end
    return p3
end

function guardar_graficas(p, r, dir)
    base = "delta$(p.δ)_eps$(p.ε)_nu$(p.ν)"

    savefig(graficar_espectro(r.ω_hat, r.m), joinpath(dir, "espectro.png"))

    p1 = plot(r.tiempos, r.energias,
        xlabel="Tiempo", ylabel="Energía cinética E(t)",
        title="Evolución de la energía cinética",
        lw=2, color=:steelblue, legend=false, yscale=:log10, size=(700, 400))
    savefig(p1, joinpath(dir, "en_$(base).png"))

    p2 = plot(r.tiempos, r.enstrofias,
        xlabel="Tiempo", ylabel="Enstrofía Z(t)",
        title="Evolución de la enstrofía",
        lw=2, color=:crimson, legend=false, size=(700, 400))
    savefig(p2, joinpath(dir, "ens_$(base).png"))

    # Figura con algunos instantes
    if !isempty(p.cuadros)
        # Con una capa se recorta la zona sin vórtices
        ymax = p.h_capas == 0 ? min(p.Lx, p.Ly) / 2 : p.Ly / 2
        paneles = map(p.cuadros) do t
            i = argmin(abs.(r.tiempos .- t))
            graficar_vorticidad(p, r.m, r.frames[i], r.tiempos[i];
                                colorbar=false, ylims=(-ymax, ymax),
                                title=@sprintf("t = %.0f", r.tiempos[i]))
        end
        fig = plot(paneles...; layout=(1, length(paneles)), size=(320*length(paneles), round(Int, 100 + 240 * 2ymax/p.Lx)),
                   bottom_margin=5Plots.mm, left_margin=4Plots.mm)
        savefig(fig, joinpath(dir, "cuadros.png"))
    end

    # Animación del campo de vorticidad
    anim = @animate for (t, frame) in zip(r.tiempos, r.frames)
        graficar_vorticidad(p, r.m, frame, t)
    end
    gif(anim, joinpath(dir, "kh_$(base).gif"), fps=10)
end

# =============================================================================
# MAIN
# =============================================================================

function main(args)
    nombre = isempty(args) ? "base" : args[1]
    haskey(CASOS, nombre) ||
        error("Caso \"$nombre\" no existe. Opciones: $(join(sort(collect(keys(CASOS))), ", "))")
    p = CASOS[nombre]
    dir = length(args) > 1 ? args[2] : carpeta_salida(p)
    mkpath(dir)

    println("="^60)
    println(" Kelvin-Helmholtz — Simulación Pseudo-Espectral 2D")
    println("="^60)
    println("  Caso:        $nombre")
    println("  Grid:        $(p.Nx) × $(p.Ny)")
    println("  Re ~ $(round(Int, p.U0*2π/p.ν))")
    println("  dt = $(p.dt),  T = $(p.T),  pasos = $(round(Int, p.T/p.dt))")
    println("  Espesor de la capa: δ = $(p.δ)")
    println("  Amplitud de la perturbación: ε = $(p.ε)")
    println("  Amplitud del subarmónico: ε_sub = $(p.ε_sub)")
    p.h_capas == 0 || println("  Separación entre capas: h = $(p.h_capas)")
    println("="^60)

    r = open(joinpath(dir, "diagnosticos.dat"), "w") do data_file
        simular(p; data_file)
    end

    println("\nSimulación completada. Generando visualizaciones...")
    guardar_graficas(p, r, dir)
    println("¡Listo! Archivos guardados en $dir")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
