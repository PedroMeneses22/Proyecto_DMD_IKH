# Simulación de la Inestabilidad de Kelvin–Helmholtz mediante Métodos Pseudo-Espectrales

<p align="center">
  <img src="resultados/delta0.2_eps0.01_nu0.001/kh_delta0.2_eps0.01_nu0.001.gif" width="500">
</p>

## Descripción

Este proyecto implementa una simulación numérica de la inestabilidad de Kelvin–Helmholtz en un fluido bidimensional, incompresible y newtoniano utilizando métodos pseudo-espectrales basados en Transformadas Rápidas de Fourier (FFT).

La formulación empleada se basa en la ecuación de vorticidad–función de corriente, resolviendo la dinámica de la vorticidad sobre un dominio periódico cuadrado.

---

## Fundamento físico

La inestabilidad de Kelvin–Helmholtz aparece cuando existen capas de cizallamiento entre regiones de fluido que se desplazan con velocidades diferentes. Pequeñas perturbaciones en la interfaz pueden amplificarse y dar lugar a la formación de estructuras vorticales características.

Bajo las hipótesis de fluido bidimensional e incompresible,

$$
\nabla \cdot \mathbf{u} = 0,
$$

la evolución de la vorticidad está gobernada por

$$
\frac{\partial \omega}{\partial t} + \mathbf{u}\cdot\nabla\omega = \nu\nabla^2\omega
$$

La función de corriente $\psi$ se obtiene resolviendo

$$
\nabla^2\psi = -\omega.
$$

---

## Método numérico

El código utiliza:

- Método pseudo-espectral basado en FFT.
- Derivadas espaciales calculadas en espacio espectral.
- Evaluación del término no lineal en espacio físico.
- Regla de dealiasing 2/3.
- Integración temporal mediante Runge–Kutta de cuarto orden (RK4).
- Resolución espectral de la ecuación de Poisson para la función de corriente.

---

## Características

- Simulación de la evolución temporal de la vorticidad.
- Estudio del efecto de la viscosidad.
- Cálculo de energía cinética y enstrofía.
- Exportación de diagnósticos temporales.
- Generación de animaciones y visualizaciones.
- Comparación de distintos regímenes viscosos.

---

## Dependencias

El proyecto requiere Julia y los siguientes paquetes:

```julia
using FFTW
using Plots
using DelimitedFiles
using LinearAlgebra
using Printf
```

Instalación:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

---

## Ejecución

```bash
julia --project=. inestabilidad_kh.jl [caso] [carpeta_de_salida]
```

Los casos están definidos en `CASOS`, dentro de `inestabilidad_kh.jl`:

| Caso | Descripción |
|---|---|
| `base` | Un vórtice, δ=0.1, ν=1e-4 (es el que corre sin argumentos) |
| `nu1e-2`, `nu1e-3`, `nu1e-4`, `nu1e-5` | Estudio de la viscosidad con δ=0.2 |
| `2v` | Dos vórtices idénticos, sin fusión |
| `fusion` | Dos vórtices que se fusionan |
| `chorro` | Dos capas de cizalladura opuestas que interactúan |

Si no se indica la carpeta, los resultados se guardan en `resultados/`, en una carpeta con los parámetros del caso.

### Fusión de vórtices

Si solo se perturba con `n_vortices` ondas, los vórtices son copias exactas y la simetría impide que se fusionen. El caso `fusion` agrega un **subarmónico** (una onda del doble de longitud, `ε_sub` y `φ_sub`) que los desplaza en sentidos opuestos y rompe la simetría, y usa un dominio más alto (`Ly = 4π`). Con `Ly = 2π` también se fusionan, pero más tarde.

### Dos cizalladuras

El caso `chorro` usa dos capas opuestas separadas una distancia `h_capas`:

$$
U(y) = U_0\left[\tanh\frac{y+h/2}{\delta} - \tanh\frac{y-h/2}{\delta} - 1\right]
$$

Este perfil es periódico en $y$ y su vorticidad media es cero. El de una sola capa no lo es: al descartar el modo medio de $\omega$, el método le suma un flujo lineal de fondo.

Se usa ν=4e-4 porque con ν=1e-4 los filamentos quedan más delgados que la malla y aparece ruido numérico.

### Parámetros

Los parámetros principales de cada caso son:

- Resolución espacial (`Nx`, `Ny`)
- Paso temporal (`dt`)
- Tiempo total de simulación (`T`)
- Viscosidad cinemática (`ν`)
- Espesor de la capa de mezcla (`δ`)
- Amplitud de la perturbación inicial (`ε`)
- Número de vórtices (`n_vortices`)
- Amplitud y fase del subarmónico (`ε_sub`, `φ_sub`)
- Tamaño del dominio (`Lx`, `Ly`)
- Separación y desfase de la segunda capa (`h_capas`, `φ_capa2`)

---

## Resultados

El código permite analizar:

- Formación de vórtices Kelvin–Helmholtz.
- Evolución de la energía cinética.
- Evolución de la enstrofía.
- Influencia de la viscosidad sobre la dinámica del flujo.
- Aproximación al régimen invíscido para viscosidades pequeñas.
- Con el archivo ```analisis_energia.jl``` en `resultados/` puedes visualizar una comparación entre la energía y/o la enstrofía en diferentes casos (`julia --project=. resultados/analisis_energia.jl`).
- `reconstruir_energia.jl`, en `resultados/`, recalcula $E(t)$ en los casos con $\delta=0.2$, que se simularon cuando la fórmula de la energía omitía el factor $K^2$. Usa $dE/dt=-2\nu Z'$, donde $Z'$ es la enstrofía sin el modo medio.

---

## Referencias

1. Canuto. et. al (1988). *Spectral Methods in Fluid Dynamics*. Springer.
2. Orszag, S. A. (1971). *Elimination of aliasing in finite-difference schemes*.
3. Drazin, P. G., & Reid, W. H. (2004) *Hydrodynamic Stability*. (2nd ed.). Cambridge University Press.
4. Orszag, S.A. (1972). *Comparison of pseudospectral and spectral approximations*. Stud. Appl. Math.

---

## Autor

**Pedro Damian Meneses Orozco**  
Facultad de Ciencias, Universidad Nacional Autónoma de México (UNAM)
