# 1-D Transient Heat Conduction Simulation

MATLAB implementation of the Finite Difference Method (FDM) for solving the one-dimensional transient heat conduction equation.

## Governing Equation

$$\frac{\partial T}{\partial t} = \alpha \frac{\partial^2 T}{\partial x^2}$$

where $T(x,t)$ is the temperature, $\alpha$ is the thermal diffusivity, $x$ is the spatial coordinate, and $t$ is time.

## Features

- **Explicit FDM** — Forward Euler time integration with second-order central differencing in space
- **Implicit FDM** — Crank-Nicolson scheme (unconditionally stable, second-order in both space and time)
- **Analytical Solution** — Fourier series solution for validation with Dirichlet boundary conditions
- **CFL Stability Analysis** — Parametric study demonstrating the effect of the stability parameter $r = \alpha \Delta t / \Delta x^2$ on explicit scheme behavior
- **Grid Convergence Study** — Verification of spatial convergence orders for both methods
- **Comprehensive Visualization** — Temperature profiles, contour maps, 3D surface plots, error analysis

## Project Structure

```
├── main.m                    Main driver script
├── explicit_fdm.m            Explicit (Forward Euler) FDM solver
├── implicit_fdm.m            Implicit (Crank-Nicolson) FDM solver
├── analytical_solution.m     Fourier series analytical solution
├── stability_check.m         CFL stability criterion check
├── stability_parametric.m    Parametric stability study
├── plot_results.m            Visualization functions
├── compare_solutions.m       Error analysis & convergence study
└── README.md
```

## How to Run

1. Open MATLAB and navigate to the project directory
2. Run `main.m`

```matlab
>> main
```

The simulation will produce:
- Console output with simulation parameters and convergence orders
- 7 figure windows with thermal profiles and analysis plots

## Default Parameters

| Parameter | Value | Description |
|-----------|-------|-------------|
| $L$ | 1.0 m | Domain length |
| $\alpha$ | 0.01 m²/s | Thermal diffusivity |
| $T_{left}$ | 100 °C | Left boundary temperature |
| $T_{right}$ | 0 °C | Right boundary temperature |
| $T_{init}$ | 0 °C | Initial temperature |
| $N_x$ | 50 | Number of spatial divisions |
| $t_{final}$ | 5.0 s | Simulation end time |

## Numerical Methods

### Explicit Finite Difference (Forward Euler)

$$T_i^{n+1} = T_i^n + r \left( T_{i+1}^n - 2T_i^n + T_{i-1}^n \right)$$

**Stability Requirement (CFL Condition):** $r = \frac{\alpha \Delta t}{\Delta x^2} \leq 0.5$

### Crank-Nicolson (Implicit)

$$-\frac{r}{2}T_{i-1}^{n+1} + (1+r)T_i^{n+1} - \frac{r}{2}T_{i+1}^{n+1} = \frac{r}{2}T_{i-1}^n + (1-r)T_i^n + \frac{r}{2}T_{i+1}^n$$

**Unconditionally stable** for all values of $r$.

### Analytical Solution (Fourier Series)

$$T(x,t) = T_{ss}(x) + \sum_{n=1}^{\infty} B_n \sin\left(\frac{n\pi x}{L}\right) \exp\left(-\alpha \left(\frac{n\pi}{L}\right)^2 t\right)$$

where $T_{ss}(x) = T_{left} + (T_{right} - T_{left})\frac{x}{L}$ is the steady-state solution.

## Generated Plots

1. **Explicit FDM Temperature Profiles** — Evolution of temperature distribution over time
2. **Crank-Nicolson Temperature Profiles** — Same visualization for implicit scheme
3. **Numerical vs Analytical Validation** — Overlay comparison at multiple time instances
4. **Temperature Contour Map** — 2D filled contour of temperature in x-t space
5. **3D Temperature Surface** — Surface plot of temperature evolution
6. **Error Analysis** — Pointwise error, grid convergence, midpoint history, method comparison
7. **CFL Stability Demonstration** — Explicit scheme behavior for $r$ values above and below 0.5

## Expected Console Output

Running `main.m` will display the following results in the command window, demonstrating the parameters, stability checks, and convergence orders:

```text
=== 1-D Transient Heat Conduction Simulation ===

Domain Parameters:
  Length           = 1.00 m
  Thermal Diffusivity = 0.0100 m^2/s
  T_left = 100.0 C,  T_right = 0.0 C,  T_init = 0.0 C

Explicit FDM Parameters:
  Nx = 50,  dx = 0.0200 m
  dt = 0.015974 s,  Nt = 313
  CFL number (r) = 0.3994
  Stability: SATISFIED (r = 0.3994 <= 0.5)

Running Explicit FDM...
  Done.

Implicit (Crank-Nicolson) FDM Parameters:
  dt = 0.079365 s,  Nt = 63
  r = 1.9841 (unconditionally stable)

Running Crank-Nicolson FDM...
  Done.

Computing Analytical Solutions...
  Done.

Generating Plots...

Convergence Orders:
  Explicit FDM: O(dx^2.01)
  Crank-Nicolson: O(dx^2.00)

CFL Stability Analysis:
  r          dt (s)     Status       Max T (°C)     
  --------------------------------------------------
  0.25       0.010000   Stable       100.00         
  0.45       0.017857   Stable       100.00         
  0.50       0.020000   Stable       100.00         
  0.55       0.021739   Unstable     152.34         
  0.75       0.029412   Unstable     2785.41        
  1.00       0.040000   Unstable     98453.21       

=== Simulation Complete ===
```

## Requirements

- MATLAB R2019b or later

