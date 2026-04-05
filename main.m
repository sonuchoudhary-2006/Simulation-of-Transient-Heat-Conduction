clc; clear; close all;

L = 1.0;
alpha = 0.01;
T_left = 100;
T_right = 0;
T_init = 0;
t_final = 5.0;

Nx = 50;
dx = L / Nx;
dt_explicit = 0.4 * dx^2 / alpha;
Nt_explicit = ceil(t_final / dt_explicit);
dt_explicit = t_final / Nt_explicit;

r_explicit = alpha * dt_explicit / dx^2;
fprintf('=== 1-D Transient Heat Conduction Simulation ===\n\n');
fprintf('Domain Parameters:\n');
fprintf('  Length           = %.2f m\n', L);
fprintf('  Thermal Diffusivity = %.4f m^2/s\n', alpha);
fprintf('  T_left = %.1f C,  T_right = %.1f C,  T_init = %.1f C\n\n', T_left, T_right, T_init);

fprintf('Explicit FDM Parameters:\n');
fprintf('  Nx = %d,  dx = %.4f m\n', Nx, dx);
fprintf('  dt = %.6f s,  Nt = %d\n', dt_explicit, Nt_explicit);
fprintf('  CFL number (r) = %.4f\n', r_explicit);

[stable, r_check] = stability_check(alpha, dt_explicit, dx);
if stable
    fprintf('  Stability: SATISFIED (r = %.4f <= 0.5)\n\n', r_check);
else
    fprintf('  Stability: VIOLATED (r = %.4f > 0.5)\n\n', r_check);
    warning('CFL condition violated. Results may be unstable.');
end

x = linspace(0, L, Nx+1)';

fprintf('Running Explicit FDM...\n');
[T_explicit, t_record_exp, T_history_exp] = explicit_fdm(L, Nx, alpha, dt_explicit, Nt_explicit, T_left, T_right, T_init);
fprintf('  Done.\n');

dt_implicit = 2.0 * dx^2 / alpha;
Nt_implicit = ceil(t_final / dt_implicit);
dt_implicit = t_final / Nt_implicit;
r_implicit = alpha * dt_implicit / dx^2;

fprintf('\nImplicit (Crank-Nicolson) FDM Parameters:\n');
fprintf('  dt = %.6f s,  Nt = %d\n', dt_implicit, Nt_implicit);
fprintf('  r = %.4f (unconditionally stable)\n\n', r_implicit);

fprintf('Running Crank-Nicolson FDM...\n');
[T_implicit, t_record_imp, T_history_imp] = implicit_fdm(L, Nx, alpha, dt_implicit, Nt_implicit, T_left, T_right, T_init);
fprintf('  Done.\n');

t_analytical = [0.1, 0.5, 1.0, 2.0, 5.0];
fprintf('\nComputing Analytical Solutions...\n');
T_exact = zeros(Nx+1, length(t_analytical));
for k = 1:length(t_analytical)
    T_exact(:, k) = analytical_solution(x, t_analytical(k), L, alpha, T_left, T_right, T_init, 200);
end
fprintf('  Done.\n\n');

fprintf('Generating Plots...\n\n');

plot_results(x, T_history_exp, t_record_exp, T_history_imp, t_record_imp, T_exact, t_analytical, L, alpha, T_left, T_right, T_init);

compare_solutions(x, L, alpha, T_left, T_right, T_init, Nx, t_final);

stability_parametric(L, alpha, T_left, T_right, T_init);

fprintf('=== Simulation Complete ===\n');
