function compare_solutions(x, L, alpha, T_left, T_right, T_init, Nx, t_final)

    dx = L / Nx;

    dt_values = [0.3*dx^2/alpha, 0.5*dx^2/alpha, 1.0*dx^2/alpha, 2.0*dx^2/alpha];
    method_labels = {'Explicit (r=0.3)', 'Explicit (r=0.5)', 'C-N (r=1.0)', 'C-N (r=2.0)'};

    t_eval = t_final;
    T_exact = analytical_solution(x, t_eval, L, alpha, T_left, T_right, T_init, 200);

    figure('Name', 'Error Analysis', 'Position', [300 100 1100 800]);

    subplot(2,2,1);
    hold on;
    error_norms = zeros(1, length(dt_values));
    for k = 1:2
        dt_k = dt_values(k);
        Nt_k = ceil(t_final / dt_k);
        dt_k = t_final / Nt_k;
        [T_num, ~, ~] = explicit_fdm(L, Nx, alpha, dt_k, Nt_k, T_left, T_right, T_init);
        err = abs(T_num - T_exact);
        error_norms(k) = norm(err, 2) / sqrt(length(err));
        plot(x, err, 'LineWidth', 1.5);
    end
    for k = 3:4
        dt_k = dt_values(k);
        Nt_k = ceil(t_final / dt_k);
        dt_k = t_final / Nt_k;
        [T_num, ~, ~] = implicit_fdm(L, Nx, alpha, dt_k, Nt_k, T_left, T_right, T_init);
        err = abs(T_num - T_exact);
        error_norms(k) = norm(err, 2) / sqrt(length(err));
        plot(x, err, 'LineWidth', 1.5);
    end
    legend(method_labels, 'Location', 'best', 'FontSize', 9);
    xlabel('Position x (m)', 'FontSize', 11);
    ylabel('Absolute Error (°C)', 'FontSize', 11);
    title('Pointwise Error at t_{final}', 'FontSize', 13);
    grid on; box on;
    hold off;

    subplot(2,2,2);
    Nx_values = [10, 20, 40, 80, 160];
    err_L2_exp = zeros(size(Nx_values));
    err_L2_imp = zeros(size(Nx_values));
    dx_values = L ./ Nx_values;

    for j = 1:length(Nx_values)
        Nx_j = Nx_values(j);
        dx_j = L / Nx_j;
        x_j = linspace(0, L, Nx_j+1);

        dt_exp_j = 0.4 * dx_j^2 / alpha;
        Nt_exp_j = ceil(t_final / dt_exp_j);
        dt_exp_j = t_final / Nt_exp_j;
        [T_exp_j, ~, ~] = explicit_fdm(L, Nx_j, alpha, dt_exp_j, Nt_exp_j, T_left, T_right, T_init);

        dt_imp_j = 2.0 * dx_j^2 / alpha;
        Nt_imp_j = ceil(t_final / dt_imp_j);
        dt_imp_j = t_final / Nt_imp_j;
        [T_imp_j, ~, ~] = implicit_fdm(L, Nx_j, alpha, dt_imp_j, Nt_imp_j, T_left, T_right, T_init);

        T_exact_j = analytical_solution(x_j, t_final, L, alpha, T_left, T_right, T_init, 200);

        err_L2_exp(j) = norm(T_exp_j - T_exact_j, 2) / sqrt(Nx_j+1);
        err_L2_imp(j) = norm(T_imp_j - T_exact_j, 2) / sqrt(Nx_j+1);
    end

    loglog(dx_values, err_L2_exp, 'bo-', 'LineWidth', 1.5, 'MarkerSize', 8, 'MarkerFaceColor', 'b');
    hold on;
    loglog(dx_values, err_L2_imp, 'rs-', 'LineWidth', 1.5, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    loglog(dx_values, dx_values.^2 * err_L2_exp(1)/dx_values(1)^2, 'k--', 'LineWidth', 1.0);
    legend('Explicit FDM', 'Crank-Nicolson', 'O(\Deltax^2) ref', 'Location', 'best', 'FontSize', 9);
    xlabel('\Deltax (m)', 'FontSize', 11);
    ylabel('L_2 Error Norm', 'FontSize', 11);
    title('Grid Convergence Study', 'FontSize', 13);
    grid on; box on;
    hold off;

    p_exp = polyfit(log(dx_values), log(err_L2_exp), 1);
    p_imp = polyfit(log(dx_values), log(err_L2_imp), 1);
    fprintf('Convergence Orders:\n');
    fprintf('  Explicit FDM: O(dx^%.2f)\n', p_exp(1));
    fprintf('  Crank-Nicolson: O(dx^%.2f)\n\n', p_imp(1));

    subplot(2,2,3);
    x_mid = L/2;
    [~, idx_mid] = min(abs(x - x_mid));

    dt_fine = 0.3 * dx^2 / alpha;
    Nt_fine = ceil(t_final / dt_fine);
    dt_fine = t_final / Nt_fine;
    [~, t_rec_fine, T_hist_fine] = explicit_fdm(L, Nx, alpha, dt_fine, Nt_fine, T_left, T_right, T_init);

    t_dense = linspace(0.01, t_final, 200);
    T_exact_mid = zeros(size(t_dense));
    for k = 1:length(t_dense)
        T_temp = analytical_solution(x, t_dense(k), L, alpha, T_left, T_right, T_init, 200);
        T_exact_mid(k) = T_temp(idx_mid);
    end

    plot(t_dense, T_exact_mid, 'k-', 'LineWidth', 2.0);
    hold on;
    plot(t_rec_fine, T_hist_fine(idx_mid,:), 'ro', 'MarkerSize', 5, 'MarkerFaceColor', 'r');
    legend('Analytical', 'Explicit FDM', 'Location', 'best', 'FontSize', 9);
    xlabel('Time t (s)', 'FontSize', 11);
    ylabel(sprintf('Temperature at x=%.2f m (°C)', x_mid), 'FontSize', 11);
    title('Temperature History at Midpoint', 'FontSize', 13);
    grid on; box on;
    hold off;

    subplot(2,2,4);
    bar_data = error_norms;
    bar_colors = [0.3 0.6 0.9; 0.4 0.7 0.5; 0.9 0.5 0.3; 0.8 0.3 0.5];
    b = bar(bar_data, 'FaceColor', 'flat');
    for k = 1:length(bar_data)
        b.CData(k,:) = bar_colors(k,:);
    end
    set(gca, 'XTickLabel', method_labels, 'FontSize', 9);
    ylabel('L_2 Error Norm', 'FontSize', 11);
    title('Method Comparison: Error Norms', 'FontSize', 13);
    grid on; box on;

    sgtitle('Error Analysis & Convergence Study', 'FontSize', 15, 'FontWeight', 'bold');

end
