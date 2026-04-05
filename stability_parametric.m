function stability_parametric(L, alpha, T_left, T_right, T_init)

    Nx = 30;
    dx = L / Nx;
    x = linspace(0, L, Nx+1);
    t_final = 2.0;

    r_values = [0.25, 0.45, 0.50, 0.55, 0.75, 1.00];

    figure('Name', 'CFL Stability Analysis', 'Position', [350 100 1100 700]);

    for k = 1:length(r_values)
        r = r_values(k);
        dt = r * dx^2 / alpha;
        Nt = ceil(t_final / dt);
        dt = t_final / Nt;

        [T_num, t_rec, T_hist] = explicit_fdm(L, Nx, alpha, dt, Nt, T_left, T_right, T_init);

        subplot(2, 3, k);
        n_plot = min(size(T_hist, 2), 10);
        indices = round(linspace(1, size(T_hist, 2), n_plot));
        cmap = parula(n_plot);
        hold on;
        for j = 1:n_plot
            plot(x, T_hist(:, indices(j)), 'LineWidth', 1.3, 'Color', cmap(j,:));
        end
        hold off;

        if r <= 0.5
            title_color = [0.0 0.5 0.0];
            status = 'STABLE';
        else
            title_color = [0.8 0.0 0.0];
            status = 'UNSTABLE';
        end

        title(sprintf('r = %.2f (%s)', r, status), 'FontSize', 12, 'Color', title_color);
        xlabel('x (m)', 'FontSize', 10);
        ylabel('T (°C)', 'FontSize', 10);
        grid on; box on;

        y_range = max(T_hist(:)) - min(T_hist(:));
        if y_range > 500
            ylim([min(-200, min(T_hist(:))), max(300, max(T_hist(:)))]);
        end
    end

    sgtitle('CFL Stability Criterion: Explicit FDM Behavior', 'FontSize', 15, 'FontWeight', 'bold');

    fprintf('CFL Stability Analysis:\n');
    fprintf('  %-10s %-10s %-12s %-15s\n', 'r', 'dt (s)', 'Status', 'Max T (°C)');
    fprintf('  %s\n', repmat('-', 1, 50));
    for k = 1:length(r_values)
        r = r_values(k);
        dt = r * dx^2 / alpha;
        Nt = ceil(t_final / dt);
        dt = t_final / Nt;
        [T_num, ~, ~] = explicit_fdm(L, Nx, alpha, dt, Nt, T_left, T_right, T_init);
        if r <= 0.5
            status = 'Stable';
        else
            status = 'Unstable';
        end
        fprintf('  %-10.2f %-10.6f %-12s %-15.2f\n', r, dt, status, max(T_num));
    end
    fprintf('\n');

end
