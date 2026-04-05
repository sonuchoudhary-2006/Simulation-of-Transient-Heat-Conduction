function plot_results(x, T_history_exp, t_record_exp, T_history_imp, t_record_imp, T_exact, t_analytical, L, alpha, T_left, T_right, T_init)

    figure('Name', 'Explicit FDM - Temperature Profiles', 'Position', [50 50 900 600]);
    hold on;
    n_profiles = size(T_history_exp, 2);
    cmap = cool(n_profiles);
    for k = 1:n_profiles
        plot(x, T_history_exp(:,k), 'LineWidth', 1.5, 'Color', cmap(k,:));
    end
    xlabel('Position x (m)', 'FontSize', 12);
    ylabel('Temperature T (°C)', 'FontSize', 12);
    title('Explicit FDM: Temperature Distribution Over Time', 'FontSize', 14);
    legend_entries = cell(1, n_profiles);
    for k = 1:n_profiles
        legend_entries{k} = sprintf('t = %.3f s', t_record_exp(k));
    end
    legend(legend_entries, 'Location', 'best', 'FontSize', 8);
    grid on; box on;
    set(gca, 'FontSize', 11);
    colormap(cool);
    cb = colorbar;
    cb.Label.String = 'Time (s)';
    cb.Label.FontSize = 11;
    caxis([t_record_exp(1) t_record_exp(end)]);
    hold off;

    figure('Name', 'Crank-Nicolson FDM - Temperature Profiles', 'Position', [100 100 900 600]);
    hold on;
    n_profiles_imp = size(T_history_imp, 2);
    cmap2 = hot(n_profiles_imp + 5);
    for k = 1:n_profiles_imp
        plot(x, T_history_imp(:,k), 'LineWidth', 1.5, 'Color', cmap2(k,:));
    end
    xlabel('Position x (m)', 'FontSize', 12);
    ylabel('Temperature T (°C)', 'FontSize', 12);
    title('Crank-Nicolson FDM: Temperature Distribution Over Time', 'FontSize', 14);
    legend_entries_imp = cell(1, n_profiles_imp);
    for k = 1:n_profiles_imp
        legend_entries_imp{k} = sprintf('t = %.3f s', t_record_imp(k));
    end
    legend(legend_entries_imp, 'Location', 'best', 'FontSize', 8);
    grid on; box on;
    set(gca, 'FontSize', 11);
    hold off;

    figure('Name', 'Numerical vs Analytical Validation', 'Position', [150 150 1000 700]);
    marker_styles = {'o', 's', 'd', '^', 'v'};
    line_colors = [0.2 0.4 0.8; 0.8 0.2 0.2; 0.2 0.7 0.3; 0.9 0.6 0.1; 0.5 0.2 0.7];

    hold on;
    for k = 1:length(t_analytical)
        t_val = t_analytical(k);

        plot(x, T_exact(:,k), '-', 'LineWidth', 2.0, 'Color', line_colors(k,:));

        [~, idx_exp] = min(abs(t_record_exp - t_val));
        plot(x(1:3:end), T_history_exp(1:3:end, idx_exp), marker_styles{k}, ...
            'MarkerSize', 6, 'Color', line_colors(k,:), 'MarkerFaceColor', 'none', 'LineWidth', 1.2);

        [~, idx_imp] = min(abs(t_record_imp - t_val));
        plot(x(2:3:end), T_history_imp(2:3:end, idx_imp), marker_styles{k}, ...
            'MarkerSize', 6, 'Color', line_colors(k,:), 'MarkerFaceColor', line_colors(k,:), 'LineWidth', 1.2);
    end

    legend_val = {};
    for k = 1:length(t_analytical)
        legend_val{end+1} = sprintf('Analytical t=%.1fs', t_analytical(k));
        legend_val{end+1} = sprintf('Explicit t=%.1fs', t_analytical(k));
        legend_val{end+1} = sprintf('C-N t=%.1fs', t_analytical(k));
    end
    legend(legend_val, 'Location', 'eastoutside', 'FontSize', 8);
    xlabel('Position x (m)', 'FontSize', 12);
    ylabel('Temperature T (°C)', 'FontSize', 12);
    title('Validation: Numerical vs Analytical Solutions', 'FontSize', 14);
    grid on; box on;
    set(gca, 'FontSize', 11);
    hold off;

    figure('Name', 'Temperature Contour - Explicit FDM', 'Position', [200 200 900 500]);
    [T_grid, X_grid] = meshgrid(t_record_exp, x);
    contourf(X_grid, T_grid, T_history_exp, 30, 'LineStyle', 'none');
    colormap(jet);
    cb2 = colorbar;
    cb2.Label.String = 'Temperature (°C)';
    cb2.Label.FontSize = 11;
    xlabel('Position x (m)', 'FontSize', 12);
    ylabel('Time t (s)', 'FontSize', 12);
    title('Temperature Contour Map (Explicit FDM)', 'FontSize', 14);
    set(gca, 'FontSize', 11);

    figure('Name', '3D Surface - Temperature Evolution', 'Position', [250 250 900 600]);
    surf(X_grid, T_grid, T_history_exp, 'EdgeAlpha', 0.2);
    colormap(jet);
    cb3 = colorbar;
    cb3.Label.String = 'Temperature (°C)';
    cb3.Label.FontSize = 11;
    xlabel('Position x (m)', 'FontSize', 12);
    ylabel('Time t (s)', 'FontSize', 12);
    zlabel('Temperature T (°C)', 'FontSize', 12);
    title('3D Temperature Evolution Surface', 'FontSize', 14);
    set(gca, 'FontSize', 11);
    view([-45 30]);
    lighting gouraud;
    camlight('headlight');

end
