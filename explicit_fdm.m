function [T, t_record, T_history] = explicit_fdm(L, Nx, alpha, dt, Nt, T_left, T_right, T_init)

    dx = L / Nx;
    r = alpha * dt / dx^2;

    T = T_init * ones(Nx+1, 1);
    T(1) = T_left;
    T(end) = T_right;

    record_interval = max(1, floor(Nt / 20));
    T_history = T;
    t_record = 0;

    for n = 1:Nt
        T_new = T;
        for i = 2:Nx
            T_new(i) = T(i) + r * (T(i+1) - 2*T(i) + T(i-1));
        end
        T_new(1) = T_left;
        T_new(end) = T_right;
        T = T_new;

        if mod(n, record_interval) == 0 || n == Nt
            T_history = [T_history, T];
            t_record = [t_record, n*dt];
        end
    end

end
