function [T, t_record, T_history] = implicit_fdm(L, Nx, alpha, dt, Nt, T_left, T_right, T_init)

    dx = L / Nx;
    r = alpha * dt / dx^2;

    T = T_init * ones(Nx+1, 1);
    T(1) = T_left;
    T(end) = T_right;

    N_interior = Nx - 1;

    a_diag = (1 + r) * ones(N_interior, 1);
    b_upper = (-r/2) * ones(N_interior-1, 1);
    b_lower = (-r/2) * ones(N_interior-1, 1);

    A = diag(a_diag) + diag(b_upper, 1) + diag(b_lower, -1);

    record_interval = max(1, floor(Nt / 20));
    T_history = T;
    t_record = 0;

    for n = 1:Nt
        rhs = zeros(N_interior, 1);
        for i = 1:N_interior
            idx = i + 1;
            rhs(i) = (r/2) * T(idx-1) + (1 - r) * T(idx) + (r/2) * T(idx+1);
        end

        rhs(1) = rhs(1) + (r/2) * T_left;
        rhs(end) = rhs(end) + (r/2) * T_right;

        T_interior = A \ rhs;

        T(2:Nx) = T_interior;
        T(1) = T_left;
        T(end) = T_right;

        if mod(n, record_interval) == 0 || n == Nt
            T_history = [T_history, T];
            t_record = [t_record, n*dt];
        end
    end

end
