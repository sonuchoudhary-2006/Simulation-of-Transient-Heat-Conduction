function T = analytical_solution(x, t, L, alpha, T_left, T_right, T_init, N_terms)

    if nargin < 8
        N_terms = 200;
    end

    T_steady = T_left + (T_right - T_left) * x / L;

    T = T_steady;

    for n = 1:N_terms
        lambda_n = n * pi / L;

        Bn = integral_coefficient(n, L, T_init, T_left, T_right);

        T = T + Bn * sin(lambda_n * x) * exp(-alpha * lambda_n^2 * t);
    end

end

function Bn = integral_coefficient(n, L, T_init, T_left, T_right)

    f = @(x) (T_init - T_left - (T_right - T_left) * x / L) .* sin(n * pi * x / L);
    Bn = (2/L) * integral(f, 0, L);

end
