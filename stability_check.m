function [stable, r] = stability_check(alpha, dt, dx)

    r = alpha * dt / dx^2;
    stable = r <= 0.5;

end
