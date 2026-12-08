function x_dot = dynamics(x, u)
    g = 9.81;

    [A, B] = crane_AB(x, g);

    x_dot = A + B*u;
end