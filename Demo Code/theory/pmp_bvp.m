function B = pmp_bvp(cfg)
p  = crane_params(cfg);
F  = @(Z) [hamiltonian_ode(Z, p);  zeros(1, size(Z, 2))];
X0 = cfg.X_start;
Xf = cfg.X_end;

bc  = @(ya, yb) [ya(1:10) - X0;  ya(11);  yb(1:10) - Xf;  yb(22)];
Ia  = [eye(11), zeros(11); zeros(11, 22)];
Ib  = [zeros(11, 22); eye(10), zeros(10, 12); zeros(1, 21), 1];

B.free_tf = cfg.free_tf;
if cfg.free_tf
    B.ode    = @(tau, Z, tf) tf * F(Z);
    B.bc     = @(ya, yb, tf) [bc(ya, yb);  hamiltonian_value(yb, p)];
    B.bcjac  = @(ya, yb, tf) deal([Ia; zeros(1, 22)], [Ib; hamiltonian_grad(yb, p)], zeros(23, 1));
else
    tf = cfg.t_f;
    B.ode    = @(tau, Z) tf * F(Z);
    B.bc     = bc;
    B.bcjac  = @(ya, yb) deal(Ia, Ib);
end
end
