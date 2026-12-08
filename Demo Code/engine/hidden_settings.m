function H = hidden_settings()

H.g       = 9.81;
H.xmin    = 0;       H.xmax   = 0.925;
H.lmin    = 0;       H.lmax   = 1.450;
H.dxmax   = 72.6e-3; H.dlmax  = 30e-3;
H.dthmax  = deg2rad(32.4);
H.ddxmax  = 72.6e-3; H.ddlmax = 30e-3;
H.ddthmax = deg2rad(32.4);
H.drive_tau = 0.05;

H.r1 = 0.2;   H.r2 = 0.5;   H.r3 = 0.2;
H.W_obs = 10;
H.k_x   = 1;
H.k_v   = 1;

H.tol = 1e-3;

H.bvp = bvpset('RelTol', 1e-2, 'AbsTol', 1e-3, 'NMax', 15000);
H.maxres = 1e-2;
H.warm_mesh = 600;

H.step0     = 0.25;
H.step_min  = 1/512;
H.max_hard  = 4;
H.hard_fac  = 3;

H.W_t_max   = 1e4;
H.W_t_fac0  = 2;
H.tf_tol    = 2e-3;

H.guess_margin = 0.03;
H.guess_slack  = 1.4;
H.seed = 1;
end
