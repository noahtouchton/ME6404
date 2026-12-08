%% Pontryagin's minimum principle for the tower crane, start to finish
clc; clear;

%% 1. Dynamics: spherical pendulum hanging from a trolley on a slewing jib
syms g m T real
syms x dx ddx real
syms l dl ddl real
syms th dth ddth real
syms phi dphi ddphi real
syms psi dpsi ddpsi real
syms l_off real

q   = [x; l; th; phi; psi];
dq  = [dx; dl; dth; dphi; dpsi];
ddq = [ddx; ddl; ddth; ddphi; ddpsi];
fulldiff = @(expr) jacobian(expr, [q; dq]) * [dq; ddq];

ax = [1; 0; 0];  ay = [0; 1; 0];  az = [0; 0; 1];
by = ay;
bz = -sin(phi)*ax + cos(phi)*az;
bx = cross(by, bz);
cx = bx;
cy = -sin(phi)*sin(psi)*ax + cos(psi)*ay + cos(phi)*sin(psi)*az;
cz = simplify(cross(cx, cy));

w_A   = dth*az;
ddt_G = @(v) fulldiff(v) + cross(w_A, v);

L_eff = l + l_off;
r_Q   = x*ax - L_eff*cz;
a_Q   = simplify(ddt_G(simplify(ddt_G(r_Q))));
F_Q   = -m*g*az + T*cz;

eom_phi = simplify(dot(F_Q - m*a_Q, cx) / m) == 0;
eom_psi = simplify(dot(F_Q - m*a_Q, cy) / m) == 0;
sol_dd  = solve([eom_phi, eom_psi], [ddphi, ddpsi]);
ddphi_expr = simplify(sol_dd.ddphi);
ddpsi_expr = simplify(sol_dd.ddpsi);

r_Px = x + L_eff*sin(phi)*cos(psi);
r_Py = L_eff*sin(psi);
r_Pz = -L_eff*cos(phi)*cos(psi);
Qp   = [cos(th) -sin(th); sin(th) cos(th)] * [r_Px; r_Py];
dQp  = jacobian(Qp, q) * dq;

syms pin_x pin_y real
delta = Qp - [pin_x; pin_y];
d2    = delta.'*delta;
w_eta = (delta(1)*dQp(2) - delta(2)*dQp(1)) / d2;

syms eta real
X = [x; l; th; phi; psi; dx; dl; dth; dphi; dpsi; eta];
U = [ddx; ddl; ddth];
f = [dx; dl; dth; dphi; dpsi; ddx; ddl; ddth; ddphi_expr; ddpsi_expr; w_eta];

%% 2. Cost  L = W_t + L_effort + L_walls + L_pin
syms W_t real
syms r1 r2 r3 real
syms ddxmax ddlmax ddthmax real
syms xmin xmax lmin lmax dxmax dlmax dthmax real
syms k_x k_v real
syms r_p c_clr W_obs real

U_max = [ddxmax; ddlmax; ddthmax];
r_vec = [r1; r2; r3];
k_u   = r_vec ./ U_max;
L_effort = sum(k_u .* (U .* atanh(U ./ U_max) + (U_max/2) .* log(1 - (U ./ U_max).^2)));

wall  = @(v, lo, hi, n) ((v - (lo+hi)/2) / ((hi-lo)/2))^n;
L_walls = 0.5*( k_x*wall(x, xmin, xmax, 20) + k_x*wall(l, lmin, lmax, 20) ...
              + k_v*(dx/dxmax)^8 + k_v*(dl/dlmax)^8 + k_v*(dth/dthmax)^8 );

L_pin = W_obs * ((r_p + c_clr)^2 / d2)^6;

L_cost = W_t + L_effort + L_walls + L_pin;

%% 3. Hamiltonian
syms px pl pth pphi ppsi pdx pdl pdth pdphi pdpsi peta real
P = [px; pl; pth; pphi; ppsi; pdx; pdl; pdth; pdphi; pdpsi; peta];
H = L_cost + P.'*f;

%% 4. Optimal control: interior minimum, ∂H/∂u = 0 (cone condition with no active bound)
sigma = jacobian(P.'*f, U).';
assert(isempty(intersect(symvar(sigma), U)), 'σ must not depend on u (f affine in u)')
z     = -sigma .* U_max ./ r_vec;
U_opt = U_max .* tanh(z);
H_uu  = hessian(L_effort, U);
assert(isequal(simplify(H_uu - diag(diag(H_uu))), sym(zeros(3))), 'H_uu should be diagonal')

%% 5. Costates: λ' = -∂H/∂x (u held fixed, then u* substituted)
dP_dt = -jacobian(H, X).';
assert(isequal(simplify(dP_dt(end)), sym(0)), 'λ_η should be constant: η never appears in H')

F = subs([f; dP_dt], U, U_opt);

L_effort_opt = sum(r_vec .* (z .* tanh(z) - log(cosh(z))));
H_opt = subs(L_cost - L_effort, U, U_opt) + L_effort_opt + P.'*subs(f, U, U_opt);

%% 6. Export the numeric functions
params_sym = [g; l_off; r1; r2; r3; xmin; xmax; lmin; lmax; dxmax; dlmax; dthmax; ...
              ddxmax; ddlmax; ddthmax; pin_x; pin_y; r_p; c_clr; W_obs; k_x; k_v; W_t];
Z = [X; P];

gen = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'generated');
if ~isfolder(gen), mkdir(gen); end
fprintf('Writing generated functions to %s ...\n', gen);
matlabFunction(F(1:21),           'File', fullfile(gen, 'hamiltonian_ode'),   'Vars', {Z, params_sym});
matlabFunction(U_opt,             'File', fullfile(gen, 'optimal_inputs'),    'Vars', {Z, params_sym});
matlabFunction(H_opt,             'File', fullfile(gen, 'hamiltonian_value'), 'Vars', {Z, params_sym});
matlabFunction(jacobian(H_opt,Z), 'File', fullfile(gen, 'hamiltonian_grad'),  'Vars', {Z, params_sym});
matlabFunction([Qp; r_Pz],        'File', fullfile(gen, 'payload_position'),  'Vars', {X, params_sym});
matlabFunction(f,                 'File', fullfile(gen, 'crane_dynamics'),    'Vars', {X, U, params_sym});

names = arrayfun(@char, params_sym, 'UniformOutput', false);
fid = fopen(fullfile(gen, 'param_names.m'), 'w');
fprintf(fid, 'function n = param_names()\n%% Order of the parameter vector in every generated function (written by theory/EOM.m).\nn = {%s};\nend\n', ...
        strjoin(strcat('''', names, ''''), ', '));
fclose(fid);
addpath(gen); rehash
fprintf('Done: %d states + %d costates, %d parameters.\n', numel(X), numel(P), numel(params_sym));
