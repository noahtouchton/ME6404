function [traj, info] = course_solve(P, q, tag)
% COURSE_SOLVE  One fmincon (direct collocation) solve of the obstacle course.
%   [traj, info] = course_solve(P, q, tag)
%   P   : settings struct built by course_fmincon.m (pins, route, weights, margin, ...)
%   q   : parallel.pool.DataQueue for progress lines when run on a worker, or [] to print here
%   tag : short label for the progress lines (e.g. 'm50 s1')
%   traj: the trajectory, in the format sim_trajectory.m plays (not saved here)
%   info: summary (t_f, clearance, exit flag, whether every pass is on its route side, ...)
%
% Unknowns: 10 states + 3 inputs at N+1 nodes, and t_f. Cost: effort + swing + jerk + time.
% Equality: trapezoidal dynamics. Inequality: payload outside every pin's keep-out circle at
% every node AND at the midpoint between nodes (so the path can't cut a pin between nodes).
% Bounds: crane limits, max speeds/accelerations, at rest at start and finish.
if nargin < 2, q = []; end
if nargin < 3, tag = ''; end
t_start = tic;

lim.x  = [0.500 0.925] + [0.02 -0.02];          % the real crane's limits, less a small margin
lim.l  = [0.650 1.450] + [0.02 -0.02];
lim.th = deg2rad([30 350] + [5 -5]);
v_max  = [72.6e-3; 30.0e-3; deg2rad(32.4)];
u_max  = [72.6e-3; 30.0e-3; deg2rad(32.4)];

S4 = struct('pins', P.pins, 'pin_radius', P.pin_radius, 'pin_height', P.pin_height, ...
            'start', P.start, 'route', {P.route}, 'turn_past', P.turn_past);
pin_xy = (P.pins(:, 2) .* [cosd(P.pins(:, 1)), sind(P.pins(:, 1))]).';
np = size(pin_xy, 2);
xI = [P.start(1); P.start(2); deg2rad(P.start(3)); zeros(7, 1)];
xF = xI;

%% starting guess: the payload follows the route path; past the trolley's reach a radial
%% swing makes up the rest; even pace with a smooth start and stop
sw = deg2rad(P.max_swing_deg);
if isfield(P, 'warm') && ~isempty(P.warm)
    % refine: start from an earlier answer, on a grid of P.nodes_per_s
    tf0 = P.warm.tf;
    N  = max(60, round(P.nodes_per_s * tf0));
    n  = N + 1;
    tg = linspace(0, tf0, n);
    X0 = interp1(P.warm.t(:), P.warm.x.', tg(:), 'pchip').';
    U0 = interp1(P.warm.t(:), P.warm.u.', tg(:), 'linear').';
else
    c_guess = P.pin_radius + P.payload_radius + P.margin + P.guess_clearance;
    [~, ~, wp] = course_waypoints(S4, c_guess);
    Pth = [xI(1)*[cos(xI(3)); sin(xI(3))], wp, xF(1)*[cos(xF(3)); sin(xF(3))]];
    r_pay_path = vecnorm(Pth);
    r_trol = min(max(r_pay_path, lim.x(1)), lim.x(2));
    th_path = unwrap(atan2(Pth(2, :), Pth(1, :)));
    seg_t = max(abs(diff(r_trol)) / (P.guess_pace*v_max(1)), abs(diff(th_path)) / (P.guess_pace*v_max(3)));
    T_path = [0, cumsum(max(seg_t, 1e-3))];
    tf0 = T_path(end) + P.ramp_s;
    N  = max(60, round(P.nodes_per_s * tf0));
    n  = N + 1;
    tg = linspace(0, tf0, n);
    pace = sin(pi/2 * min(1, min(tg, tf0 - tg) / P.ramp_s)).^2;
    prog = cumtrapz(tg, pace);  prog = prog / prog(end) * T_path(end);
    r_g  = interp1(T_path, r_pay_path, prog);
    th_g = interp1(T_path, th_path, prog);
    X0 = zeros(10, n);
    X0(1, :) = min(max(r_g, lim.x(1)), lim.x(2));
    X0(2, :) = xI(2);
    X0(3, :) = th_g - th_g(1) + xI(3);
    X0(4, :) = max(min(asin(max(min((r_g - X0(1, :)) / xI(2), 1), -1)), sw), -sw);
    for i = 1:5, X0(i+5, :) = gradient(X0(i, :), tg); end
    U0 = zeros(3, n);
    for i = 1:3, U0(i, :) = gradient(X0(i+5, :), tg); end
    U0 = max(min(U0, u_max), -u_max);
    X0(6:8, :) = max(min(X0(6:8, :), v_max), -v_max);
end
X0(:, [1 n]) = [xI, xF];

%% problem
nx = 10;  nu = 3;
ix  = reshape(1:nx*n, nx, n);
iu  = reshape(nx*n + (1:nu*n), nu, n);
itf = (nx + nu)*n + 1;
x_lb = [lim.x(1); lim.l(1); lim.th(1); -sw; -sw; -v_max; -inf; -inf];
x_ub = [lim.x(2); lim.l(2); lim.th(2);  sw;  sw;  v_max;  inf;  inf];
lb = -inf(itf, 1);  ub = inf(itf, 1);
lb(ix) = repmat(x_lb, 1, n);  ub(ix) = repmat(x_ub, 1, n);
lb(iu) = repmat(-u_max, 1, n);  ub(iu) = repmat(u_max, 1, n);
lb(ix(:, 1)) = xI;  ub(ix(:, 1)) = xI;
lb(ix(:, n)) = xF;  ub(ix(:, n)) = xF;
lb(itf) = 0.4*tf0;  ub(itf) = 3*tf0;
Z = zeros(itf, 1);  Z(ix) = X0;  Z(iu) = U0;  Z(itf) = tf0;

R  = 1 ./ u_max.^2;
wq = ones(1, n);  wq([1 n]) = 0.5;
rho = P.pin_radius + P.payload_radius + P.margin;
opts = optimoptions('fmincon', 'Algorithm', 'interior-point', ...
    'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true, ...
    'HessianApproximation', 'lbfgs', 'MaxIterations', P.max_iter, 'MaxFunctionEvaluations', 1e6, ...
    'ConstraintTolerance', 1e-6, 'OptimalityTolerance', 1e-4, 'Display', 'off', ...
    'OutputFcn', @(z, ov, state) progress_fn(ov, state, z(itf), P, q, tag));
[Z, ~, flag, out] = fmincon(@(Z) cost_fn(Z, ix, iu, itf, N, R, wq, P.speed_weight, P.swing_weight, P.smooth_weight), ...
                            Z, [], [], [], [], lb, ub, @(Z) con_fn(Z, ix, iu, itf, N, pin_xy, rho), opts);

%% results
tf = Z(itf);  t = linspace(0, tf, n);
X = Z(ix);  U = Z(iu);
Xm = 0.5*(X(:, 1:N) + X(:, 2:n));
Qa = [payload_xy(X), payload_xy(Xm)];
clear_m = inf;
for j = 1:np, clear_m = min(clear_m, min(vecnorm(Qa - pin_xy(:, j))) - P.pin_radius - P.payload_radius); end

obs = struct('type', {}, 'xy', {}, 'R', {}, 'z', {});
for j = 1:np, obs(j).type = 'cylinder'; obs(j).xy = pin_xy(:, j); obs(j).R = P.pin_radius; obs(j).z = [0; P.pin_height]; end
traj.t = t;  traj.x = X;  traj.u = U;  traj.tf = tf;  traj.w_t = P.speed_weight;  traj.N = N;
traj.x_lb = [0.500; 0.650; deg2rad(30); -inf; -inf; -v_max; -inf; -inf];
traj.x_ub = [0.925; 1.450; deg2rad(350); inf; inf; v_max; inf; inf];
traj.u_lb = -u_max;  traj.u_ub = u_max;
traj.obs = obs;  traj.H_jib = 2.0;  traj.R_pay = P.payload_radius;
traj.created = char(datetime('now'));
traj.scenario = struct('name', P.name, 'out_dir', P.out_dir, 'route', {P.route}, 'pins', P.pins, ...
                       'margin', P.margin, 'smooth_weight', P.smooth_weight);
traj.min_clearance_m = clear_m;

info.tag = tag;  info.margin = P.margin;  info.smooth_weight = P.smooth_weight;
info.tf = tf;  info.clear_mm = 1000*clear_m;  info.flag = flag;  info.iterations = out.iterations;
info.violation = out.constrviolation;  info.seconds = toc(t_start);
info.peak_swing_deg = rad2deg(max(acos(cos(X(4, :)).*cos(X(5, :)))));
% smoothness: RMS jerk (input rate, each axis over its max accel, per second) and stalls
% (slew speed dropping under 15% of max away from the start/finish ramps and turnarounds)
dU = diff(U, 1, 2) / (tf/N);
info.jerk_rms = sqrt(mean(sum((dU ./ u_max).^2, 1)));
w  = abs(X(8, :)) / v_max(3);
mid = t > P.ramp_s & t < tf - P.ramp_s;
low = mid & w < 0.15;
info.stalls = sum(diff([0, low]) == 1);
info.passes_ok = course_side_check(traj, S4, false, true);
info.feasible = out.constrviolation < 1e-4;
info.stopped_early = flag == -1;
end

%% ------------------------------------------------------------------------
function stop = progress_fn(ov, state, tf, P, q, tag)
% Every 50 iterations: a progress line to the client's DataQueue (parallel) or printed here.
% Also stops the solve early when it runs past P.time_limit_s, or when it is still infeasible
% and the violation hasn't dropped by a third over the last P.stall_iters iterations (stuck).
persistent t0 v_ref
stop = false;  note = '';
switch state
    case 'init'
        t0 = tic;  v_ref = inf;
    case 'iter'
        it = ov.iteration;  v = ov.constrviolation;
        if toc(t0) > P.time_limit_s
            stop = true;  note = sprintf('stopped: past the %.0f s time limit', P.time_limit_s);
        elseif it > 0 && mod(it, P.stall_iters) == 0
            if v > 1e-4 && v > (2/3)*v_ref
                stop = true;  note = sprintf('stopped: stuck infeasible (violation %.1e)', v);
            end
            v_ref = v;
        end
        if mod(it, 50) == 0 || stop
            msg = struct('tag', tag, 'iter', it, 'max_it', P.max_iter, 'tf', tf, ...
                         'viol', v, 'sec', toc(t0), 'note', note);
            if isempty(q), course_progress_print(msg); else, send(q, msg); end
        end
end
end

function [J, g] = cost_fn(Z, ix, iu, itf, N, R, wq, w_t, w_s, w_j)
% effort 0.5*u'Ru + swing w_s*((phi^2 + psi^2)/ref^2), both integrated (trapezoid), + w_t*t_f
% + jerk w_j * integral of tj^2 * du/dt' R du/dt (tj = 0.5 s), which smooths out stop-and-go
tf = Z(itf);  U = Z(iu);  S = Z(ix(4:5, :));  dt = tf/N;
ref = deg2rad(10);  tj = 0.5;
e  = 0.5 * sum(R .* U.^2, 1) + w_s * sum(S.^2, 1) / ref^2;
D  = diff(U, 1, 2);
Jj = w_j * tj^2 / dt * sum(sum(R .* D.^2));
J  = dt * sum(wq .* e) + w_t * tf + Jj;
g  = zeros(size(Z));
gU = dt * (wq .* (R .* U));
gD = 2 * w_j * tj^2 / dt * (R .* D);
gU(:, 1:end-1) = gU(:, 1:end-1) - gD;
gU(:, 2:end)   = gU(:, 2:end)   + gD;
g(iu)  = gU;
g(ix(4:5, :)) = dt * (wq .* (2 * w_s * S / ref^2));
g(itf) = sum(wq .* e)/N + w_t - Jj/tf;
end

function [c, ceq, Gc, Gceq] = con_fn(Z, ix, iu, itf, N, pin_xy, rho)
% Equality: trapezoidal dynamics defects. Inequality: pin keep-outs at every node and every
% midpoint. Exact sparse Jacobians, all nodes at once (crane_fjac.m).
nx = 10;  nu = 3;  n = N + 1;  nZ = numel(Z);
X = Z(ix);  U = Z(iu);  tf = Z(itf);  dt = tf/N;
[F, Jx, Ju] = crane_fjac(X, U);
D   = X(:, 2:n) - X(:, 1:N) - 0.5*dt*(F(:, 1:N) + F(:, 2:n));
ceq = D(:);
Ix  = repmat(eye(nx), 1, 1, N);
Bx0 = -Ix - 0.5*dt*Jx(:, :, 1:N);
Bx1 =  Ix - 0.5*dt*Jx(:, :, 2:n);
Bu0 = -0.5*dt*Ju(:, :, 1:N);
Bu1 = -0.5*dt*Ju(:, :, 2:n);
Bt  = -(F(:, 1:N) + F(:, 2:n)) / (2*N);
row = reshape(1:nx*N, nx, 1, N);
rx  = repmat(row, 1, nx, 1);  ru = repmat(row, 1, nu, 1);
cx0 = repmat(reshape(ix(:, 1:N), 1, nx, N), nx, 1, 1);
cx1 = repmat(reshape(ix(:, 2:n), 1, nx, N), nx, 1, 1);
cu0 = repmat(reshape(iu(:, 1:N), 1, nu, N), nx, 1, 1);
cu1 = repmat(reshape(iu(:, 2:n), 1, nu, N), nx, 1, 1);
I = [rx(:); rx(:); ru(:); ru(:); (1:nx*N).'];
C = [cx0(:); cx1(:); cu0(:); cu1(:); itf*ones(nx*N, 1)];
V = [Bx0(:); Bx1(:); Bu0(:); Bu1(:); Bt(:)];
Gceq = sparse(C, I, V, nZ, nx*N);
% pins: c = 1 - |q - pin|^2 / rho^2 <= 0, at the nodes, then at the midpoints
[Q, dQ]   = payload_xy(X);
[Qm, dQm] = payload_xy(0.5*(X(:, 1:N) + X(:, 2:n)));
np = size(pin_xy, 2);
nc = n + N;                                      % constraints per pin
c  = zeros(nc*np, 1);
Ii = cell(np, 1);  Ci = Ii;  Vi = Ii;
for j = 1:np
    d  = Q  - pin_xy(:, j);
    dm = Qm - pin_xy(:, j);
    c((j-1)*nc + (1:n))     = 1 - sum(d.^2, 1).'  / rho^2;
    c((j-1)*nc + n + (1:N)) = 1 - sum(dm.^2, 1).' / rho^2;
    g  = -2/rho^2 * squeeze(sum(reshape(d, 2, 1, n) .* dQ, 1));      % 5 x n
    gm = -1/rho^2 * squeeze(sum(reshape(dm, 2, 1, N) .* dQm, 1));    % 5 x N, half to each node
    rn = repmat((j-1)*nc + (1:n), 5, 1);
    rm = repmat((j-1)*nc + n + (1:N), 5, 1);
    Ii{j} = [rn(:); rm(:); rm(:)];
    Ci{j} = [reshape(ix(1:5, :), [], 1); reshape(ix(1:5, 1:N), [], 1); reshape(ix(1:5, 2:n), [], 1)];
    Vi{j} = [g(:); gm(:); gm(:)];
end
Gc = sparse(vertcat(Ci{:}), vertcat(Ii{:}), vertcat(Vi{:}), nZ, nc*np);
end

function [Q, dQ] = payload_xy(X)
% Payload center X/Y in the ground frame, and its derivatives wrt [x l th phi psi].
x = X(1, :);  l = X(2, :);  th = X(3, :);  phi = X(4, :);  psi = X(5, :);
rx = x + l.*sin(phi).*cos(psi);  ry = l.*sin(psi);
ct = cos(th);  st = sin(th);
Q = [rx.*ct - ry.*st;  rx.*st + ry.*ct];
if nargout > 1
    n = size(X, 2);
    drx = [ones(1, n); sin(phi).*cos(psi); zeros(1, n); l.*cos(phi).*cos(psi); -l.*sin(phi).*sin(psi)];
    dry = [zeros(1, n); sin(psi); zeros(1, n); zeros(1, n); l.*cos(psi)];
    dQ = zeros(2, 5, n);
    dQ(1, :, :) = reshape(ct.*drx - st.*dry, 1, 5, n);
    dQ(2, :, :) = reshape(st.*drx + ct.*dry, 1, 5, n);
    dQ(1, 3, :) = reshape(-Q(2, :), 1, 1, n);
    dQ(2, 3, :) = reshape( Q(1, :), 1, 1, n);
end
end
