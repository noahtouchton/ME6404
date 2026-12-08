classdef crane
    methods (Static)

        function cfg = task()
            cfg.g       = 9.81;
            cfg.xmax    = 0.925;      cfg.lmax   = 1.450;
            cfg.dxmax   = 72.6e-3;    cfg.dlmax  = 30.0e-3;
            cfg.dthmax  = deg2rad(32.4);
            cfg.ddxmax  = 72.6e-3;    cfg.ddlmax = 30.0e-3;
            cfg.ddthmax = deg2rad(32.4);
            cfg.R_p   = 0.90;
            cfg.r_p   = 0.03;
            cfg.c_clr = 0.02;
            cfg.z_top = -0.75;
            cfg.x0 = 0.70;  cfg.l0 = 1.00;
            cfg.X0 = [cfg.x0; cfg.l0; zeros(8, 1)];
            cfg.kdir = 1;
        end

        function p = params(cfg)
            w = @(name) weight(cfg, name);
            p = [cfg.g; w('r1'); w('r2'); w('r3'); cfg.xmax; cfg.lmax; cfg.dxmax; cfg.dlmax; ...
                 cfg.dthmax; cfg.ddxmax; cfg.ddlmax; cfg.ddthmax; cfg.R_p; 0; cfg.r_p; cfg.c_clr; ...
                 w('W_obs'); w('k_x'); w('W_t'); w('k_v')];
        end

        function sh = shaper(type, w, Vtol)
            if nargin < 3, Vtol = 0.05; end
            T = 2*pi/w;
            switch upper(type)
                case 'NONE', sh = [1; 0];
                case 'ZV',   sh = [1/2, 1/2; 0, T/2];
                case 'ZVD',  sh = [1/4, 1/2, 1/4; 0, T/2, T];
                case 'EI',   sh = [(1 + Vtol)/4, (1 - Vtol)/2, (1 + Vtol)/4; 0, T/2, T];
                otherwise,   error('crane.shaper: unknown type %s', type);
            end
        end

        function S = move_steps(t0, D, vmax, amax)
            if D == 0, S = zeros(0, 2); return; end
            v = min(vmax, sqrt(abs(D)*amax));
            S = [t0, sign(D)*v; t0 + abs(D)/v, -sign(D)*v];
        end

        function R = shape_steps(axis, S, sh, amax)
            R = zeros(0, 4);
            for k = 1:size(S, 1)
                for i = 1:size(sh, 2)
                    if sh(1,i) ~= 0
                        R(end+1, :) = [axis, S(k,1) + sh(2,i), abs(S(k,2))/amax, sh(1,i)*sign(S(k,2))*amax];
                    end
                end
            end
        end

        function [P, V, A] = profile(R, t, P0)
            t = t(:).';
            P = repmat(P0(:), 1, numel(t));  V = zeros(3, numel(t));  A = zeros(3, numel(t));
            for k = 1:size(R, 1)
                ax = R(k,1);  d = R(k,3);  acc = R(k,4);
                s  = t - R(k,2);  sc = min(max(s, 0), d);
                A(ax,:) = A(ax,:) + acc*(s >= 0 & s < d);
                V(ax,:) = V(ax,:) + acc*sc;
                P(ax,:) = P(ax,:) + acc*(sc.^2/2 + d*max(s - d, 0));
            end
        end

        function c = command(S)
            if isfield(S, 'ramps') || strcmp(S.kind, 'commands')
                if isfield(S, 'ramps'), R = S.ramps; else, R = S.cmd.ramps; end
                c.ramps  = R;
                c.U      = @(t) ramp_accel(R, t);
                c.breaks = unique([R(:,2); R(:,2) + R(:,3)]);
                c.pwc    = true;
            else
                p = crane.params(S.cfg);
                c.U      = @(t) optimal_command(S, p, t);
                c.breaks = S.t_f;
                c.pwc    = false;
            end
        end

        function T = simulate(c, t, cfg, X0)
            if nargin < 4 || isempty(X0), X0 = [cfg.X0; 0]; end
            p = crane.params(cfg);
            opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);
            t = t(:).';
            inner = c.breaks(c.breaks > t(1) & c.breaks < t(end));
            edges = unique([t(1); inner(:); t(end)]).';
            X = zeros(11, numel(t));  X(:, 1) = X0;  Xk = X0;
            for j = 1:numel(edges) - 1
                ta = edges(j);  tb = edges(j+1);
                if c.pwc
                    Uj  = c.U((ta + tb)/2);
                    rhs = @(~, Xs) crane_dynamics(Xs, Uj, p);
                else
                    rhs = @(ts, Xs) crane_dynamics(Xs, c.U(ts), p);
                end
                sol = ode45(rhs, [ta tb], Xk, opts);
                in  = t >= ta & t <= tb;
                X(:, in) = deval(sol, t(in));
                Xk = sol.y(:, end);
            end
            T.t = t;  T.X = X;  T.U = c.U(t);  T.H = nan(1, numel(t));
            T.G = geometry(X, cfg);
            if c.pwc && numel(edges) > 1
                T.U_peak = max(abs(c.U((edges(1:end-1) + edges(2:end))/2)), [], 2);
                [~, V] = crane.profile(c.ramps, edges, zeros(3, 1));
                T.V_peak = max(abs(V), [], 2);
            end
        end

        function T = trajectory(S, t)
            if strcmp(S.kind, 'commands')
                T = crane.simulate(crane.command(S), t, S.cfg);
                return
            end
            p = crane.params(S.cfg);
            Z = solution_at(S, t);
            T.t = t;
            T.X = Z(1:11, :);
            T.U = optimal_inputs(Z, p);
            T.H = zeros(1, numel(t));
            for k = 1:numel(t), T.H(k) = hamiltonian_value(Z(:, k), p); end
            T.G = geometry(T.X, S.cfg);
        end

        function M = metrics(T, cfg)
            X = T.X;  G = T.G;
            v_pk = max(abs(X(6:8,:)), [], 2);
            u_pk = max(abs(T.U), [], 2);
            if isfield(T, 'V_peak'), v_pk = max(v_pk, T.V_peak); end
            if isfield(T, 'U_peak'), u_pk = max(u_pk, T.U_peak); end
            M.t_f         = T.t(end);
            M.H_spread    = max(T.H) - min(T.H);
            M.x_ratio     = max(X(1,:)) / cfg.xmax;
            M.v_ratio     = (v_pk ./ [cfg.dxmax; cfg.dlmax; cfg.dthmax]).';
            M.u_ratio     = (u_pk ./ [cfg.ddxmax; cfg.ddlmax; cfg.ddthmax]).';
            M.d_pin_min   = min(G.d_pin);
            M.d_cable_min = min(G.d_cable);
            M.reach_over  = max(G.r_rad) - cfg.xmax;
            M.windings    = X(11, end) / (2*pi);
            M.end_swing   = rad2deg(X(4:5, end)).';
            l = X(2, end);  w = sqrt(cfg.g / l);
            M.residual_parts = l * [hypot(X(4,end), X(9,end)/w), hypot(X(5,end), X(10,end)/w)];
            M.residual = hypot(M.residual_parts(1), M.residual_parts(2));
            tol = 1e-3;
            M.why = {};
            if M.x_ratio > 1 + tol,                           M.why{end+1} = 'x'; end
            if any(M.v_ratio > 1 + tol),                      M.why{end+1} = 'velocity'; end
            if any(M.u_ratio > 1 + tol),                      M.why{end+1} = 'acceleration'; end
            if M.d_pin_min < (cfg.r_p + cfg.c_clr)*(1 - tol), M.why{end+1} = 'payload-pin'; end
            if M.d_cable_min < cfg.r_p,                       M.why{end+1} = 'cable-pin'; end
            if abs(M.windings - cfg.kdir) > 0.25,             M.why{end+1} = 'windings'; end
            M.admissible = isempty(M.why);
        end

        function report(name, M, cfg)
            if M.admissible, verdict = 'ADMISSIBLE'; else, verdict = ['NOT ADMISSIBLE (' strjoin(M.why, ', ') ')']; end
            fprintf('%s: t_f = %.2f s | %s\n', name, M.t_f, verdict);
            fprintf('  reach past xmax %+6.1f mm | payload-pin margin %6.1f mm | cable-pin margin %6.1f mm\n', ...
                1000*M.reach_over, 1000*(M.d_pin_min - cfg.r_p - cfg.c_clr), 1000*(M.d_cable_min - cfg.r_p));
            fprintf('  |v|/vmax %.2f %.2f %.2f | |a|/amax %.2f %.2f %.2f | loops %+.3f\n', M.v_ratio, M.u_ratio, M.windings);
            fprintf('  swing left at t_f %.1f mm (radial %.1f, tangential %.1f)\n', 1000*M.residual, 1000*M.residual_parts);
        end

        function f = file(name)
            d = fullfile(fileparts(mfilename('fullpath')), 'results');
            if ~isfolder(d), mkdir(d); end
            f = fullfile(d, name);
        end
    end
end

%% Local functions
function G = geometry(X, cfg)
    p  = crane.params(cfg);
    N  = size(X, 2);  x = X(1, :);  th = X(3, :);
    G.Qp    = payload_position(X, p);
    G.P     = [x.*cos(th); x.*sin(th); zeros(1, N)];
    G.Jib   = [cfg.xmax*cos(th); cfg.xmax*sin(th); zeros(1, N)];
    G.r_rad = hypot(G.Qp(1,:), G.Qp(2,:));
    G.d_pin = hypot(G.Qp(1,:) - cfg.R_p, G.Qp(2,:));
    G.d_cable = inf(1, N);
    low   = G.Qp(3,:) < cfg.z_top;
    s_top = cfg.z_top ./ G.Qp(3, low);
    A     = G.P(1:2, low) + s_top .* (G.Qp(1:2, low) - G.P(1:2, low));
    AB    = G.Qp(1:2, low) - A;
    C     = [cfg.R_p; 0];
    s     = max(0, min(1, sum((C - A).*AB, 1) ./ max(sum(AB.^2, 1), eps)));
    G.d_cable(low) = vecnorm(A + s.*AB - C);
end

function U = ramp_accel(R, t)
    t = t(:).';  U = zeros(3, numel(t));
    for k = 1:size(R, 1)
        on = t >= R(k,2) & t < R(k,2) + R(k,3);
        U(R(k,1), on) = U(R(k,1), on) + R(k,4);
    end
end

function U = optimal_command(S, p, t)
    t = t(:).';  U = zeros(3, numel(t));
    k = t <= S.t_f;
    if any(k), U(:, k) = optimal_inputs(solution_at(S, t(k)), p); end
end

function Z = solution_at(S, t)
    if S.time_scaled, Z = deval(S.sol, t / S.t_f); else, Z = deval(S.sol, t); end
end

function v = weight(cfg, name)
    if isfield(cfg, name), v = cfg.(name); else, v = NaN; end
end
