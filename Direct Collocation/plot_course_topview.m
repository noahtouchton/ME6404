%% plot_course_topview.m - top view of the obstacle course: trolley, payload measured and simulated
%
% Plan view in the course frame (pin 1 on +X, tower at the origin, mm). Draws:
%   - the trolley path (dotted gray, from the crane log if given, else the plan)
%   - the payload path measured by the crane (green, with arrows for the direction of travel)
%   - the payload path simulated from the plan (black dashed; ode45 through dynamics.m)
%   - the pins, their keep-out (pin + payload radius, dashed), the tower and the start/end
% Saves results/<COURSE>_topview.png.

clear; clc; close all;
%% ======================= knobs =======================
COURSE  = 's4_course_fmincon';        % results/<COURSE>.mat
HW_LOG  = '/Volumes/Public/Tower Crane/Course/2026-12-03_14-49-36_445276.xlsx';   % '' = sim only
PIN_DRAW_R = 60;                      % mm, size the pins are drawn (the keep-out ring is to scale)
ARROW_EVERY = 3.0;                    % s of travel between direction arrows
ARROW_SIZE  = 38;                     % mm
FONT = 20;

%% ======================= data =======================
here = fileparts(mfilename('fullpath'));
addpath(here);
S = load(fullfile(here, 'results', [COURSE '.mat']));
rot = -S.x(3, 1);                                  % course frame: the start (and pin 1) on +X
R2 = @(a) [cos(a) -sin(a); sin(a) cos(a)];
pay = @(x, l, th, phi, psi) [ (x + l.*sin(phi).*cos(psi)).*cos(th) - l.*sin(psi).*sin(th);
                                      (x + l.*sin(phi).*cos(psi)).*sin(th) + l.*sin(psi).*cos(th)];

% simulated payload: the plan's inputs through the nonlinear model (as sim_trajectory.m)
u_of_t = @(t) interp1(S.t, S.u.', t, 'linear', 0).';
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11, 'MaxStep', S.tf/S.N/4);
[ts, Xs] = ode45(@(t, x) dynamics(x, u_of_t(t)), [0 S.tf], S.x(:, 1), opts);
Xs = Xs.';
Qs = 1000 * R2(rot) * pay(Xs(1, :), Xs(2, :), Xs(3, :), Xs(4, :), Xs(5, :));
Ts = 1000 * R2(rot) * [Xs(1, :).*cos(Xs(3, :)); Xs(1, :).*sin(Xs(3, :))];

% measured payload, from the crane's output file
have_log = ~isempty(HW_LOG) && isfile(HW_LOG);
if ~isempty(HW_LOG) && ~have_log
    warning('Crane log not found (%s): plotting the simulated path only.', HW_LOG);
end
if have_log
    L = readtable(HW_LOG, 'VariableNamingRule', 'preserve');
    L = L(~isnan(L.('Position Trolley [mm]')), :);
    xm  = L.('Position Trolley [mm]').' / 1000;
    thm = deg2rad(L.('Position Slew [deg]').');
    lm  = L.('Cable Length [mm]').' / 1000;
    phm = L.('Radial Swing [rad]').';
    psm = L.('Tangential Swing [rad]').';
    tm  = L.('Time [s]').';
    Qm = 1000 * R2(rot) * pay(xm, lm, thm, phm, psm);
    Tt = 1000 * R2(rot) * [xm.*cos(thm); xm.*sin(thm)];
else
    Qm = zeros(2, 0);  tm = [];  Tt = Ts;
end

%% ======================= figure =======================
green = [0.44 0.68 0.19];  pin_c = [0.25 0.25 0.25];
fig = figure('Color', 'w', 'Position', [100 100 1150 820]);
ax = axes(fig);  hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');  axis(ax, 'equal');
ax.FontSize = FONT;  ax.GridAlpha = 0.12;  ax.LineWidth = 1;
a = linspace(0, 2*pi, 200);
hT = plot(ax, Tt(1, :), Tt(2, :), ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.3);
for j = 1:numel(S.obs)
    c = 1000 * R2(rot) * S.obs(j).xy(:);
    rk = 1000 * (S.obs(j).R + S.R_pay);
    plot(ax, c(1) + rk*cos(a), c(2) + rk*sin(a), '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.8);
    fill(ax, c(1) + PIN_DRAW_R*cos(a), c(2) + PIN_DRAW_R*sin(a), pin_c, 'EdgeColor', 'none');
    text(ax, c(1), c(2) - 0.6*rk, sprintf('Pin %d', j), 'FontSize', FONT, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
fill(ax, 30*cos(a), 30*sin(a), 'k', 'EdgeColor', 'none');
text(ax, 30, -60, 'Tower', 'FontSize', FONT, 'VerticalAlignment', 'top');
hS = plot(ax, Qs(1, :), Qs(2, :), 'k--', 'LineWidth', 2.2);
if have_log
    hM = plot(ax, Qm(1, :), Qm(2, :), '-', 'Color', green, 'LineWidth', 2.6);
    uistack(hS, 'top');
    draw_arrows(ax, Qm, tm, ARROW_EVERY, ARROW_SIZE, green);
else
    draw_arrows(ax, Qs, ts.', ARROW_EVERY, ARROW_SIZE, green);
end
p0 = 1000 * R2(rot) * [S.x(1, 1)*cos(S.x(3, 1)); S.x(1, 1)*sin(S.x(3, 1))];
hP = plot(ax, p0(1), p0(2), 'kp', 'MarkerSize', 26, 'MarkerFaceColor', 'k');
plot(ax, p0(1), p0(2), 'p', 'MarkerSize', 12, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'y');
xlabel(ax, 'X (mm)');  ylabel(ax, 'Y (mm)');
allx = [Qs(1, :), Tt(1, :), Qm(1, :)];  ally = [Qs(2, :), Tt(2, :), Qm(2, :)];
xlim(ax, [min(allx) - 80, max(allx) + 150]);  ylim(ax, [min(ally) - 60, max(ally) + 60]);
if have_log
    lg = legend(ax, [hT hM hS hP], {'Trolley', 'Payload, measured', 'Payload, simulated', 'Start and end'});
else
    lg = legend(ax, [hT hS hP], {'Trolley', 'Payload, simulated', 'Start and end'});
end
lg.Location = 'northwest';  lg.FontSize = FONT;  lg.Box = 'on';
out = fullfile(here, 'results', [COURSE '_topview.png']);
exportgraphics(fig, out, 'Resolution', 200);
fprintf('Saved %s\n', out);

function draw_arrows(ax, Q, t, every, sz, col)
% Filled triangles along the path, pointing the way it travels, every EVERY s of motion.
d = [0, vecnorm(diff(Q, 1, 2))];
moving = d > 0.05;                                  % skip the time spent at rest
tk = t(1) + every/2;
for k = 2:size(Q, 2) - 1
    if t(k) >= tk && moving(k)
        tk = t(k) + every;
        j = min(size(Q, 2), k + 3);  i = max(1, k - 3);
        v = Q(:, j) - Q(:, i);  if norm(v) < 1e-6, continue; end
        v = v / norm(v);  n = [-v(2); v(1)];
        P = Q(:, k) + [sz*v, -0.6*sz*v + 0.55*sz*n, -0.6*sz*v - 0.55*sz*n];
        fill(ax, P(1, :), P(2, :), col, 'EdgeColor', col);
    end
end
end
