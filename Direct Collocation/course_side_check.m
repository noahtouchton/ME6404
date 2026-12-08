function ok = course_side_check(traj, S4, do_plot, quiet)
% Which side of which pin the SOLVED payload path actually went, in order, against S4.route.
% A pass = the payload crossing the line from the mast through a pin center. Also draws the
% top view with a label at every pass and saves it as <name>_top.png.
%   do_plot (default true) : draw and save the top view
%   quiet   (default false): no table, no warning (for the parallel sweep's workers)
%   ok : true if every pass is on the side the route asks for
if nargin < 3, do_plot = true; end
if nargin < 4, quiet = false; end
X = traj.x;  t = traj.t(:).';
x = X(1, :);  l = X(2, :);  th = X(3, :);  phi = X(4, :);  psi = X(5, :);
rx = x + l.*sin(phi).*cos(psi);  ry = l.*sin(psi);
qx = rx.*cos(th) - ry.*sin(th);  qy = rx.*sin(th) + ry.*cos(th);
ang = rad2deg(unwrap(atan2(qy, qx)));
ang = ang - ang(1) + mod(ang(1), 360);              % slew-style angle, 0-360 (the crane can't wrap)
rad = hypot(qx, qy);
ev = zeros(0, 5);                   % [time, pin, side (1 outside, 0 inside), index, direction]
[home, ~] = course_home_pin(S4);
for p = 1:size(S4.pins, 1)
    thp = S4.pins(p, 1);
    if p == home
        % The start sits on this pin's line. Shift the line 0.5 deg to the side the path
        % leaves toward, so the start counts as on that side and coming home is a crossing.
        k0 = find(abs(ang - ang(1)) > 1, 1);
        if ~isempty(k0), thp = thp - 0.5*sign(ang(k0) - ang(1)); end
    end
    f = ang - thp;
    for i = find(diff(f >= 0) ~= 0)
        a = f(i) / (f(i) - f(i+1));
        r = rad(i) + a*(rad(i+1) - rad(i));
        ev(end+1, :) = [t(i) + a*(t(i+1) - t(i)), p, r > S4.pins(p, 2), i, sign(f(i+1) - f(i))]; %#ok<AGROW>
    end
end
ev = sortrows(ev, 1);
% A crossing undone right away (same pin, same side, back the other way) is a wiggle, not a pass.
k = 1;
while k < size(ev, 1)
    if all(ev(k, 2:3) == ev(k+1, 2:3)) && ev(k, 5) == -ev(k+1, 5)
        ev(k:k+1, :) = [];  k = max(1, k - 1);
    else
        k = k + 1;
    end
end
names = {'inside', 'outside'};
if ~quiet, fprintf('\nObstacle course passes (planned path):\n   #   time   pin   wanted    got\n'); end
nr = size(S4.route, 1);  ok = size(ev, 1) == nr;
for k = 1:max(nr, size(ev, 1))
    if k <= nr, want = sprintf('%d %-7s', S4.route{k, 1}, S4.route{k, 2}); else, want = '   -      '; end
    if k <= size(ev, 1)
        got = sprintf('%d %-7s', ev(k, 2), names{ev(k, 3) + 1});  tt = sprintf('%5.1f s', ev(k, 1));
    else
        got = '-';  tt = '      ';
    end
    match = k <= nr && k <= size(ev, 1) && ev(k, 2) == S4.route{k, 1} && strcmp(names{ev(k, 3) + 1}, S4.route{k, 2});
    ok = ok && match;
    if ~quiet, fprintf('  %2d  %s   %s  %s%s\n', k, tt, want, got, repmat('   <-- differs', 1, ~match)); end
end
if quiet
elseif ok
    fprintf('  every pass is on the side the route asks for.\n');
else
    warning('%s: the solved path does not pass the pins as S4.route asks (see the table above).', traj.scenario.name);
end
if ~do_plot, return; end

fig = figure('Name', 'Obstacle course (top view)', 'Color', 'w');  hold on;  axis equal;  grid on;
a = linspace(0, 2*pi, 200);
plot(0.925*cos(a), 0.925*sin(a), ':', 'Color', [.5 .5 .5]);
plot(0.500*cos(a), 0.500*sin(a), ':', 'Color', [.5 .5 .5]);
plot(0, 0, 'k^', 'MarkerFaceColor', 'k');
for p = 1:size(S4.pins, 1)
    c = S4.pins(p, 2) * [cosd(S4.pins(p, 1)), sind(S4.pins(p, 1))];
    fill(c(1) + S4.pin_radius*cos(a), c(2) + S4.pin_radius*sin(a), [.85 .2 .2], 'EdgeColor', 'none');
    plot(c(1) + (S4.pin_radius + traj.R_pay)*cos(a), c(2) + (S4.pin_radius + traj.R_pay)*sin(a), ...
         '-', 'Color', [1 .6 .6]);
    text(c(1), c(2), sprintf('  pin %d', p), 'FontWeight', 'bold', 'Color', [.6 0 0]);
end
plot(qx, qy, 'b-', 'LineWidth', 1.5);
plot(qx(1), qy(1), 'go', 'MarkerFaceColor', 'g');
for k = 1:size(ev, 1)
    i = ev(k, 4);
    plot(qx(i), qy(i), 'b.', 'MarkerSize', 14);
    text(qx(i), qy(i), sprintf(' %d: pin %d %s', k, ev(k, 2), names{ev(k, 3) + 1}), 'FontSize', 8);
end
xlabel('X (m)');  ylabel('Y (m)');
title({'Obstacle course: payload path (blue), pins (red), payload must stay outside pink', ...
       sprintf('t_f = %.1f s', traj.tf)});
print(fig, fullfile(traj.scenario.out_dir, [traj.scenario.name '_top.png']), '-dpng', '-r150');
end
