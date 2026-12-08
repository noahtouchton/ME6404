%% Five test maneuvers for comparing against input shaping

clc; clear; close all;

%% Run settings
SCENARIO     = 2;
PREVIEW_ONLY = false;
RUN_SIM      = true;
SPEED_WEIGHT = 3.0;
OBSTACLE_MARGIN = 0.05;
EXPORT_MODE  = 'A';

%% Scenario parameters

S1.trolley      = 0.550;
S1.cable        = 1.350;
S1.start_slew   = 196;
S1.sweep_angles = [15 30 60 90];
S1.tf_guess     = [];

S2.mode            = 'pass';
pin_theta = 241;
pin_dist  = 0.42;
pin_x = pin_dist * cosd(pin_theta);
pin_y = pin_dist * sind(pin_theta);

S2.pin_xy          = [pin_x pin_y];
S2.pin_radius      = 0.20;
S2.pin_height      = 0.89;
S2.start           = [0.550 1.350 196];
S2.finish          = [0.550 1.350 286];
S2.pass_side       = 'outside';
S2.loop_direction  = 'ccw';
S2.guess_clearance = 0.08;
S2.tf_guess        = [];

S3.wall_end_A      = [-0.05 0.05];
S3.wall_end_B      = [ 0.65 0.05];
S3.thickness       = 0.04;
S3.height          = 1.5;
S3.start           = [0.8 1.0 -20];
S3.finish          = [0.4 1.2  30];
S3.go_around       = 'B';
S3.guess_clearance = 0.08;
S3.tf_guess        = [];

S4.start    = [0.6 1.3  0];
S4.finish   = [0.6 0.7 90];
S4.tf_guess = [];

S5.start       = [0.3  1.0  0];
S5.finish      = [0.85 1.0 60];
S5.guess_shape = 'arc';
S5.tf_guess    = [];

%% Scenario setup
here = fileparts(mfilename('fullpath'));
addpath(here);
base = struct('name', '', 'start', [], 'finish', [], 'obstacles', struct('kind', {}), ...
              'waypoints', zeros(2, 0), 'guess_shape', 'arc', 'tf_guess', [], ...
              'time_weight', SPEED_WEIGHT, 'preview_only', PREVIEW_ONLY, ...
              'obstacle_stiffness_start', 1e-2, 'obstacle_margin', OBSTACLE_MARGIN, ...
              'export_mode', EXPORT_MODE, ...
              'out_dir', fullfile(here, 'results'));

switch SCENARIO
    case 1
        n = numel(S1.sweep_angles);
        tf_all = nan(1, n);  swing_all = nan(1, n);
        for i = 1:n
            scn = base;
            ang = S1.sweep_angles(i);
            scn.name     = sprintf('s1_angle_sweep_%gdeg', ang);
            scn.start    = [S1.trolley, S1.cable, S1.start_slew];
            scn.finish   = [S1.trolley, S1.cable, S1.start_slew + ang];
            scn.tf_guess = S1.tf_guess;
            traj = solve_scenario_bvp(scn);
            if ~isempty(traj), tf_all(i) = traj.tf;  swing_all(i) = traj.peak_swing_deg; end
        end
        if ~PREVIEW_ONLY
            T = table(S1.sweep_angles(:), tf_all(:), swing_all(:), ...
                      'VariableNames', {'slew_deg', 'move_time_s', 'peak_swing_deg'});
            fprintf('\nAngle sweep summary:\n');  disp(T);
            writetable(T, fullfile(base.out_dir, 's1_angle_sweep_summary.csv'));
            figure('Name', 'Angle sweep', 'Color', 'w');
            plot(abs(S1.sweep_angles), tf_all, 'o-', 'LineWidth', 1.5);  grid on;
            xlabel('slew angle (deg)');  ylabel('optimal move time (s)');
            title(sprintf('Angle sweep: trolley %.2f m, cable %.2f m', S1.trolley, S1.cable));
        end

    case 2
        scn = base;
        scn.obstacles = pin_obstacle(S2);
        scn.start     = S2.start;
        scn.tf_guess  = S2.tf_guess;
        c = S2.pin_radius + 0.08 + OBSTACLE_MARGIN + S2.guess_clearance;
        switch S2.mode
            case 'pass'
                if isequal(S2.start, S2.finish)
                    error(['Scenario 2: S2.start and S2.finish are the same pose, so ''pass'' has ' ...
                           'nowhere to go. Use S2.mode = ''loop'' to circle the pin and come back.']);
                end
                scn.name   = sprintf('s2_pin_pass_%s', S2.pass_side);
                scn.finish = S2.finish;
                scn.waypoints = pin_pass_waypoints(S2, c);
            case 'loop'
                name = sprintf('s2_pin_loop_%s', S2.loop_direction);
                [wp1, wp2, far_pose] = pin_loop_legs(S2, c);
                check_reach([wp1, wp2], 'Scenario 2 (loop)', 'S2.pin_xy or S2.guess_clearance');
                fprintf('Scenario 2 loop: stop on the far side of the pin at [%.3f m, %.3f m, %.1f deg]\n', far_pose);
                leg1 = scn;  leg1.name = [name '_leg1'];  leg1.finish = far_pose;  leg1.waypoints = wp1;
                leg2 = scn;  leg2.name = [name '_leg2'];  leg2.start  = far_pose;  leg2.finish = S2.start;
                leg2.waypoints = wp2;
                traj1 = solve_scenario_bvp(leg1);
                traj2 = solve_scenario_bvp(leg2);
                if ~PREVIEW_ONLY
                    traj = join_legs(traj1, traj2, scn);
                    save(fullfile(base.out_dir, [name '.mat']), '-struct', 'traj');
                    save(fullfile(here, 'trajectory.mat'), '-struct', 'traj');
                    export_xlsx(fullfile(base.out_dir, [name '.xlsx']), traj.t, traj.x, traj.x_ub(6:8), EXPORT_MODE);
                    fprintf('Joined the two legs: t_f = %.2f s (%.2f + %.2f), saved %s.mat / .xlsx\n', ...
                            traj.tf, traj1.tf, traj2.tf, name);
                end
            otherwise
                error('S2.mode must be ''pass'' or ''loop''.');
        end
        if strcmp(S2.mode, 'pass')
            check_reach(scn.waypoints, 'Scenario 2 (pass)', 'S2.pin_xy, S2.guess_clearance or S2.pass_side');
            traj = solve_scenario_bvp(scn);
        end

    case 3
        scn = base;
        scn.name      = sprintf('s3_wall_around_%s', S3.go_around);
        scn.obstacles = struct('kind', 'wall', 'a', S3.wall_end_A, 'b', S3.wall_end_B, ...
                               'thickness', S3.thickness, 'height', S3.height);
        scn.start     = S3.start;
        scn.finish    = S3.finish;
        scn.tf_guess  = S3.tf_guess;
        scn.waypoints = wall_waypoints(S3, OBSTACLE_MARGIN);
        scn.guess_shape = 'straight';
        check_reach(scn.waypoints, 'Scenario 3', 'the wall ends or S3.guess_clearance');
        traj = solve_scenario_bvp(scn);

    case 4
        scn = base;
        scn.name     = 's4_lift_while_swinging';
        scn.start    = S4.start;
        scn.finish   = S4.finish;
        scn.tf_guess = S4.tf_guess;
        traj = solve_scenario_bvp(scn);

    case 5
        scn = base;
        scn.name        = 's5_trolley_and_slew';
        scn.start       = S5.start;
        scn.finish      = S5.finish;
        scn.guess_shape = S5.guess_shape;
        scn.tf_guess    = S5.tf_guess;
        traj = solve_scenario_bvp(scn);

    otherwise
        error('SCENARIO must be 1 to 5.');
end

if RUN_SIM && ~PREVIEW_ONLY
    run(fullfile(here, 'sim_trajectory.m'));
end

%% Initial path helpers
function o = pin_obstacle(S2)
o = struct('kind', 'pin', 'xy', S2.pin_xy, 'radius', S2.pin_radius, 'height', S2.pin_height);
end

function P = pose_xy(pose)
P = pose(1) * [cosd(pose(3)); sind(pose(3))];
end

function wp = pin_pass_waypoints(S2, c)
pin = S2.pin_xy(:);
radial = pin / norm(pin);
switch S2.pass_side
    case 'outside', side = radial;
    case 'inside',  side = -radial;
    otherwise, error('S2.pass_side must be ''outside'' or ''inside''.');
end
A = pose_xy(S2.start) - pin;  B = pose_xy(S2.finish) - pin;
a_side = atan2(side(2), side(1));
a0 = atan2(A(2), A(1));  a1 = atan2(B(2), B(1));
d0 = wrap_pi(a_side - a0);  d1 = wrap_pi(a1 - a_side);
ang = [a0 + 0.5*d0, a_side, a_side + 0.5*d1];
wp = pin + c * [cos(ang); sin(ang)];
if norm(pose_xy(S2.start) - pin) < c || norm(pose_xy(S2.finish) - pin) < c
    warning('The start or finish pose is within guess_clearance of the pin; the guess may cut close.');
end
end

function [wp1, wp2, far_pose] = pin_loop_legs(S2, c)
pin = S2.pin_xy(:);
A = pose_xy(S2.start) - pin;
switch S2.loop_direction
    case 'ccw', sgn = 1;
    case 'cw',  sgn = -1;
    otherwise, error('S2.loop_direction must be ''ccw'' or ''cw''.');
end
a0 = atan2(A(2), A(1));
a1 = a0 + sgn*deg2rad(30:30:150);  a2 = a0 + sgn*deg2rad(210:30:330);
wp1 = pin + c * [cos(a1); sin(a1)];
wp2 = pin + c * [cos(a2); sin(a2)];
F   = pin + c * [cos(a0 + pi); sin(a0 + pi)];
P  = [pose_xy(S2.start), wp1, F];
th = unwrap(atan2(P(2, :), P(1, :)));
far_pose = [norm(F), S2.start(2), S2.start(3) + rad2deg(th(end) - th(1))];
end

function traj = join_legs(a, b, scn)
tb = b.t + a.tf;  tb(1) = tb(1) + 1e-9;
traj = a;
traj.t   = [a.t, tb];
traj.x   = [a.x, b.x];
traj.u   = [a.u, b.u];
traj.lam = [a.lam, b.lam];
traj.tf  = a.tf + b.tf;
traj.N   = numel(traj.t) - 1;
traj.scenario = scn;
traj.scenario.legs = {a.scenario, b.scenario};
traj.leg_tf = [a.tf, b.tf];
traj.peak_swing_deg  = max(a.peak_swing_deg, b.peak_swing_deg);
traj.min_clearance_m = min(a.min_clearance_m, b.min_clearance_m);
traj.created = char(datetime('now'));
end

function wp = wall_waypoints(S3, margin)
a = S3.wall_end_A(:);  b = S3.wall_end_B(:);
switch S3.go_around
    case 'A', E = a;  d = (a - b) / norm(a - b);
    case 'B', E = b;  d = (b - a) / norm(b - a);
    otherwise, error('S3.go_around must be ''A'' or ''B''.');
end
n = [-d(2); d(1)];
c = S3.thickness/2 + 0.08 + margin + S3.guess_clearance;
sA = sign(n.' * (pose_xy(S3.start)  - E));
sB = sign(n.' * (pose_xy(S3.finish) - E));
if sA == sB
    wp = zeros(2, 0);
    fprintf('Scenario 3: start and finish are on the same side of the wall, so the guess goes straight.\n');
else
    wp = [E + c*d + c*sA*n, E + c*d + c*sB*n];
end
end

function check_reach(wp, who, knobs)
r = vecnorm(wp, 2, 1);
bad = r > 0.905 | r < 0.52;
if any(bad)
    error(['%s: the guess path has to pass %.0f mm from the mast to get around the obstacle, but ' ...
           'the trolley only reaches 520 to 905 mm. Change %s.'], ...
          who, 1000*r(find(bad, 1)), knobs);
end
end

function a = wrap_pi(a)
a = mod(a + pi, 2*pi) - pi;
end
