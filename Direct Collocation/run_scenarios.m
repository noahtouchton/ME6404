%% run_scenarios.m - Four test maneuvers for comparing against input shaping
%
% HOW TO USE
%   1. Pick a scenario number in STEP 1.
%   2. Change the knobs for THAT scenario only, in its section in STEP 2. Every knob has
%      a comment saying what it does and what units it is in.
%   3. Press Run. The solver (Pontryagin / bvp4c, the same method as optimizeBVP.m) prints
%      its progress, then the 3D sim plays the result.
%   Not sure your obstacle or path setup makes sense? Set PREVIEW_ONLY = true first. It
%   draws the starting guess and the obstacles from above in about a second, without solving.
%
% UNITS AND COORDINATES
%   Lengths are in meters, angles in degrees.
%   The crane mast is at X = 0, Y = 0. Slew angle 0 deg points along +X, 90 deg along +Y.
%   A crane POSE is written [trolley, cable, slew]:
%     trolley = distance of the trolley from the mast   (0.52 to 0.905 m)
%     cable   = cable length below the jib               (0.67 to 1.43 m)
%     slew    = jib angle                                (35 to 345 deg)
%   These are the real crane's limits (radius 500-925 mm, hoist 650-1450 mm, slew 30-350 deg)
%   less a small margin. The solver keeps the whole move inside them.
%   The jib is 2.0 m above the floor, so the payload hangs at a height of 2.0 - cable.
%   Obstacle positions are floor X/Y points in meters. To find the X/Y of a crane pose:
%   X = trolley*cosd(slew), Y = trolley*sind(slew).
%
% THE STARTING GUESS
%   The solver needs a rough path to start from. Each scenario builds one for you from its
%   knobs, so you rarely need to touch it. If a solve fails, the knobs worth trying first are
%   tf_guess (the guessed move time) and guess_clearance (how wide the guess goes around
%   obstacles).
%
% OUTPUT (in the results/ folder)
%   <name>.mat    the solved trajectory (same format as optimizeBVP.m)
%   <name>.xlsx   the planned SPEEDS as % of max speed, for the crane GUI upload
%                 (the GUI's Continuous mode reads each column as a speed command)
%                 (format A or B, chosen with EXPORT_MODE)
%   The last solve is also copied to trajectory.mat, which sim_trajectory.m plays.
%   The hardware limits are fixed and set in solve_scenario_bvp.m.

clc; clear; close all;

%% ======================= STEP 1: choose what to run =======================
SCENARIO     = 2;       % 1 angle sweep | 2 pin | 3 wall | 4 obstacle course (3 pins)
PREVIEW_ONLY = false;   % true = only draw the starting guess and obstacles, don't solve
RUN_SIM      = true;    % true = play the result in sim_trajectory.m after solving
SPEED_WEIGHT = 3.0;     % speed vs. smoothness. 3 = near minimum time (fast, hits the limits).
                        % Lower (e.g. 0.5) = slower, gentler moves. Use the same value for
                        % every scenario you plan to compare.
OBSTACLE_MARGIN = 0.05; % m, extra keep-out the solver adds around every pin and wall. The obstacle
                        % barrier is soft, so fast moves push a little way into it; this keeps
                        % that out of the real obstacle. Raise it if a solve warns about going
                        % into an obstacle. The guess paths go around the margin too.
PAYLOAD_RADIUS = 0.1651; % m, payload radius (6.5 in). The solver keeps this much clearance
                        % between the payload center and every pin and wall; the guesses use it too.
EXPORT_MODE  = 'B';     % .xlsx format for the GUI. 'A' = time_s | trolley | slew | hoist
                        % 'B' = Crane Traj | Time step (0,1,2..) | Tangential (= trolley) | Radial (= slew) | Height (hoist)
                        % Both use 0.05 s steps. A stops after the move, B is padded with 0s to 1601 rows.

%% ======================= STEP 2: scenario knobs ===========================

% ---------- Scenario 1: ANGLE SWEEP ----------------------------------------
% A pure slew, rest to rest, at a fixed trolley position and cable length. One solve per
% angle in sweep_angles, so you can plot move time vs. slew angle. Short slews are where
% an input shaper's added delay hurts most.
S1.trolley      = 0.550;            % m, trolley distance from the mast (held for the whole move)
S1.cable        = 1.350;            % m, cable length (held). Longer = slower swing period
S1.start_slew   = 196;              % deg, where every move starts
S1.sweep_angles = [15 30 60 90];  % deg, how far to slew. Each one is a separate solve.
                                  % Negative = slew the other way.
S1.tf_guess     = [];             % s, guessed move time. [] = estimated automatically

% ---------- Scenario 2: PIN ------------------------------------------------
% A vertical pin (a thin post) the payload must go around.
%   mode = 'pass': move from start to finish, passing the pin on one side.
%   mode = 'loop': ONE continuous move from S2.start all the way around the pin and back to
%                  S2.start (S2.finish is not used). The solver tracks the angle the payload
%                  has turned around the pin as an extra state and requires it to reach 360 deg,
%                  so the path has to go around. Put S2.start between the mast and the pin.
% The default pin sits right on the slew arc between start and finish, centered at 420 mm
% from the mast. Its keep-out zone reaches from the mast side out to ~750 mm, and the trolley
% can't go below 500 mm, so the only way past is to swing the trolley OUT to ~800 mm while
% slewing, then back in.
S2.mode            = 'loop';
pin_theta = 241;                  % deg, slew angle of the pin center (halfway from start to finish)
pin_dist  = 0.80;                 % m, distance of the pin center from the mast
pin_x = pin_dist * cosd(pin_theta);
pin_y = pin_dist * sind(pin_theta);

S2.pin_xy          = [pin_x pin_y];   % m, floor X/Y of the pin center
S2.pin_radius      = 0.0254;        % m, pin radius (PAYLOAD_RADIUS is added for you)
S2.pin_height      = 0.89;         % m, pin height, used for drawing and the clearance check only
                                  % (the solver keeps the payload out of the pin's whole footprint)
S2.start           = [0.550 1.350 241];   % pose [trolley m, cable m, slew deg]. 'loop': also the
                                  % finish; put it between the mast and the pin
S2.finish          = [0.550 1.350 241];   % pose, 'pass' mode only ('loop' ends at the start)


S2.pass_side       = 'outside';   % 'pass' mode: 'outside' = go around the far side of the pin
                                  % (away from the mast), 'inside' = the side nearer the mast
S2.loop_direction  = 'ccw';       % 'loop' mode: 'ccw' or 'cw' around the pin, seen from above
S2.guess_clearance = 0.05;        % m, how far from the pin's keep-out zone the guess path
                                  % passes. Bigger = safer start, possibly a slower answer
S2.tf_guess        = [];          % s, guessed move time. [] = estimated automatically

% ---------- Scenario 3: WALL -----------------------------------------------
% A straight wall between the start and finish. The payload has to go around one end.
% To test "stop right next to a wall", put the finish pose close to the wall instead,
% on the same side as the start.
S3.wall_end_A      = [-0.05 0.05];  % m, floor X/Y of one end of the wall
S3.wall_end_B      = [ 0.65 0.05];  % m, floor X/Y of the other end
S3.thickness       = 0.04;          % m, wall thickness
S3.height          = 1.5;           % m, wall height, used for drawing and the clearance check only
S3.start           = [0.8 1.0 -20]; % pose [trolley m, cable m, slew deg]
S3.finish          = [0.4 1.2  30]; % pose
S3.go_around       = 'B';           % which wall end the guess goes around: 'A' or 'B'
S3.guess_clearance = 0.08;          % m, how far past the wall end's keep-out zone the guess goes
S3.tf_guess        = [];            % s, guessed move time. [] = estimated automatically

% ---------- Scenario 4: OBSTACLE COURSE ------------------------------------
% Three pins. ONE continuous move from S4.start that weaves between them, passing each pin
% on the side its route row says, and comes back to S4.start.
S4.pins = [pin_theta pin_dist;   % pin 1: the Scenario 2 loop pin. [slew deg, distance of the pin center from the mast m]
           177 0.830;            % pin 2
           119 0.758];           % pin 3
S4.pin_radius = 0.0254;          % m, radius of every pin (PAYLOAD_RADIUS is added for you)
S4.pin_height = 0.89;            % m, pin height (all the same), used for drawing and the clearance check only
S4.start      = S2.start;        % pose [trolley m, cable m, slew deg]; also the finish. It sits between
                                 % the mast and pin 1, so ending there counts as passing pin 1 inside.
% The route: the pins in the order they are passed, and on which side.
%   'outside' = the far side of the pin (away from the mast), 'inside' = the side nearer the mast.
%   Listing the same pin twice in a row = go past it, turn around, and pass it again.
%   To reverse direction, list the same pin twice. Every pin the path crosses on the way has to be listed.
% The default loops all three pins: each one is passed once each way on opposite sides, and the
% path crosses over between neighbouring pins.
% What the room asks (payload 165 mm + 50 mm margin, trolley 520-905 mm):
%   pins 1, 2 (800 mm): inside is easy; outside needs the payload swung ~135 mm past the reach
%                       (the Scenario 2 loop does this).
%   pin 3 (720 mm):     inside needs the payload swung ~40 mm inside the trolley's 520 mm
%                       floor; outside ~55 mm past the reach.
S4.route = { 1  'outside'        % leave the start, swing around the outside of pin 1 ...
             2  'inside'         % ... cross over, inside pin 2
             3  'outside'        % ... cross over, outside pin 3
             3  'inside'         % turn around past pin 3, back inside it (loop around pin 3)
             2  'outside'        % cross over, outside pin 2 (loop around pin 2)
             1  'inside' };      % cross over, back to the start inside pin 1 (loop around pin 1)
S4.guess_clearance = 0.05;       % m, how far from each pin's keep-out zone the guess passes
S4.turn_past       = 10;         % deg, how far past a pin's keep-out the guess turns around
S4.tf_guess        = [];         % s, guessed move time. [] = estimated automatically

%% ================= Nothing below needs editing ===========================
here = fileparts(mfilename('fullpath'));
addpath(here);
base = struct('name', '', 'start', [], 'finish', [], 'obstacles', struct('kind', {}), ...
              'waypoints', zeros(2, 0), 'guess_shape', 'arc', 'tf_guess', [], ...
              'time_weight', SPEED_WEIGHT, 'preview_only', PREVIEW_ONLY, ...
              'obstacle_stiffness_start', 1e-2, 'obstacle_margin', OBSTACLE_MARGIN, ...
              'payload_radius', PAYLOAD_RADIUS, 'payload_radius_start', [], ...
              'guess_inside_ok', false, 'winding', [], ...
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
        c = S2.pin_radius + PAYLOAD_RADIUS + OBSTACLE_MARGIN + S2.guess_clearance;   % guess radius around the pin center
        switch S2.mode
            case 'pass'
                if isequal(S2.start, S2.finish)
                    error(['Scenario 2: S2.start and S2.finish are the same pose, so ''pass'' has ' ...
                           'nowhere to go. Use S2.mode = ''loop'' to circle the pin and come back.']);
                end
                scn.name   = sprintf('s2_pin_pass_%s', S2.pass_side);
                scn.finish = S2.finish;
                [scn.waypoints, clamped] = pin_pass_waypoints(S2, c);
                if clamped
                    % The circle around the pin is past the trolley's reach. The guess stops at
                    % the reach, and the solver has to SWING the payload the rest of the way.
                    scn.guess_inside_ok = true;
                    fprintf(['Scenario 2: going around the pin needs the payload past the trolley''s reach,\n' ...
                             '  so the guess stops at the reach and the solver must swing the payload around.\n']);
                end
            case 'loop'
                % ONE continuous move from S2.start all the way around the pin and back to
                % S2.start. A winding state (the angle the payload has turned around the pin)
                % must go from 0 to 360 deg, which forces the path around the pin.
                switch S2.loop_direction
                    case 'ccw', sgn = 1;
                    case 'cw',  sgn = -1;
                    otherwise, error('S2.loop_direction must be ''ccw'' or ''cw''.');
                end
                scn.name   = sprintf('s2_pin_loop_%s', S2.loop_direction);
                scn.finish = S2.start;
                [scn.waypoints, clamped] = pin_loop_waypoints(S2, c, sgn);
                scn.guess_shape     = 'straight';
                scn.guess_inside_ok = clamped;
                scn.winding = struct('center', S2.pin_xy(:), 'turns', sgn);   % checked: must turn 360 deg
                % The full circle around the pin doesn't fit in the trolley's reach, so the guess
                % crosses the real keep-out. Solve with a 50 mm payload first (a small keep-out
                % the solver can swing clear of), then grow it to PAYLOAD_RADIUS as the last stage.
                scn.payload_radius_start = min(0.05, PAYLOAD_RADIUS);
                if clamped
                    fprintf(['Scenario 2 loop: part of the circle around the pin is past the trolley''s reach,\n' ...
                             '  so the guess stops at the reach and the solver must swing the payload around there.\n']);
                end
                check_reach(scn.waypoints, 'Scenario 2 (loop)', 'S2.pin_xy or S2.guess_clearance');
                traj = solve_scenario_bvp(scn);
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
        scn.waypoints = wall_waypoints(S3, OBSTACLE_MARGIN, PAYLOAD_RADIUS);
        scn.guess_shape = 'straight';
        check_reach(scn.waypoints, 'Scenario 3', 'the wall ends or S3.guess_clearance');
        traj = solve_scenario_bvp(scn);

    case 4
        scn = base;
        scn.name      = 's4_obstacle_course';
        scn.obstacles = course_obstacles(S4);
        scn.start     = S4.start;
        scn.finish    = S4.start;
        scn.tf_guess  = S4.tf_guess;
        c = S4.pin_radius + PAYLOAD_RADIUS + OBSTACLE_MARGIN + S4.guess_clearance;   % guess radius around each pin
        [scn.waypoints, clamped] = course_waypoints(S4, c);
        scn.guess_shape     = 'straight';
        scn.guess_inside_ok = clamped;
        % As in the Scenario 2 loop: the passes don't fit in the trolley's reach with the full
        % keep-out, so solve with a 50 mm payload first, then grow it to PAYLOAD_RADIUS. The
        % barriers keep each pass on its side of its pin the whole time.
        scn.payload_radius_start = min(0.05, PAYLOAD_RADIUS);
        if clamped
            fprintf(['Scenario 4: some passes need the payload past the trolley''s reach, so the guess\n' ...
                     '  stops at the reach and the solver must swing the payload around there.\n']);
        end
        check_reach(scn.waypoints, 'Scenario 4', 'S4.pins or S4.guess_clearance');
        traj = solve_scenario_bvp(scn);
        if ~isempty(traj), course_side_check(traj, S4); end

    otherwise
        error('SCENARIO must be 1 to 4.');
end

if RUN_SIM && ~PREVIEW_ONLY
    run(fullfile(here, 'sim_trajectory.m'));     % plays trajectory.mat (the last solve)
end

%% ---------------- helpers: turn the knobs into a guess path ----------------
function o = pin_obstacle(S2)
o = struct('kind', 'pin', 'xy', S2.pin_xy, 'radius', S2.pin_radius, 'height', S2.pin_height);
end

function P = pose_xy(pose)
P = pose(1) * [cosd(pose(3)); sind(pose(3))];
end

function [wp, clamped] = pin_pass_waypoints(S2, c)
% Points every <= 15 deg on an arc of radius c around the pin, from the start's side to the
% finish's side through the chosen side. (Only 3 points let the straight segments between
% them cut the corner into a tight pin.)
pin = S2.pin_xy(:);
radial = pin / norm(pin);                          % from the mast out through the pin
switch S2.pass_side
    case 'outside', side = radial;
    case 'inside',  side = -radial;
    otherwise, error('S2.pass_side must be ''outside'' or ''inside''.');
end
A = pose_xy(S2.start) - pin;  B = pose_xy(S2.finish) - pin;
a_side = atan2(side(2), side(1));
% Directions from the pin toward the start and finish, swept through the chosen side
a0 = atan2(A(2), A(1));  a1 = atan2(B(2), B(1));
d0 = wrap_pi(a_side - a0);  d1 = wrap_pi(a1 - a_side);
sweep = d0 + d1;                                   % from a0 to a1 through a_side
n = max(3, ceil(abs(sweep) / deg2rad(15)));
ang = a0 + sweep * (1:n-1) / n;
wp = pin + c * [cos(ang); sin(ang)];
% Keep the guess where the trolley can go (520-905 mm, with 10 mm to spare). Where the circle
% goes past that, the payload has to get there by swinging, which the solver works out.
r = vecnorm(wp);  r_ok = min(max(r, 0.53), 0.895);
clamped = any(abs(r_ok - r) > 1e-9);
wp = wp .* (r_ok ./ r);
if norm(pose_xy(S2.start) - pin) < c || norm(pose_xy(S2.finish) - pin) < c
    warning('The start or finish pose is within guess_clearance of the pin; the guess may cut close.');
end
end

function [wp, clamped] = pin_loop_waypoints(S2, c, sgn)
% Points every 15 deg on a full circle of radius c around the pin, starting on the start
% pose's side and going around in direction sgn (+1 ccw, -1 cw). Kept within the trolley's
% reach (530-895 mm) like pin_pass_waypoints.
pin = S2.pin_xy(:);
A = pose_xy(S2.start) - pin;
a0 = atan2(A(2), A(1));
ang = a0 + sgn*deg2rad(15:15:345);
wp = pin + c * [cos(ang); sin(ang)];
r = vecnorm(wp);  r_ok = min(max(r, 0.53), 0.895);
clamped = any(abs(r_ok - r) > 1e-9);
wp = wp .* (r_ok ./ r);
end

function o = course_obstacles(S4)
o = struct('kind', {}, 'xy', {}, 'radius', {}, 'height', {});
for p = 1:size(S4.pins, 1)
    o(p).kind = 'pin';  o(p).xy = S4.pins(p, 2) * [cosd(S4.pins(p, 1)), sind(S4.pins(p, 1))];
    o(p).radius = S4.pin_radius;  o(p).height = S4.pin_height;
end
end

function wp = wall_waypoints(S3, margin, r_pay)
% Two points just past the chosen wall end: one on the start's side, one on the finish's.
a = S3.wall_end_A(:);  b = S3.wall_end_B(:);
switch S3.go_around
    case 'A', E = a;  d = (a - b) / norm(a - b);
    case 'B', E = b;  d = (b - a) / norm(b - a);
    otherwise, error('S3.go_around must be ''A'' or ''B''.');
end
n = [-d(2); d(1)];                                  % normal to the wall
c = S3.thickness/2 + r_pay + margin + S3.guess_clearance;
sA = sign(n.' * (pose_xy(S3.start)  - E));
sB = sign(n.' * (pose_xy(S3.finish) - E));
if sA == sB
    wp = zeros(2, 0);                               % same side: no need to go around
    fprintf('Scenario 3: start and finish are on the same side of the wall, so the guess goes straight.\n');
else
    wp = [E + c*d + c*sA*n, E + c*d + c*sB*n];
end
end

function check_reach(wp, who, knobs)
% The guess path has to stay where the trolley can put the payload (0.52 to 0.905 m from the
% mast: the real crane's 500-925 mm less the solver's 20 mm margin).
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
