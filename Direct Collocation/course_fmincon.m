%% course_fmincon.m - the obstacle course (Scenario 4) solved by direct collocation with fmincon
%
% One continuous move from START that passes the pins on the sides ROUTE asks for and comes
% back to START. Same pins, route labels and starting guess as Scenario 4 in run_scenarios.m,
% but solved directly (trapezoidal collocation + fmincon) instead of with Pontryagin / bvp4c,
% which can't converge on a move this long.
%
% HOW IT WORKS (the solve itself is course_solve.m)
%   Unknowns: the 10 states and 3 inputs at N+1 evenly spaced nodes, plus the move time t_f.
%   Cost:     effort 0.5*u'Ru (Bryson: R = 1/u_max^2) + swing + jerk, integrated over the move,
%             + speed_weight * t_f.
%   Equality constraints: the crane dynamics between nodes (trapezoidal rule).
%   Inequality constraints: at every node AND every midpoint between nodes, the payload center
%     stays outside every pin's keep-out circle (pin radius + payload radius + margin).
%   Bounds: the real crane's limits less a small margin, the max speeds and accelerations,
%     the swing limit, and the start/finish at rest.
%   Starting guess: the payload follows the route path; where the trolley can't reach around a
%     pin, a radial swing makes up the rest. Even pace with a smooth start and stop.
%
% PARALLEL SWEEP
%   One fmincon solve can't be split across cores, so this solves several versions of the
%   course at once (Parallel Computing Toolbox, one per core): every pair of MARGINS x
%   SMOOTH_WEIGHTS. It keeps the SAFEST good one: feasible with every pass on its route side,
%   the largest margin, ties broken by the smoothest (lowest RMS jerk). Without the toolbox (or with
%   USE_PARALLEL = false) the versions run one after another.
%
% OUTPUT (results/ folder): s4_course_fmincon.mat / .xlsx (EXPORT_MODE) / _top.png / .gif for
% the chosen version, every version's .mat in results/s4_course_fmincon_sweep/, and
% trajectory.mat, which sim_trajectory.m plays.

clc; clear; close all;

%% ======================= knobs =======================
P.pins = [241 0.800;             % pin 1 (the Scenario 2 loop pin): [slew deg, distance from the mast m]
          177 0.830;             % pin 2
          119 0.758];            % pin 3
P.pin_radius = 0.0254;           % m, every pin
P.pin_height = 0.89;             % m, for drawing and the sim's clearance check
P.start = [0.550 1.350 241];     % pose [trolley m, cable m, slew deg]; also the finish
% Passes in order: pin number and 'outside' (away from the mast) or 'inside' (nearer the mast).
% Same pin twice in a row = turn around past it. A pin passed once each way on opposite sides
% gets looped. This one loops all three pins (crossing over between them).
P.route = { 1 'outside'
            2 'inside'
            3 'outside'
            3 'inside'
            2 'outside'
            1 'inside' };
P.payload_radius  = 0.1651;      % m
P.speed_weight    = 3.0;         % speed vs. smoothness, as in run_scenarios.m (3 = near minimum time)
P.nodes_per_s     = 12;          % collocation nodes per second of guessed move time
P.swing_weight    = 1.0;         % cost on swing: integral of (swing / 10 deg)^2; 0 = off (wild swings)
P.max_swing_deg   = 25;          % deg, hard limit on both swing angles
P.guess_clearance = 0.05;        % m, how far outside the keep-outs the guess aims
P.guess_pace      = 0.8;         % the guess moves at this fraction of max speed (slowest axis)
P.ramp_s          = 3;           % s, the guess's speed-up / slow-down time at the start and end
P.turn_past       = 10;          % deg, how far past a pin's keep-out the guess turns around
P.max_iter        = 5000;        % fmincon iterations per version
P.time_limit_s    = 1500;        % s, stop a version that runs longer than this
P.stall_iters     = 400;         % stop a version still infeasible whose violation hasn't dropped by a
                                 % third over this many iterations (it's stuck; frees the core)

% The sweep: every pair below is one version, solved on its own core.
MARGINS        = [0.050 0.065 0.080 0.095]; % m, extra keep-out around every pin (bigger = safer)
SMOOTH_WEIGHTS = [2 4 8 16];           % cost on how fast the inputs change (bigger = smoother)
USE_PARALLEL   = true;
REFINE_NODES_PER_S = 24;                % then re-solve the good ones on this finer grid (0 = off)

EXPORT_MODE = 'B';               % 'A' or 'B', as in run_scenarios.m
RUN_SIM     = true;              % play the chosen result (and save the GIF) with sim_trajectory.m
NAME        = 's4_course_fmincon';

%% ======================= setup =======================
here = fileparts(mfilename('fullpath'));
addpath(here);
out_dir = fullfile(here, 'results');
sweep_dir = fullfile(out_dir, [NAME '_sweep']);
if ~isfolder(sweep_dir), mkdir(sweep_dir); end
if ~isfile(fullfile(here, 'crane_fjac_data.mat')), run(fullfile(here, 'gen_crane_fjac.m')); end
v_max = [72.6e-3; 30.0e-3; deg2rad(32.4)];       % for the export
P.name = NAME;  P.out_dir = out_dir;
S4 = struct('pins', P.pins, 'pin_radius', P.pin_radius, 'pin_height', P.pin_height, ...
            'start', P.start, 'route', {P.route}, 'turn_past', P.turn_past);

[mg, sg] = ndgrid(MARGINS, SMOOTH_WEIGHTS);
nv = numel(mg);
P.margin = 0;  P.smooth_weight = 0;  P.warm = [];
Pv = repmat(P, nv, 1);
tags = cell(nv, 1);
for k = 1:nv
    Pv(k).margin = mg(k);  Pv(k).smooth_weight = sg(k);
    tags{k} = sprintf('m%.0f s%.1f', 1000*mg(k), sg(k));
end

par = USE_PARALLEL && license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
fprintf('%s: %d passes, %d versions (margins %s mm x smooth weights %s)\n', NAME, size(P.route, 1), ...
        nv, mat2str(1000*MARGINS), mat2str(SMOOTH_WEIGHTS));

%% ======================= solve every version =======================
if par
    pool = gcp('nocreate');
    want = min(nv, feature('numcores'));
    if isempty(pool) || pool.NumWorkers < want
        delete(pool);  pool = parpool('Processes', want);
    end
    fprintf('Solving on %d cores at once. A progress line every 50 iterations per version:\n', pool.NumWorkers);
end
t_all = tic;
[trajs, infos] = solve_all(Pv, tags, par);
fprintf('All %d versions done in %.0f s.\n', nv, toc(t_all));

% Refine: re-solve every good version on a finer grid, starting from its answer. The coarse
% grid's swing error between nodes can eat most of the margin (the sim shows it).
if REFINE_NODES_PER_S > P.nodes_per_s
    ok = find(cellfun(@(I) ~isfield(I, 'error') && I.feasible && I.passes_ok, infos)).';
    Pr = Pv(ok);  tr = tags(ok);
    for j = 1:numel(ok)
        Pr(j).warm = trajs{ok(j)};  Pr(j).nodes_per_s = REFINE_NODES_PER_S;  tr{j} = [tags{ok(j)} ' fine'];
    end
    fprintf('\nRefining %d good versions at %d nodes/s:\n', numel(ok), REFINE_NODES_PER_S);
    t_all = tic;
    [tj2, in2] = solve_all(Pr, tr, par);
    fprintf('Refined in %.0f s.\n', toc(t_all));
    for j = 1:numel(ok)
        I = in2{j};
        if ~isfield(I, 'error') && I.feasible && I.passes_ok
            trajs{ok(j)} = tj2{j};  infos{ok(j)} = I;
        else
            infos{ok(j)}.feasible = false;          % only the refined answer counts
            fprintf('  %s: the refined solve failed; dropping this version\n', tr{j});
        end
    end
end

%% ======================= compare and pick the safest =======================
fprintf('\n  version     margin  smooth    t_f    clearance  swing   jerk  stalls  iters  exit  sides  time\n');
good = false(nv, 1);  M = nan(nv, 1);  TF = inf(nv, 1);
for k = 1:nv
    I = infos{k};
    if isfield(I, 'error')
        fprintf('  %-10s  failed: %s\n', I.tag, I.error);  continue;
    end
    good(k) = I.feasible && I.passes_ok;
    M(k) = I.margin;  TF(k) = I.tf;
    sides = 'ok';  if ~I.passes_ok, sides = 'WRONG'; end
    fprintf('  %-10s  %4.0f mm  %5.1f  %6.1f s  %6.0f mm  %4.1f°  %5.2f  %6d  %5d  %4d  %-5s  %4.0f s%s\n', I.tag, ...
            1000*I.margin, I.smooth_weight, I.tf, I.clear_mm, I.peak_swing_deg, I.jerk_rms, I.stalls, I.iterations, ...
            I.flag, sides, I.seconds, repmat('   (infeasible)', 1, ~I.feasible));
    traj = trajs{k};  info = I;
    save(fullfile(sweep_dir, [strrep(I.tag, ' ', '_') '.mat']), '-struct', 'traj');
    save(fullfile(sweep_dir, [strrep(I.tag, ' ', '_') '.mat']), 'info', '-append');
end
if ~any(good)
    error('No version solved feasibly with every pass on its route side. See the table above.');
end
cand = find(good);
cand = cand(M(cand) == max(M(cand)));
JR = cellfun(@(I) I.jerk_rms, infos(cand));
[~, b] = min(JR);  best = cand(b);
traj = trajs{best};  info = infos{best};
fprintf('\nChosen: %s (largest margin that works, then the smoothest): t_f %.1f s, clearance %.0f mm.\n', ...
        info.tag, info.tf, info.clear_mm);

%% ======================= save, export, play =======================
course_side_check(traj, S4);
save(fullfile(out_dir, [NAME '.mat']), '-struct', 'traj');
save(fullfile(here, 'trajectory.mat'), '-struct', 'traj');
export_xlsx(fullfile(out_dir, [NAME '.xlsx']), traj.t, traj.x, v_max, EXPORT_MODE);
if RUN_SIM, run(fullfile(here, 'sim_trajectory.m')); end

function [trajs, infos] = solve_all(Pv, tags, par)
% Every version, in parallel (one per core, progress through a DataQueue) or one by one.
nv = numel(Pv);  trajs = cell(nv, 1);  infos = cell(nv, 1);
if par
    q = parallel.pool.DataQueue;
    afterEach(q, @course_progress_print);
    parfor k = 1:nv
        [trajs{k}, infos{k}] = solve_one(Pv(k), q, tags{k});
    end
else
    for k = 1:nv
        [trajs{k}, infos{k}] = solve_one(Pv(k), [], tags{k});
    end
end
end

function [traj, info] = solve_one(P, q, tag)
% One version; a failure is reported in the table instead of stopping the sweep.
try
    [traj, info] = course_solve(P, q, tag);
catch err
    traj = [];  info = struct('tag', tag, 'error', err.message);
end
end
