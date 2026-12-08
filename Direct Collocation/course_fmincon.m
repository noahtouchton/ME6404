%% the obstacle course (Scenario 4) solved by direct collocation with fmincon

clc; clear; close all;

%% Parameters
P.pins = [241 0.800;
          177 0.830;
          119 0.758];
P.pin_radius = 0.0254;
P.pin_height = 0.89;
P.start = [0.550 1.350 241];
P.route = { 1 'outside'
            2 'inside'
            3 'outside'
            3 'inside'
            2 'outside'
            1 'inside' };
P.payload_radius  = 0.1651;
P.speed_weight    = 3.0;
P.nodes_per_s     = 12;
P.swing_weight    = 1.0;
P.max_swing_deg   = 25;
P.guess_clearance = 0.05;
P.guess_pace      = 0.8;
P.ramp_s          = 3;
P.turn_past       = 10;
P.max_iter        = 5000;
P.time_limit_s    = 1500;
P.stall_iters     = 400;

MARGINS        = [0.050 0.065 0.080 0.095];
SMOOTH_WEIGHTS = [2 4 8 16];
USE_PARALLEL   = true;
REFINE_NODES_PER_S = 24;

EXPORT_MODE = 'B';
RUN_SIM     = true;
NAME        = 's4_course_fmincon';

%% setup
here = fileparts(mfilename('fullpath'));
addpath(here);
out_dir = fullfile(here, 'results');
sweep_dir = fullfile(out_dir, [NAME '_sweep']);
if ~isfolder(sweep_dir), mkdir(sweep_dir); end
if ~isfile(fullfile(here, 'crane_fjac_data.mat')), run(fullfile(here, 'gen_crane_fjac.m')); end
v_max = [72.6e-3; 30.0e-3; deg2rad(32.4)];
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

%% solve every version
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
            infos{ok(j)}.feasible = false;
            fprintf('  %s: the refined solve failed; dropping this version\n', tr{j});
        end
    end
end

%% Select feasible trajectory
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

%% save, export, play
course_side_check(traj, S4);
save(fullfile(out_dir, [NAME '.mat']), '-struct', 'traj');
save(fullfile(here, 'trajectory.mat'), '-struct', 'traj');
export_xlsx(fullfile(out_dir, [NAME '.xlsx']), traj.t, traj.x, v_max, EXPORT_MODE);
if RUN_SIM, run(fullfile(here, 'sim_trajectory.m')); end

function [trajs, infos] = solve_all(Pv, tags, par)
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
try
    [traj, info] = course_solve(P, q, tag);
catch err
    traj = [];  info = struct('tag', tag, 'error', err.message);
end
end
