%% Hot-tune the crane maneuver in the lab
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'theory'), fullfile(here, 'engine'), fullfile(here, 'export'), fullfile(here, 'generated'));

%% 1. Maneuver
task.start  = [700 0 1000];
task.finish = [700 0 1000];

task.pin.radius_mm            = 30;
task.pin.radius_from_tower_mm = 900;
task.pin.slew_deg             = 0;
task.pin.top_depth_mm         = 750;

task.passes_behind = 1;
task.direction     = 'auto';

task.t_f = 8;

%% 2. Lab calibration
tune.L_offset_mm  = 0;
tune.clearance_mm = 20;
tune.limit_scale  = 1.0;
tune.axis_gain    = [1 1 1];

measured_period_s = [];

%% 3. Solve (skipped if sections 1-2 didn't change anything the optimizer sees)
sol_file = fullfile(here, 'results', 'solution.mat');
cfg  = build_problem(task, tune);
warm = [];
if isfile(sol_file), warm = load(sol_file); end
if same_problem(warm, cfg)
    S = warm;  fprintf('Problem unchanged: reusing the saved solution (t_f = %.2f s)\n', S.t_f);
else
    S = solve_maneuver(cfg, warm);
    if ~isfolder(fileparts(sol_file)), mkdir(fileparts(sol_file)); end
    save(sol_file, '-struct', 'S');
end
print_summary(S);

%% 4. Export the upload file and replay it through the model
out = fullfile(here, 'uploads', sprintf('trajectory_%s.xlsx', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
if ~isfolder(fileparts(out)), mkdir(fileparts(out)); end
cmd = export_continuous(S, out, tune);
save(strrep(out, '.xlsx', '.mat'), '-struct', 'S');
R = simulate_commands(S, cmd);
fprintf('\nUpload file: %s\n', out);
fprintf('  replay of the file: %.2f s, end error %+.1f mm / %+.2f deg / %+.1f mm, pin gap %.1f mm, cable gap %.1f mm\n', ...
        R.t_cmd, R.end_pose_err, R.d_pin_min_mm - 1000*S.cfg.r_p, R.d_cable_min_mm - 1000*S.cfg.r_p);
fprintf('  residual swing after the stop: %.2f mm peak   (peak command %.0f / %.0f / %.0f %%)\n', ...
        R.residual_peak_mm, cmd.peak_pct);

%% 5. Suggestion from a measured swing period
if ~isempty(measured_period_s)
    L_eff = S.cfg.g * (measured_period_s/(2*pi))^2;
    fprintf('\nMeasured period %.2f s -> pendulum length %.0f mm -> set tune.L_offset_mm = %.0f\n', ...
            measured_period_s, 1000*L_eff, 1000*L_eff - task.finish(3));
end

%% 6. Preview
plot_preview(S, R);

function same = same_problem(warm, cfg)
same = false;
if ~isstruct(warm) || ~isfield(warm, 'cfg') || ~isfield(warm.cfg, 'task'), return; end
strip = @(t) rmfield(t, intersect(fieldnames(t), {'axis_gain'}));
same = isequal(warm.cfg.task, cfg.task) && isequal(strip(warm.cfg.tune), strip(cfg.tune)) ...
       && all(isfield(warm.cfg, param_names()));
end

function print_summary(S)
M = S.M;  c = S.cfg;
fprintf('\n  t_f %.2f s | swept %.0f deg around the pin | reach past trolley limit %+.1f mm\n', ...
        S.t_f, M.sweep_deg, 1000*M.reach_over);
fprintf('  limits used: v = %3.0f %3.0f %3.0f %%   a = %3.0f %3.0f %3.0f %%  (trolley hoist slew)\n', 100*M.v_ratio, 100*M.u_ratio);
fprintf('  payload-pin gap %.1f mm (asked %.0f) | cable-pin gap %.1f mm | max swing %.1f / %.1f deg\n', ...
        1000*(M.d_pin_min - c.r_p), 1000*c.c_clr, 1000*(M.d_cable_min - c.r_p), M.swing_max_deg);
fprintf('  PMP check: H spread %.1e (should be ~0)   %s\n', M.H_spread, ...
        ternary(M.admissible, 'ADMISSIBLE', ['VIOLATES: ' strjoin(M.why, ', ')]));
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end
