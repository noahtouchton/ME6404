%% play_course.m - replay a solved obstacle course in the sim, with the pins, graphs and animation
%
% Loads a saved course (default: results/s4_course_fmincon.mat, the run that worked on the
% crane), runs it through the nonlinear sim (sim_trajectory.m): plan vs sim, limits, clearance
% to every pin, swing graphs, top view and the 3D animation with the pins. Optionally overlays
% a crane log (the GUI's output .xlsx) on the plan, axis by axis.

clear; clc; close all;
%% ======================= knobs =======================
COURSE   = 's4_course_fmincon';   % results/<COURSE>.mat
ANIMATE  = true;                  % 3D animation with the pins
SAVE_GIF = false;                 % rewrite results/<COURSE>.gif (takes a couple of minutes)
HW_LOG   = '';                    % crane output .xlsx to compare with, e.g.
                                  % '/Volumes/Public/Tower Crane/Course/2026-12-03_14-49-36_445276.xlsx'

%% ======================= sim =======================
here = fileparts(mfilename('fullpath'));
addpath(here);
traj = load(fullfile(here, 'results', [COURSE '.mat']));
if isfield(traj, 'info'), traj = rmfield(traj, 'info'); end
traj.scenario.out_dir = fullfile(here, 'results');     % GIF (if on) goes next to the .mat
traj.scenario.name = COURSE;
traj.sim_opts = struct('animate', ANIMATE, 'save_gif', SAVE_GIF, 'hw_log', HW_LOG);
save(fullfile(here, 'trajectory.mat'), '-struct', 'traj');
run(fullfile(here, 'sim_trajectory.m'));               % note: this clears the workspace

%% ======================= crane log vs plan =======================
P = load(fullfile(fileparts(which('play_course')), 'trajectory.mat'));
if ~isempty(P.sim_opts.hw_log), plot_crane_log(P, P.sim_opts.hw_log); end

function plot_crane_log(P, file)
% The crane's measured positions and swing (the GUI's output .xlsx) on top of the plan.
L = readtable(file, 'VariableNamingRule', 'preserve');
L = L(~isnan(L.('Position Trolley [mm]')), :);
cmd = abs(L.('Command Velo Trolley [mm/s]')) + abs(L.('Command Velo Slew [deg/s]')) + ...
      abs(L.('Command Velo Hoist [mm/s]'));
tL = L.('Time [s]') - L.('Time [s]')(find(cmd > 1e-6, 1));   % t = 0 at the first command
% {log column, plan row, plan -> log units, label}
sig = {'Position Trolley [mm]',   1, 1000,   'trolley (mm)'
       'Position Slew [deg]',     3, 180/pi, 'slew (deg)'
       'Position Hoist [mm]',     2, 1000,   'cable length (mm)'
       'Radial Swing [rad]',      4, 180/pi, 'radial swing (deg)'
       'Tangential Swing [rad]',  5, 180/pi, 'tangential swing (deg)'};
figure('Name', 'Crane log vs plan', 'Color', 'w', 'Position', [80 60 1000 900]);
for k = 1:size(sig, 1)
    subplot(size(sig, 1), 1, k);  hold on;  grid on;
    y = L.(sig{k, 1});  if k >= 4, y = rad2deg(y); end
    plot(P.t, sig{k, 3} * P.x(sig{k, 2}, :), 'b-', 'LineWidth', 1.3);
    plot(tL, y, 'r-');
    ylabel(sig{k, 4});  xlim([0, max(tL(end), P.tf)]);
    if k == 1, legend('plan', 'crane', 'Location', 'best');  title(['Crane log vs plan: ' P.scenario.name], 'Interpreter', 'none'); end
end
xlabel('time (s)');
h = L.('Position Hoist [mm]');  x = L.('Position Trolley [mm]');  s = L.('Position Slew [deg]');
fprintf('\nCrane log, end minus start: trolley %+.1f mm, slew %+.2f deg, cable %+.1f mm (plan: 0)\n', ...
        x(end) - x(1), s(end) - s(1), h(end) - h(1));
end
