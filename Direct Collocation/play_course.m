%% replay a solved obstacle course in the sim, with the pins, graphs and animation

clear; clc; close all;
%% Parameters
COURSE   = 's4_course_fmincon';
ANIMATE  = true;
SAVE_GIF = false;
HW_LOG   = '';

%% sim
here = fileparts(mfilename('fullpath'));
addpath(here);
traj = load(fullfile(here, 'results', [COURSE '.mat']));
if isfield(traj, 'info'), traj = rmfield(traj, 'info'); end
traj.scenario.out_dir = fullfile(here, 'results');
traj.scenario.name = COURSE;
traj.sim_opts = struct('animate', ANIMATE, 'save_gif', SAVE_GIF, 'hw_log', HW_LOG);
save(fullfile(here, 'trajectory.mat'), '-struct', 'traj');
run(fullfile(here, 'sim_trajectory.m'));

%% crane log vs plan
P = load(fullfile(fileparts(which('play_course')), 'trajectory.mat'));
if ~isempty(P.sim_opts.hw_log), plot_crane_log(P, P.sim_opts.hw_log); end

function plot_crane_log(P, file)
L = readtable(file, 'VariableNamingRule', 'preserve');
L = L(~isnan(L.('Position Trolley [mm]')), :);
cmd = abs(L.('Command Velo Trolley [mm/s]')) + abs(L.('Command Velo Slew [deg/s]')) + ...
      abs(L.('Command Velo Hoist [mm/s]'));
tL = L.('Time [s]') - L.('Time [s]')(find(cmd > 1e-6, 1));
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
