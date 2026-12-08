function export_xlsx(file, t, x, v_max, mode)
% Write the planned motion to an .xlsx for the crane GUI upload ("Continuous" mode).
%
% The GUI reads every column as a SPEED command, in % of that drive's max speed
% (confirmed on hardware: 100% = 72.6 mm/s trolley, 32.4 deg/s slew, 30 mm/s hoist).
% So the file holds the planned velocities, not the inputs (accelerations):
%   trolley = 100*dx/dx_max,  slew = 100*dth/dth_max,  hoist = 100*dl/dl_max
%
% Both modes use time steps of DT = 0.05 s starting at 0. Each row is the AVERAGE speed over
% [t, t + 0.05), i.e. (position at t+0.05 - position at t)/0.05. If the GUI holds each value
% for 0.05 s, the crane lands on exactly the planned pose at the end of every step.
% Values are clipped to +-100%; what is cut off is added to the next steps, so the final pose
% is unchanged. Rows after the move are 0.
%
% mode 'A' (default), time in column A:
%   time_s | trolley_pct | slew_pct | hoist_pct
%   Only as many rows as the move needs: ceil(t_f/0.05) steps, then one last row of 0.
% mode 'B', first column left blank under its header:
%   Crane Traj | Time step | Trjectory Tangential | Trajectory Radial | Trajectory Height
%   Hoist is % of 69.2 mm/s, the speed the B GUI really gives at 100% (measured), not 30 mm/s.
%   Column order matches the lab's working example (course_ei_main.xlsx, made from the A file
%   course_ei.xlsx with the values copied over unchanged): Tangential = TROLLEY,
%   Radial = SLEW, Height = hoist, despite the names. 'Time step' is the step NUMBER
%   0, 1, 2, ... (each step is 0.05 s), not seconds, and values are rounded to 4 decimals.
%   Exactly N_ROWS data rows (plus the header), because the GUI expects that many, so the
%   file covers 0 to 80 s and every row after the move is 0. A move longer than that is an error.
%
% t     : 1 x n (or n x 1) times (s)
% x     : 10 x n states; rows 1:3 = [trolley x (m); cable l (m); slew th (rad)]
% v_max : 3 x 1 max speeds, same order [dx_max; dl_max; dth_max] (m/s, m/s, rad/s)
% mode  : 'A' or 'B'
% The file is overwritten every time.
N_ROWS = 1601;                                      % mode B row count
DT     = 0.05;                                      % time step, both modes (s)
HOIST_100PCT_B = 2.305 * 0.030;                     % m/s the B-mode GUI's 100% hoist really is
if nargin < 5 || isempty(mode), mode = 'A'; end

t = t(:);
[t, iu] = unique(t);                                % bvp4c meshes can repeat a point
P = x(1:3, iu).';                                   % n x 3 positions, order [x l th]
tf = t(end);

n_steps = ceil(tf / DT - 1e-9);                     % steps needed to cover [0, t_f]
switch upper(mode)
    case 'A'
        n_out = n_steps + 1;                        % last row (at >= t_f) is the 0 row
    case 'B'
        n_out = N_ROWS;
        if n_steps > N_ROWS
            error('export_xlsx: the move takes %.2f s, but %d rows at %.2f s only cover %.2f s.', ...
                  tf, N_ROWS, DT, N_ROWS*DT);
        end
    otherwise
        error('export_xlsx: mode must be ''A'' or ''B''.');
end
t_out = (0:n_out-1).' * DT;
% Average speed over each step = change in position over the step / DT.
edges = min([t_out; t_out(end) + DT], tf);          % past t_f the position stays put
v_out = diff(interp1(t, P, edges, 'linear')) / DT;

pct = 100 * v_out ./ v_max(:).';
if strcmpi(mode, 'B')
    % Measured on the crane (2026-12-03 pin run, B file): this GUI drives the hoist 2.305x
    % faster than 'hoist % x 30 mm/s', i.e. its 100% hoist = 69.2 mm/s. Trolley (72.6 mm/s)
    % and slew (32.4 deg/s) matched. So B files write hoist as % of 69.2 mm/s.
    pct(:, 2) = 100 * v_out(:, 2) / HOIST_100PCT_B;
end
% Clip to +-100%, carrying whatever was cut off into the next steps, so the integrated file
% still lands on the planned positions (the move just runs a step or two late where it clipped).
n_clip = nnz(abs(pct) > 100);
carry = zeros(1, 3);
for k = 1:size(pct, 1)
    want = pct(k, :) + carry;
    pct(k, :) = max(min(want, 100), -100);
    carry = want - pct(k, :);
end
while any(abs(carry) > 1e-6) && strcmpi(mode, 'A')   % A: add rows until it is made up
    want = carry;
    pct(end+1, :) = max(min(want, 100), -100); %#ok<AGROW>
    carry = want - pct(end, :);
    t_out(end+1, 1) = t_out(end) + DT; %#ok<AGROW>
end
if strcmpi(mode, 'A') && any(pct(end, :) ~= 0)        % A always ends on a row of 0
    pct(end+1, :) = 0;  t_out(end+1, 1) = t_out(end) + DT;
end
n_out = numel(t_out);
if any(abs(carry) > 1e-6)
    error('export_xlsx: too much speed over 100%% to make up before the file ends.');
end
trolley = pct(:, 1);  hoist = pct(:, 2);  slew = pct(:, 3);

switch upper(mode)
    case 'A'
        header = {'time_s', 'trolley_pct', 'slew_pct', 'hoist_pct'};
        data   = [t_out, trolley, slew, hoist];
        lead   = 0;                                 % no blank first column
    case 'B'
        header = {'Crane Traj', 'Time step', 'Trjectory Tangential', 'Trajectory Radial', 'Trajectory Height'};
        data   = [(0:n_out-1).', round([trolley, slew, hoist], 4)];   % same order as A
        lead   = 1;                                 % blank column under 'Crane Traj'
end

C = cell(numel(t_out) + 1, numel(header));
C(1, :) = header;
C(2:end, lead+1:end) = num2cell(data);

if isfile(file), delete(file); end                  % so no stale rows from a longer old file survive
writecell(C, file);
fprintf('Saved %d speed rows (mode %s, dt = %.4f s, move t_f = %.2f s) to %s\n  peak |speed|: trolley %.0f%%, slew %.0f%%, hoist %.0f%%\n', ...
        numel(t_out), upper(mode), DT, tf, file, ...
        max(abs(trolley)), max(abs(slew)), max(abs(hoist)));
if n_clip > 0
    warning(['export_xlsx: %d values were over 100%% of max speed. They were clipped to 100%% and the ' ...
             'rest carried into the next steps, so the end pose is kept.'], n_clip);
end
end
