function export_xlsx(file, t, x, v_max, mode)
N_ROWS = 1601;
DT     = 0.05;
HOIST_100PCT_B = 2.305 * 0.030;
if nargin < 5 || isempty(mode), mode = 'A'; end

t = t(:);
[t, iu] = unique(t);
P = x(1:3, iu).';
tf = t(end);

n_steps = ceil(tf / DT - 1e-9);
switch upper(mode)
    case 'A'
        n_out = n_steps + 1;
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
edges = min([t_out; t_out(end) + DT], tf);
v_out = diff(interp1(t, P, edges, 'linear')) / DT;

pct = 100 * v_out ./ v_max(:).';
if strcmpi(mode, 'B')
    pct(:, 2) = 100 * v_out(:, 2) / HOIST_100PCT_B;
end
n_clip = nnz(abs(pct) > 100);
carry = zeros(1, 3);
for k = 1:size(pct, 1)
    want = pct(k, :) + carry;
    pct(k, :) = max(min(want, 100), -100);
    carry = want - pct(k, :);
end
while any(abs(carry) > 1e-6) && strcmpi(mode, 'A')
    want = carry;
    pct(end+1, :) = max(min(want, 100), -100);
    carry = want - pct(end, :);
    t_out(end+1, 1) = t_out(end) + DT;
end
if strcmpi(mode, 'A') && any(pct(end, :) ~= 0)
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
        lead   = 0;
    case 'B'
        header = {'Crane Traj', 'Time step', 'Trjectory Tangential', 'Trajectory Radial', 'Trajectory Height'};
        data   = [(0:n_out-1).', round([trolley, slew, hoist], 4)];
        lead   = 1;
end

C = cell(numel(t_out) + 1, numel(header));
C(1, :) = header;
C(2:end, lead+1:end) = num2cell(data);

if isfile(file), delete(file); end
writecell(C, file);
fprintf('Saved %d speed rows (mode %s, dt = %.4f s, move t_f = %.2f s) to %s\n  peak |speed|: trolley %.0f%%, slew %.0f%%, hoist %.0f%%\n', ...
        numel(t_out), upper(mode), DT, tf, file, ...
        max(abs(trolley)), max(abs(slew)), max(abs(hoist)));
if n_clip > 0
    warning(['export_xlsx: %d values were over 100%% of max speed. They were clipped to 100%% and the ' ...
             'rest carried into the next steps, so the end pose is kept.'], n_clip);
end
end
