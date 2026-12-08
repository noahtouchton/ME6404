function export_xlsx(file, t, x, v_max, mode)
N_ROWS = 1601;
DT     = 0.05;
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
n_clip = nnz(abs(pct) > 100);
pct = max(min(pct, 100), -100);
trolley = pct(:, 1);  hoist = pct(:, 2);  slew = pct(:, 3);

switch upper(mode)
    case 'A'
        header = {'time_s', 'trolley_pct', 'slew_pct', 'hoist_pct'};
        data   = [t_out, trolley, slew, hoist];
        lead   = 0;
    case 'B'
        header = {'Crane Traj', 'Time step', 'Trjectory Tangential', 'Trajectory Radial', 'Trajectory Height'};
        data   = [t_out, slew, trolley, hoist];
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
    warning('export_xlsx: %d values were over 100%% of max speed and were clipped to 100%%.', n_clip);
end
end
