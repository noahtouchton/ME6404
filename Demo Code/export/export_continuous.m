function cmd = export_continuous(S, file, tune)
dt = 0.05;
t  = (0:dt:ceil(S.t_f/dt - 1e-9)*dt).';
Z  = crane_eval(S, t.');
q  = Z(1:3, :).';

v   = [diff(q) ./ dt; 0 0 0];
hw  = S.cfg.hw;
vmax = [hw.dxmax, hw.dthmax, hw.dlmax];
pct = 100 * v(:, [1 3 2]) ./ vmax ./ tune.axis_gain;

over = max(abs(pct), [], 1);
if any(over > 100)
    warning('Commands exceed 100 %% (trolley %.1f, slew %.1f, hoist %.1f): clipped. Lower limit_scale.', over);
    pct = max(min(pct, 100), -100);
end

T = array2table([t, round(pct, 4)], 'VariableNames', {'time_s', 'trolley_pct', 'slew_pct', 'hoist_pct'});
if isfile(file), delete(file); end
writetable(T, file, 'Sheet', 1);

cmd.file = file;  cmd.t = t;  cmd.pct = pct;
cmd.v = pct/100 .* vmax .* tune.axis_gain;
cmd.peak_pct = over;
end
