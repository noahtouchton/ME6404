function course_progress_print(m)
% One progress line from course_solve.m (called directly, or by the DataQueue in parallel).
w = 20;  k = min(w, round(w * m.iter / m.max_it));
fprintf('  %-8s [%s%s] iter %4d   t_f %6.2f s   violation %8.1e   %4.0f s\n', m.tag, ...
        repmat('#', 1, k), repmat('.', 1, w - k), m.iter, m.tf, m.viol, m.sec);
if isfield(m, 'note') && ~isempty(m.note), fprintf('  %-8s %s\n', m.tag, m.note); end
end
