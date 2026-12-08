function [wp, clamped, wp_full] = course_waypoints(S4, c)
pins = S4.pins;  np = size(pins, 1);
th0 = S4.start(3);  nr = size(S4.route, 1);
[home, home_side] = course_home_pin(S4);
P = [th0; S4.start(1)];
prev = 0;  th_prev = th0;  dir = 0;  arrived = false;
for k = 1:nr
    p = S4.route{k, 1};  side = S4.route{k, 2};
    if ~isnumeric(p) || p < 1 || p > np || p ~= round(p)
        error('S4.route row %d: the pin number must be 1 to %d.', k, np);
    end
    thp = pins(p, 1);  rp = pins(p, 2);
    del = asind(min(1, c / rp));
    switch side
        case 'outside', rs = rp + c;
        case 'inside',  rs = rp - c;
        otherwise, error('S4.route row %d: the side must be ''outside'' or ''inside''.', k);
    end
    if p == prev
        r_turn = (P(2, end) + rs)/2;
        if abs(P(2, end) - rs) < 1e-9, r_turn = (rs + rp)/2; end
        P(:, end+1) = [thp + dir*(del + S4.turn_past); r_turn];
        dir = -dir;
    else
        d_new = sign(thp - th_prev);
        if d_new == 0
            nxt = find([S4.route{k+1:end, 1}] ~= p, 1);
            if isempty(nxt), error('S4.route row %d: the start is on pin %d''s line; add another pin.', k, p); end
            d_new = sign(pins(S4.route{k + nxt, 1}, 1) - thp);
            P(:, end+1) = [thp - d_new*del; S4.start(1)];
        end
        if k > 1 && d_new ~= dir
            error(['S4.route row %d: the path would turn back across pin %d without a label. ' ...
                   'To reverse, list pin %d twice in a row.'], k, prev, prev);
        end
        dir = d_new;
        skipped = setdiff(find(pins(:, 1) > min(thp, th_prev) & pins(:, 1) < max(thp, th_prev)), [p prev]);
        if ~isempty(skipped)
            error('S4.route row %d: going to pin %d passes pin %d, which needs its own row.', k, p, skipped(1));
        end
    end
    if k == nr && p == home && strcmp(side, home_side)
        P(:, end+1) = [thp - dir*del; rs];
        if dir*(P(1, end) - P(1, end-1)) <= 0, P(:, end-1) = []; P(:, end) = [thp - dir*del; rs]; end
        arrived = true;
        break
    end
    entry = [thp - dir*del; rs];
    if p ~= prev && k > 1 && dir*(entry(1) - P(1, end)) <= 0
        P(:, end) = (P(:, end) + entry)/2;
    else
        P(:, end+1) = entry;
    end
    P(:, end+1:end+2) = [thp, thp + dir*del; rs, rs];
    prev = p;  th_prev = thp;
end
if arrived
elseif sign(th0 - th_prev) ~= dir
    error(['S4.route: after the last row the path would turn back across pin %d to reach the start. ' ...
           'List pin %d once more (turn around) or change the last side.'], prev, prev);
end
if ~arrived
    skipped = setdiff(find(pins(:, 1) > min(th0, th_prev) & pins(:, 1) < max(th0, th_prev)), [prev home]);
    if ~isempty(skipped)
        error('S4.route: going back to the start passes pin %d, which needs its own row.', skipped(1));
    end
    if home > 0
        error(['S4.route: the start is on pin %d''s line, so the route has to end with pin %d ''%s'' ' ...
               '(arriving back at the start).'], home, home, home_side);
    end
end
P(:, end+1) = [th0; S4.start(1)];
lo = 35;  hi = 345;
if any(P(1, :) < lo | P(1, :) > hi)
    error('S4: the guess turns around at %.0f deg slew, outside the crane''s %d-%d. Lower S4.turn_past.', ...
          P(1, find(P(1, :) < lo | P(1, :) > hi, 1)), lo, hi);
end
Q = P(:, 1);
for i = 1:size(P, 2) - 1
    n = max(1, ceil(abs(P(1, i+1) - P(1, i)) / 5));
    Q = [Q, P(:, i) + (P(:, i+1) - P(:, i)) .* ((1:n)/n)];
end
r_ok = min(max(Q(2, :), 0.53), 0.895);
clamped = any(abs(r_ok - Q(2, :)) > 1e-9);
wp = r_ok .* [cosd(Q(1, :)); sind(Q(1, :))];
wp = wp(:, 2:end-1);
wp_full = Q(2, 2:end-1) .* [cosd(Q(1, 2:end-1)); sind(Q(1, 2:end-1))];
end
