function G = crane_geometry(X, cfg)
p  = crane_params(cfg);
N  = size(X, 2);
x  = X(1, :);  th = X(3, :);

G.Qp = zeros(3, N);
for k = 1:N
    G.Qp(:, k) = payload_position(X(:, k), p);
end
G.P   = [x.*cos(th); x.*sin(th); zeros(1, N)];
G.Jib = [cfg.xmax*cos(th); cfg.xmax*sin(th); zeros(1, N)];

pin = [cfg.pin_x; cfg.pin_y];
G.r_rad = vecnorm(G.Qp(1:2, :));
G.d_pin = vecnorm(G.Qp(1:2, :) - pin);

G.d_cable = inf(1, N);
for k = 1:N
    if G.Qp(3, k) < cfg.z_top
        s_top = cfg.z_top / G.Qp(3, k);
        A = G.P(1:2, k) + s_top*(G.Qp(1:2, k) - G.P(1:2, k));
        G.d_cable(k) = seg_point_dist(A, G.Qp(1:2, k), pin);
    end
end
end

function d = seg_point_dist(A, B, C)
AB = B - A;
s  = max(0, min(1, dot(C - A, AB) / max(dot(AB, AB), eps)));
d  = norm(A + s*AB - C);
end
