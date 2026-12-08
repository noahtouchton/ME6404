function p = crane_params(cfg)
n = param_names();
p = zeros(numel(n), 1);
for k = 1:numel(n)
    p(k) = cfg.(n{k});
end
end
