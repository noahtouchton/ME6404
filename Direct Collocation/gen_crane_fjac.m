%% gen_crane_fjac.m - writes crane_fjac_terms.m: the dynamics and their exact Jacobian, vectorized
%
% course_fmincon.m needs, at every collocation node, x_dot = f(x, u) and the derivatives
% df/dx (10x10) and df/du (10x3). Calling dynamics.m once per node and finite-differencing it
% is ~14 calls per node per evaluation. This builds f and its Jacobian symbolically from
% crane_AB.m (so it always matches the model) and writes one function that evaluates all
% nodes at once with element-wise math. crane_fjac.m wraps it.
%
% Run again only if the model (eom.m -> crane_AB.m) changes. Takes ~1 min.

here = fileparts(mfilename('fullpath'));
x = sym('x', [10 1], 'real');
u = sym('u', [3 1], 'real');
[A, B] = crane_AB(x, 9.81);
f = A + B*u;
J = jacobian(f, [x; u]);                          % 10 x 13
E = [f; J(:)];                                    % 140 entries: f, then J column by column
is_const = arrayfun(@(e) isempty(symvar(e)), E);
const_val = zeros(numel(E), 1);
const_val(is_const) = double(E(is_const));
idx = find(~is_const);
vars = num2cell([x; u]);
matlabFunction(E(idx), 'File', fullfile(here, 'crane_fjac_terms.m'), 'Vars', vars, 'Optimize', true);
save(fullfile(here, 'crane_fjac_data.mat'), 'idx', 'const_val');
fprintf('Wrote crane_fjac_terms.m (%d non-constant terms of %d) and crane_fjac_data.mat\n', numel(idx), numel(E));
