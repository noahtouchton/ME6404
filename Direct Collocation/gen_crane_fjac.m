%% writes crane_fjac_terms.m: the dynamics and their exact Jacobian, vectorized

here = fileparts(mfilename('fullpath'));
x = sym('x', [10 1], 'real');
u = sym('u', [3 1], 'real');
[A, B] = crane_AB(x, 9.81);
f = A + B*u;
J = jacobian(f, [x; u]);
E = [f; J(:)];
is_const = arrayfun(@(e) isempty(symvar(e)), E);
const_val = zeros(numel(E), 1);
const_val(is_const) = double(E(is_const));
idx = find(~is_const);
vars = num2cell([x; u]);
matlabFunction(E(idx), 'File', fullfile(here, 'crane_fjac_terms.m'), 'Vars', vars, 'Optimize', true);
save(fullfile(here, 'crane_fjac_data.mat'), 'idx', 'const_val');
fprintf('Wrote crane_fjac_terms.m (%d non-constant terms of %d) and crane_fjac_data.mat\n', numel(idx), numel(E));
