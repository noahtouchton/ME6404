function [F, Jx, Ju] = crane_fjac(X, U)
persistent idx const_val
if isempty(idx)
    D = load(fullfile(fileparts(mfilename('fullpath')), 'crane_fjac_data.mat'));
    idx = D.idx;  const_val = D.const_val;
end
n = size(X, 2);
V = repmat(const_val, 1, n);
args = num2cell([X; U], 2);
V(idx, :) = crane_fjac_terms(args{:});
F  = V(1:10, :);
J  = reshape(V(11:end, :), 10, 13, n);
Jx = J(:, 1:10, :);
Ju = J(:, 11:13, :);
end
