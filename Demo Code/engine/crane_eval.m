function Z = crane_eval(S, t)
Z = deval(S.sol, min(max(t / S.t_f, 0), 1));
end
