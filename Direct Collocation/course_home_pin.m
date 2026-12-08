function [home, side] = course_home_pin(S4)
% The pin whose mast line the start sits on (0 if none), and which side of it the start is.
home = find(abs(S4.pins(:, 1) - S4.start(3)) < 0.5, 1);
side = '';
if isempty(home), home = 0; return; end
if S4.start(1) < S4.pins(home, 2), side = 'inside'; else, side = 'outside'; end
end
