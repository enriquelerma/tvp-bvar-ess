function [theta, lo, hi] = shrink_bracket(theta, lo, hi, i)
% Elliptical slice sampling: the angles i failed; shrink their brackets towards 0 (the
% current value) and draw new ones
neg = theta(i) < 0;
lo(i(neg)) = theta(i(neg));  hi(i(~neg)) = theta(i(~neg));
theta(i) = lo(i) + (hi(i)-lo(i)).*rand(1,numel(i));
end