function [s, angle] = draw_coefficients(M, s, block)
% Elliptical slice sampling of the path of B in blocks of about `block` months with random
% limits. The ellipse of a block uses its exact Gaussian distribution given the data and the
% two months around it, so only the sign restrictions are left to check. Blocks 1,3,5,... do
% not depend on each other given blocks 2,4,6,...: they move at once, each with its own angle.
% If the signs do not restrict B: one exact draw of the whole path.
T = M.T;  half = chol(s.VB,'lower');
if M.R.H == 0 || all(isinf(s.cut),'all')
    [mu, dev] = path_gaussian(M, s, 1, T, half);  s.B = mu+dev;  s.G = restriction_rows(M, s.B);  angle = pi/2;  return
end
if block == 1, s = single_move_B(M, s);  angle = [];  return, end       % month by month
first = unique([1, randi(block):block:T]);  last = [first(2:end)-1, T];  K = numel(first);
id = repelem(1:K, last-first+1);  angle = zeros(1,K);       % block of each month
mu = zeros(M.k,T);  dev = mu;
for odd = [1 0]
    g = find(mod(1:K,2)==odd);
    for i = g, t = first(i):last(i);  [mu(:,t), dev(:,t)] = path_gaussian(M, s, first(i), last(i), half); end
    now = s.B - mu;
    angle(g) = 2*pi*rand(1,numel(g));  lo = angle-2*pi;  hi = angle;
    while ~isempty(g)
        t = find(ismember(id,g));  a = angle(id(t));
        B = mu(:,t) + cos(a).*now(:,t) + sin(a).*dev(:,t);  G = restriction_rows(M, B);
        bad = any(restriction_gaps(M, G, s.L(:,:,t), s.Q(:,:,t)) <= s.cut(:,t), 1);
        fail = ismember(g, id(t(bad))) & hi(g)-lo(g) > 1e-10;
        ok = ~ismember(id(t), id(t(bad)));
        s.B(:,t(ok)) = B(:,ok);  s.G(:,:,t(ok)) = G(:,:,ok);
        g = g(fail);  [angle, lo, hi] = shrink_bracket(angle, lo, hi, g);
    end
end
end