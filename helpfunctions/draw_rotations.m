function [X, Q] = draw_rotations(M, X, G, L, cut)
% Elliptical slice sampling of the rotations, independent across dates (pages).
% X ~ N(0,I) before the restrictions, which must exceed cut (0 = satisfied)
N = size(X,3);  X0 = X;  E = randn(size(X));  Q = X;  i = 1:N;
theta = 2*pi*rand(1,N);  lo = theta-2*pi;  hi = theta;
while ~isempty(i)
    a  = reshape(theta(i),1,1,[]);
    Xi = X0(:,:,i).*cos(a) + E(:,:,i).*sin(a);  Qi = rotation(M, Xi);
    ok = all(restriction_gaps(M, G(:,:,i), L(:,:,i), Qi) > cut(:,i), 1) | hi(i)-lo(i) < 1e-10;
    X(:,:,i(ok)) = Xi(:,:,ok);  Q(:,:,i(ok)) = Qi(:,:,ok);
    i = i(~ok);  [theta, lo, hi] = shrink_bracket(theta, lo, hi, i);
end
end