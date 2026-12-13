function [mu, dev] = path_gaussian(M, s, a, b, Lv)
% Gaussian distribution of B_a,...,B_b given everything else (also B_{a-1} and B_{b+1}) and
% WITHOUT the sign restrictions: mu is its mean and dev one draw of (path - mean).
% Lv: lower Cholesky factor of VB. One Kalman filter and smoother on the data and on simulated data (Durbin and Koopman, 2002)
n = M.n;  m = M.m;  k = M.k;  N = b-a+1;  c = s.c(a:b);
x = M.x(:,a:b)./c;  y = M.y(:,a:b)./c;  L = s.L(:,:,a:b);
if a==1, m0 = M.b0;  P = M.P0;  half = M.P0half;  else, m0 = s.B(:,a-1);  P = s.VB;  half = Lv; end
P1 = P;  m0 = [m0 zeros(k,1)];
Bsim = cumsum([half*randn(k,1), Lv*randn(k,N-1)], 2);
ysim = reshape(sum(reshape(Bsim,m,n,N).*reshape(x,m,1,N),1),n,N) + reshape(sum(L.*randn(1,n,N),2),n,N);
S = pagemtimes(L,'none',L,'transpose');

u = zeros(n,2,N);  K = zeros(k,n,N);  f = m0;
for t = 1:N
    PZ = reshape(sum(reshape(P,k,m,n).*reshape(x(:,t),1,m),2),k,n);
    F  = reshape(x(:,t)'*reshape(PZ,m,n*n),n,n) + S(:,:,t);
    v  = [y(:,t) ysim(:,t)] - reshape(x(:,t)'*reshape(f,m,2*n),n,2);
    Fi = inv((F+F')/2);  u(:,:,t) = Fi*v;  K(:,:,t) = PZ*Fi; %#ok<MINV>
    f  = f + PZ*u(:,:,t);
    P  = P - K(:,:,t)*PZ' + s.VB;  P = (P+P')/2;
end
r = zeros(k,2);
if b < M.T, r = P \ ([s.B(:,b+1), Bsim(:,N)+Lv*randn(k,1)] - f); end
R = zeros(k,2,N);
for t = N:-1:1
    R(:,:,t) = r;
    r = r + reshape(x(:,t).*reshape(u(:,:,t)-K(:,:,t)'*r,1,2*n),k,2);
end
smooth = cumsum(cat(3, m0+P1*r, reshape(s.VB*reshape(R(:,:,1:N-1),k,[]),k,2,N-1)), 3);
mu  = reshape(smooth(:,1,:),k,N);
dev = Bsim - reshape(smooth(:,2,:),k,N);
end