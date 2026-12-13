function s = single_move_B(M, s)
% Elliptical slice sampling of B month by month: each month given the month before, the month
% after and its own data. Odd months do not depend on each other given the even ones: they
% move at once, each with its own angle, and then the even months. Same distribution as
% draw_coefficients with blocks of one month, but faster: no Kalman filter is needed
T = M.T;  iP = M.P0\eye(M.k);  iV = s.VB\eye(M.k);
V1 = (iP+iV)\eye(M.k);  V1 = (V1+V1')/2;                       % month 1 has its own prior
for first = 1:2
    t = first:2:T;  mid = t(t>1 & t<T);
    s = move(M, s, mid, s.VB/2, (s.B(:,mid-1)+s.B(:,mid+1))/2);
    if first == 1, s = move(M, s, 1, V1, V1*(iV*s.B(:,2) + iP*M.b0)); end
    if any(t==T),  s = move(M, s, T, s.VB, s.B(:,T-1)); end
end
end

function s = move(M, s, t, V, m0)
% Months t, with variance V and means m0 given their neighbours
N = numel(t);  if N == 0, return, end
n = M.n;  m = M.m;  k = M.k;  x = M.x(:,t)./s.c(t);  y = M.y(:,t)./s.c(t);  L = s.L(:,:,t);
PZ = permute(reshape(pagemtimes(reshape(V,k,m,n), x),k,N,n), [1 3 2]);
F  = permute(sum(reshape(PZ,m,n,n,N).*reshape(x,m,1,1,N),1), [2 3 4 1]) + pagemtimes(L,'none',L,'transpose');
K  = pagemrdivide(PZ, (F+pagetranspose(F))/2);                 % weight of the data
fit    = @(b) reshape(sum(reshape(b,m,n,N).*reshape(x,m,1,N),1),n,N);
update = @(e) reshape(pagemtimes(K,reshape(e,n,1,N)),k,N);
mu  = m0 + update(y - fit(m0));                                % mean given neighbours and data
dev = chol(V,'lower')*randn(k,N);
dev = dev - update(fit(dev) + reshape(pagemtimes(L,randn(n,1,N)),n,N));   % one draw around it

now = s.B(:,t) - mu;  a = 2*pi*rand(1,N);  lo = a-2*pi;  hi = a;  i = 1:N;
while ~isempty(i)
    B  = mu(:,i) + cos(a(i)).*now(:,i) + sin(a(i)).*dev(:,i);  G = restriction_rows(M, B);
    ok = all(restriction_gaps(M, G, L(:,:,i), s.Q(:,:,t(i))) > s.cut(:,t(i)), 1);
    s.B(:,t(i(ok))) = B(:,ok);  s.G(:,:,t(i(ok))) = G(:,:,ok);
    i = i(~ok & hi(i)-lo(i) > 1e-10);  [a, lo, hi] = shrink_bracket(a, lo, hi, i);
end
end
