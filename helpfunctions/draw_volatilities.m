function s = draw_volatilities(M, s)
% Elliptical slice sampling of z_t (log variances and log-correlations), date by date: odd
% dates at once, then even dates. Prior given the neighbours x exact likelihood x restrictions
n = M.n;  T = M.T;  V = s.Vz;  e = residuals(M, s);
for first = 1:2
    t = first:2:T;  N = numel(t);
    prev = s.z(:,max(t-1,1));  next = s.z(:,min(t+1,T));
    prec0 = repmat(1./V,1,N);  prec1 = prec0;             % precision of the past and of the future
    if t(1)==1,   prec0(:,1) = M.z0prec;  prev(:,1) = M.z0; end
    if t(end)==T, prec1(:,end) = 0; end
    sd = 1./sqrt(prec0+prec1);  mu = (prec0.*prev + prec1.*next).*sd.^2;
    now = s.z(:,t) - mu;  E = sd.*randn(size(mu));
    level = loglik(s.Li(:,:,t), e(:,t)) + log(rand(1,N));
    theta = 2*pi*rand(1,N);  lo = theta-2*pi;  hi = theta;  i = 1:N;
    while ~isempty(i)
        ti = t(i);  z = mu(:,i) + now(:,i).*cos(theta(i)) + E(:,i).*sin(theta(i));
        [L, Li, d, ok] = covariance_factors(M, z, s.d(:,ti));
        ok = ok & loglik(Li, e(:,ti)) > level(i);  j = find(ok);
        ok(j) = all(restriction_gaps(M, s.G(:,:,ti(j)), L(:,:,j), s.Q(:,:,ti(j))) > s.cut(:,ti(j)), 1);
        ok = ok | hi(i)-lo(i) < 1e-10;
        u = ti(ok);  s.z(:,u) = z(:,ok);  s.L(:,:,u) = L(:,:,ok);  s.Li(:,:,u) = Li(:,:,ok);  s.d(:,u) = d(:,ok);
        i = i(~ok);  [theta, lo, hi] = shrink_bracket(theta, lo, hi, i);
    end
end
end

function l = loglik(Li, e)
[n,N] = size(e);  l = -sum(reshape(sum(Li.*reshape(e,1,n,N),2),n,N).^2,1)/2;
for i = 1:n, l = l + log(reshape(Li(i,i,:),1,N)); end
end