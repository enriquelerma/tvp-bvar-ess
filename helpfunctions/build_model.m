function M = build_model(y, dates, variables, R, opt)
% Data matrices, priors and restrictions of the TVP-BVAR.
%   y (T x n) transformed data | variables: table with name, transform, persistence
%   R: table of restrictions.m | opt: lags, prior and covid settings (see main.m)
%
%   y_t = B_t'x_t + c_t*e_t,  e_t ~ N(0,Sigma_t),  random walks for vec(B_t) and for
%   z_t = [log variances; log-correlations of Archakov and Hansen (2021)]
[T, n] = size(y);  p = opt.lags;
M.names = string(variables.name)';  M.n = n;  M.p = p;  M.m = 1+n*p;  M.k = n*M.m;  M.ng = n*(n-1)/2;
M.cumulate = variables.transform' == "dlog";
M.T = T-p;  M.dates = dates(p+1:end);  M.low = find(tril(true(n),-1));
t = p+1:T;
X = ones(M.T, 1);
for l = 1:p, X = [X y(t-l,:)]; end %#ok<AGROW>

% Units: every variable is divided by the standard deviation of its AR(p) residuals, 2020 excluded
keep = year(M.dates) ~= 2020;
M.scale = zeros(1,n);
for i = 1:n
    Xi = X(keep, [1, 1+i:n:M.m]);  yi = y(t(keep),i);
    M.scale(i) = std(yi - Xi*(Xi\yi));
end
X(:,2:end) = X(:,2:end) ./ repmat(M.scale,1,p);
Y = y(t,:) ./ M.scale;
M.x = X';  M.y = Y';

% Minnesota prior for B_1; the same variances set the size of the random-walk steps
b = zeros(M.m,n);  v = zeros(M.m,n);  v(1,:) = opt.prior.constant^2;
b(sub2ind(size(b), 1+(1:n), 1:n)) = variables.persistence;
for l = 1:p
    v(1+(l-1)*n+(1:n),:) = (opt.prior.tightness/l)^2 * (opt.prior.cross^2 + (1-opt.prior.cross^2)*eye(n));
end
M.b0 = b(:);  M.P0 = diag(v(:));  M.P0half = diag(sqrt(v(:)));
M.nuB = M.k+50;  M.V0B = opt.prior.k_B^2 * M.nuB * M.P0;

% Prior for z_1: residual covariance of a constant VAR (posterior mode), 2020 excluded.
% Large-sample variances of log variances and log-correlations: 2/T0 and 1/T0
Xk = X(keep,:);  Yk = Y(keep,:);  E = zeros(nnz(keep),n);
for i = 1:n, E(:,i) = Yk(:,i) - Xk*((Xk'*Xk + diag(1./v(:,i))) \ (Xk'*Yk(:,i) + b(:,i)./v(:,i))); end
S = cov(E);  C = logm(corrcov(S));
vz = [2*ones(n,1); ones(M.ng,1)] / opt.prior.T0;
M.z0 = [log(diag(S)); C(M.low)];  M.z0prec = 1./(4*vz);
M.nuz = 2;  M.Sz = opt.prior.k_z^2 * M.nuz * vz;

M.covid = opt.covid.on;
M.covid_start = find(M.dates >= opt.covid.start, 1);
M.R = compile_restrictions(R, M.names, n);
end