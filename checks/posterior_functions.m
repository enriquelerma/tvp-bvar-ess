function g = posterior_functions(M, C, shock)
% Series (draws x elements) whose convergence is checked. A and F are the structural
% equation of the chosen shock, as in the appendix: y_t'*A_t = x_t'*F_t + shock
N = size(C.B,3);  T = M.T;  n = M.n;  grid = 1:6:T;
A = zeros(N,n*T);  F = zeros(N,M.m*numel(grid));
for i = 1:N
    [~,Li] = covariance_factors(M, double(C.z(:,:,i)), zeros(n,T));
    a = pagemtimes(Li,'transpose',double(C.Q(:,shock,:,i)),'none');
    f = pagemtimes(reshape(double(C.B(:,grid,i)),M.m,n,[]), a(:,:,grid));
    A(i,:) = a(:);  F(i,:) = f(:);
end
R = impulse_responses(M, C, 1:24:T, M.R.H);
flat = @(x) double(reshape(x,[],N)');  t = 1:6:T;
free = squeeze(std(reshape(R,[],N),0,2)) > 1e-12;  R = reshape(R,[],N)';
g = struct('name',{'A, policy equation','F, policy equation','Impulse responses','Log variances', ...
    'Log-correlations','V, log variances','V, log-correlations','V, coefficients'}, ...
    'x',{A, F, R(:,free), flat(C.z(1:n,t,:)), flat(C.z(n+1:end,t,:)), log(C.Vz(1:n,:))', log(C.Vz(n+1:end,:))', double(C.VB)'});
if M.covid, g(end+1) = struct('name','Covid parameters','x',C.covid'); end
end