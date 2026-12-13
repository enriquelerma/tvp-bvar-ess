function D = historical_decomposition(M, C)
% Contribution of each shock to the data, in the units of the data:
% variables x months x (identified shocks, other shocks, baseline) x draws.
% The contribution of a shock follows the VAR with the coefficients of every month. The
% baseline holds the constant and the initial conditions. The parts add up to the data.
N = size(C.B,3);  T = M.T;  n = M.n;  K = M.R.s+2;  D = zeros(n,T,K,N,'single');
for i = 1:N
    B = reshape(double(C.B(:,:,i)),M.m,n,T);  Q = double(C.Q(:,:,:,i));
    [L,Li] = covariance_factors(M, double(C.z(:,:,i)), zeros(n,T));
    d = zeros(n,T,K);  past = zeros(n*M.p,K);  past(:,K) = M.x(2:end,1);
    for t = 1:T
        e  = M.y(:,t) - B(:,:,t)'*M.x(:,t);
        id = L(:,:,t)*(Q(:,:,t).*(Q(:,:,t)'*(Li(:,:,t)*e))');      % part due to each identified shock
        now = [id, e-sum(id,2), B(1,:,t)'] + B(2:end,:,t)'*past;
        past = [now; past(1:end-n,:)];  d(:,t,:) = now;
    end
    D(:,:,:,i) = d .* M.scale';
end
end