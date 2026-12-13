function Psi = response_matrices(M, B, H)
% Psi(:,v,t,h+1)' * (impact vector) = response of variable v after h months, with the
% coefficients of date t (columns of B). Responses of variables in growth rates are cumulated.
n = M.n;  N = size(B,2);  lags = reshape(B,M.m,n,N);  lags = lags(2:end,:,:);
Psi = zeros(n,n,N,H+1);  last = zeros(n,n*M.p,N);                  % last: the p previous months
last(:,1:n,:) = repmat(eye(n),1,1,N);  Psi(:,:,:,1) = last(:,1:n,:);
for h = 1:H
    now = pagemtimes(last, lags);  Psi(:,:,:,h+1) = now;
    last(:,n+1:end,:) = last(:,1:end-n,:);  last(:,1:n,:) = now;
end
Psi(:,M.cumulate,:,:) = cumsum(Psi(:,M.cumulate,:,:),4);
end