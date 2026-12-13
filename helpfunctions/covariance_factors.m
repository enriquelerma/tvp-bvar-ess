function [L, Li, d, ok] = covariance_factors(M, z, d)
% Sigma = D*C*D for each column of z = [log variances; log-correlations]. Returns its lower
% Cholesky factor L, Li = inv(L) and ok (condition number of C below 10,000, as in the paper).
% C = expm(A), A has the log-correlations off the diagonal, and its diagonal d solves
% diag(C) = 1 (Archakov and Hansen, 2021, here by Newton). d is also the starting value. Only the
% dates that have not converged are iterated: it is slow with correlations close to one.
n = M.n;  N = size(z,2);
A = zeros(n*n,N);  A(M.low,:) = z(n+1:end,:);
A = reshape(A,n,n,N);  A = reshape(A + permute(A,[2 1 3]), n*n, N);
V = zeros(n,n,N);  e = zeros(1,n,N);  i = 1:N;
for it = 1:100
    A(1:n+1:end,i) = d(:,i);
    [U, l] = pageeig(reshape(A(:,i),n,n,[]), 'vector');  g = exp(l);
    c = sum(U.^2.*permute(g,[2 1 3]),2);  V(:,:,i) = U;  e(:,:,i) = permute(g,[2 1 3]);      % c = diag(C)
    more = reshape(sum(log(c).^2,1),1,[]) >= 1e-16;  i = i(more);  if isempty(i), break, end
    U = U(:,:,more);  l = l(:,:,more);  g = g(:,:,more);  c = c(:,:,more);  K = numel(i);
    gap = l - permute(l,[2 1 3]);  ratio = (g - permute(g,[2 1 3]))./gap;
    near = abs(gap) < 1e-6;  g2 = repmat(g,1,n,1);  ratio(near) = g2(near);
    W = reshape(reshape(U,n,n,1,K).*reshape(U,n,1,n,K), n,n*n,K);       % Newton: derivative of c
    J = pagemtimes(W.*reshape(ratio,1,n*n,K),'none',W,'transpose');
    d(:,i) = d(:,i) - max(min(reshape(pagemldivide(J, c.*log(c)),n,K),2),-2);
end
D = reshape(exp(z(1:n,:)/2),n,1,N);
S = pagemtimes(V.*e,'none',V,'transpose') .* D .* permute(D,[2 1 3]);

L = zeros(n,n,N);  Li = L;
for j = 1:n
    v = S(j:n,j,:) - sum(L(j:n,1:j-1,:).*L(j,1:j-1,:),2);
    L(j:n,j,:) = v ./ sqrt(max(v(1,1,:),0));
    Li(j,j,:) = 1./L(j,j,:);
    for k = 1:j-1, Li(j,k,:) = -sum(L(j,k:j-1,:).*permute(Li(k:j-1,k,:),[2 1 3]),2).*Li(j,j,:); end
end
ok = reshape(max(e,[],2) < 1e4*min(e,[],2),1,N) & all(isfinite(reshape(Li,n*n,N)),1);
ok(i) = false;
end