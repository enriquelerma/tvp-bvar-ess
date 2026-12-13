function G = restriction_rows(M, B)
% G(:,r,t)'*(impact vector of the shock of restriction r) must be positive at date t
Psi = response_matrices(M, B, M.R.H);
G = zeros(M.n, M.R.nr, size(B,2));
for r = 1:M.R.nr
    v = M.R.var(r);  w = M.R.minus(r);  h = M.R.month(r)+1;  g = Psi(:,v,:,h);
    if w, g = g - Psi(:,w,:,h)*(M.scale(w)/M.scale(v)); end         % difference in the units of the data
    G(:,r,:) = M.R.sign(r)*g;
end
end