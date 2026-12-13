function e = residuals(M, s)
% VAR residuals divided by the covid scale: e_t ~ N(0, Sigma_t)
e = (M.y - reshape(sum(reshape(s.B,M.m,M.n,M.T).*reshape(M.x,M.m,1,M.T),1),M.n,M.T)) ./ s.c;
end