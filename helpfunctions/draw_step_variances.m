function s = draw_step_variances(M, s)
% Variances of the random walks, conjugate: inverse Wishart for B, inverse gamma for z
e = diff(s.B,1,2);  V = e*e' + M.V0B;
s.VB = iwishrnd((V+V')/2, M.T-1+M.nuB);
s.Vz = 1./gamrnd((M.T-1+M.nuz)/2, 2./(M.Sz + sum(diff(s.z,1,2).^2,2)));
end