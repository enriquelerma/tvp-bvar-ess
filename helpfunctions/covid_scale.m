function c = covid_scale(M, theta)
% Lenza and Primiceri (2022): the standard deviation of all the shocks is multiplied by
% theta(1:3) in the first three months of the pandemic and then decays to 1 at rate theta(4)
c = ones(1,M.T);  t0 = M.covid_start;
c(t0:t0+2) = theta(1:3);
c(t0+3:end) = 1 + (theta(3)-1)*theta(4).^(1:M.T-t0-2);
end