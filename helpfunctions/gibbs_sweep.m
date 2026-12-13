function s = gibbs_sweep(M, s, o)
% One iteration. Elliptical slice sampling for the three blocks of the VAR:
%   1. coefficients B: blocks of about o.block months
%   2. rotations Q: date by date, o.rotations times
%   3. volatilities and correlations (Sigma): date by date
% and conjugate or slice steps for the variances of the random walks and the covid scale
s = draw_coefficients(M, s, o.block);
for i = 1:o.rotations, [s.X, s.Q] = draw_rotations(M, s.X, s.G, s.L, s.cut); end
s = draw_volatilities(M, s);
s = draw_step_variances(M, s);
if M.covid, s = draw_covid_scale(M, s); end
end