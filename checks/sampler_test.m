function z = sampler_test(N, steps, seed)
% Are the steps of the sampler drawing from the posterior of this model? On a small model (3
% variables, 2 shocks, zeros, signs on impact and later, covid scale): draw N independent sets
% of parameters from the prior by brute force and, from each, alternate `steps` times new data
% given the parameters and one iteration of the sampler. If the code is right the
% distribution of the parameters does not change (Geweke, 2004). Reports the z statistics of
% the changes of 86 functions of the parameters: they should look like N(0,1).
if nargin < 1, N = 4000; end
if nargin < 2, steps = 10; end
if nargin < 3, seed = 1; end
rng(seed);  n = 3;  T = 4;
variables = table(["a";"b";"c"], ["dlog";"level";"level"], [0;0.5;0.5], 'VariableNames',{'name','transform','persistence'});
R = cell2table({"u" "a" 0 0; "u" "b" 1 2; "v" "c" 1 [0 1]}, 'VariableNames',{'shock','variable','sign','months'});
model.lags = 1;  model.covid.on = true;  model.covid.start = datetime(2017,2,1);
model.prior = struct('tightness',0.3,'cross',0.5,'constant',0.3,'T0',10,'k_B',0.3,'k_z',0.3);
dates = datetime(2017,1,1) + calmonths(0:40)';
M = build_model(filter(1,[1 -0.3],randn(41,n)), dates, variables, R, model);
M.T = T;  M.x = M.x(:,1:T);  M.y = M.y(:,1:T);  M.nuz = 12;  M.Sz = M.Sz*6;   % finite moments, easier to compare

o = struct('block',2,'rotations',1);  change = [];  i = 0;
while i < N
    s = prior_draw(M);  s.cut = zeros(M.R.nr,T);
    if any(restriction_gaps(M,s.G,s.L,s.Q)<=0,'all'), continue, end
    i = i+1;  f0 = functions_of(M, s);  f = 0;
    for j = 1:steps
        [M, s] = simulate_data(M, s);  s = gibbs_sweep(M, s, o);  f = f + functions_of(M, s)/steps;
    end
    change(i,:) = f - f0; %#ok<AGROW>
end
z = mean(change) ./ (std(change)/sqrt(N));
fprintf('Sampler test: %d functions, rms z %.2f (about 1 if correct), max |z| %.2f, %.0f%% beyond 1.96 (about 5%%)\n', ...
    numel(z), rms(z), max(abs(z)), 100*mean(abs(z)>1.96));
end
function s = prior_draw(M)
T = M.T;  n = M.n;
s.VB = iwishrnd(M.V0B, M.nuB);  s.Vz = 1./gamrnd(M.nuz/2, 2./M.Sz);
s.B = cumsum([M.b0+M.P0half*randn(M.k,1), chol(s.VB,'lower')*randn(M.k,T-1)],2);
s.z = cumsum([M.z0+randn(n+M.ng,1)./sqrt(M.z0prec), sqrt(s.Vz).*randn(n+M.ng,T-1)],2);
[s.L, s.Li, s.d] = covariance_factors(M, s.z, zeros(n,T));
s.X = randn(n,M.R.s,T).*M.R.mask;  s.Q = rotation(M,s.X);  s.G = restriction_rows(M,s.B);
s.covid = [1./rand(1,3), betarnd(3,1.5)];  s.c = covid_scale(M,s.covid);
end

function [M, s] = simulate_data(M, s)
% New data given the parameters; the first lags stay fixed
for t = 1:M.T
    if t>1, M.x(2:end,t) = M.y(:,t-1); end
    M.y(:,t) = reshape(s.B(:,t),M.m,M.n)'*M.x(:,t) + s.c(t)*s.L(:,:,t)*randn(M.n,1);
end
end

function f = functions_of(M, s)
I = pagemtimes(s.L,s.Q);  t = [1 M.T];
f = [reshape(s.B(:,t),[],1); reshape(s.z(:,t),[],1); reshape(s.z(:,t).^2,[],1); log(s.Vz); log(diag(s.VB)); ...
     1./s.covid'; reshape(I([2 3],:,t),[],1); reshape(s.Q([2 3],:,t).^2,[],1)];
end