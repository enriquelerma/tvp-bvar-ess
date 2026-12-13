function [s, info] = initialize_chain(M)
% Starting point that satisfies every restriction, from the data alone and different for
% each random seed. TVP version of the SMC initialisation of the large SVAR literature:
%   1. iterations WITHOUT sign restrictions from a dispersed first point
%   2. given them, one SMC per date over the rotations, with cutoffs that tighten to zero
%   3. if some date has no valid rotation, iterations with the restrictions relaxed to what
%      has been reached, and back to 2
free = 300;  particles = 100;  mutations = 3;  share = 0.2;  stages = 15;  rounds = 100;
T = M.T;  nr = M.R.nr;  tic
s.VB = M.V0B/M.nuB;  s.Vz = 25*M.Sz/M.nuz;   % start with more movement
s.B  = repmat(M.b0 + M.P0half*randn(M.k,1)/2, 1, T);
s.z  = repmat(M.z0 + randn(size(M.z0))./sqrt(M.z0prec), 1, T);
[s.L, s.Li, s.d] = covariance_factors(M, s.z, zeros(M.n,T));
s.X  = randn(M.n,M.R.s,T);  s.Q = rotation(M, s.X);  s.G = restriction_rows(M, s.B);
s.covid = [3 3 2 0.8];  s.c = ones(1,T);
if M.covid, s.c = covid_scale(M, s.covid); end
s.cut = -inf(nr,T);
for i = 1:free, s = gibbs_sweep(M, s, struct('block',T,'rotations',1)); end    % no signs yet: B in one block

date = repmat(1:T,1,particles);
for round = 1:rounds
    G = s.G(:,:,date);  L = s.L(:,:,date);
    X = randn(M.n,M.R.s,T*particles);  X(:,:,1:T) = s.X;    % the current one is also a particle
    v = restriction_gaps(M, G, L, rotation(M,X));
    for stage = 1:stages
        if all(any(reshape(all(v>0,1),T,particles),2)), break, end
        cut = cutoffs(reshape(v,nr,T,particles), share);
        ok  = reshape(all(v > cut(:,date),1),T,particles);  pick = zeros(T,particles);
        for t = 1:T, j = find(ok(t,:));  pick(t,:) = j(randi(numel(j),1,particles)); end
        X = X(:,:,(pick(:)'-1)*T + date);
        for i = 1:mutations, X = draw_rotations(M, X, G, L, cut(:,date)); end
        v = restriction_gaps(M, G, L, rotation(M,X));
    end
    loss = reshape(1e6*sum(v<=0,1) + min(sum(max(-v,0),1),1e5),T,particles);   % best particle
    [~,j] = min(loss,[],2);  j = (j'-1)*T + (1:T);
    s.X = X(:,:,j);  s.Q = rotation(M,s.X);  v = v(:,j);
    if all(v>0,'all'), break, end
    s.cut = relaxed(v);
    for i = 1:20
        s = gibbs_sweep(M, s, struct('block',6,'rotations',1));
        s.cut = max(s.cut, relaxed(restriction_gaps(M,s.G,s.L,s.Q)));
    end
end
s.cut = zeros(nr,T);
info = struct('valid',all(restriction_gaps(M,s.G,s.L,s.Q)>0,'all'), 'rounds',round, 'seconds',toc);
end

function c = relaxed(v), c = min(v,0);  c = c - 1e-9*(1+abs(c)); end

function cut = cutoffs(v, share)
% For each date, the tightest common quantile of v that keeps a share of the particles
[nr,T,N] = size(v);  sorted = sort(v,3);  cut = -inf(nr,T);  todo = true(1,T);
for q = 0.95:-0.05:0.05
    c = relaxed(sorted(:,:,max(1,round(q*N))));
    keep = todo & mean(all(v > c,1),3) > share;
    cut(:,keep) = c(:,keep);  todo = todo & ~keep;
end
end