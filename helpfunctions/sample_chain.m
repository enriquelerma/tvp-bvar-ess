function sample_chain(M, seed, o, file)
% One chain of o.draws iterations: discards o.burn, keeps one of every o.thin, saves to file.
% Every o.checkpoint iterations the progress is saved: if the run is interrupted, running
% main.m again with the same model and sampler continues from there, with the same draws
rng(seed);  part = strrep(file,'.mat','_part.mat');  P = struct('M',[],'o',[]);
if isfile(part), P = load(part); end
resume = isequaln(P.M,M) && isequal(P.o,o);
if ~resume
    [s, info] = initialize_chain(M);  first = 1;
    assert(info.valid, 'Chain %d: no starting point satisfies the restrictions', seed);
end
N = floor((o.draws-o.burn)/o.thin);  T = M.T;
C.B = zeros(M.k,T,N,'single');  C.z = zeros(M.n+M.ng,T,N,'single');  C.Q = zeros(M.n,M.R.s,T,N,'single');
C.Vz = zeros(M.n+M.ng,N);  C.VB = zeros(M.k*(M.k+1)/2,N,'single');  C.covid = zeros(4,N);  C.loglik = zeros(1,N);
if resume, s = P.s;  C = P.C;  info = P.info;  first = P.i+1;  rng(P.random); end
clear P;  clock = tic;
for i = first:o.draws
    s = gibbs_sweep(M, s, o);
    j = (i-o.burn)/o.thin;
    if j >= 1 && j == fix(j)
        C.B(:,:,j) = s.B;  C.z(:,:,j) = s.z;  C.Q(:,:,:,j) = s.Q;
        C.Vz(:,j) = s.Vz;  C.VB(:,j) = s.VB(tril(true(M.k)));  C.covid(:,j) = s.covid;
        u = sum(s.Li.*reshape(residuals(M,s),1,M.n,T),2);
        C.loglik(j) = -sum(s.z(1:M.n,:),'all')/2 - M.n*sum(log(s.c)) - sum(u.^2,'all')/2;
        for t = 1:T, C.loglik(j) = C.loglik(j) - logdet_corr(s.L(:,:,t), s.z(1:M.n,t)); end
    end
    if mod(i,1000)==0
        f = fopen([file '.log'],'a');
        fprintf(f,'%s  %d of %d, %.3f s per draw\n', char(datetime('now')), i, o.draws, toc(clock)/(i-first+1));  fclose(f);
    end
    if mod(i,o.checkpoint)==0 && i < o.draws
        random = rng;  save([part '.tmp'], 'M','o','s','C','info','i','random', '-v7.3','-nocompression');  movefile([part '.tmp'], part);
    end
end
C.seed = seed;  C.thin = o.thin;  C.seconds_per_draw = toc(clock)/(o.draws-first+1);  C.start = info;
assert(all(restriction_gaps(M,s.G,s.L,s.Q)>0,'all'), 'Chain %d left the restrictions', seed);
save(file, '-struct', 'C', '-v7.3');
if isfile(part), delete(part); end
end

function l = logdet_corr(L, logvar), l = sum(log(diag(L))) - sum(logvar)/2; end