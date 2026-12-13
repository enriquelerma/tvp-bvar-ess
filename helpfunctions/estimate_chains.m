function estimate_chains(M, o, files)
% The chains in parallel, one per worker
pool = gcp('nocreate');
if isempty(pool) || pool.NumWorkers < o.chains, delete(pool);  parpool('Processes', o.chains); end
for f = files, if isfile([f{1} '.log']), delete([f{1} '.log']); end, end
start = tic;
parfor c = 1:o.chains, sample_chain(M, c, o, files{c}); end
fprintf('%d chains of %d draws: %.0f minutes\n', o.chains, o.draws, toc(start)/60);
end