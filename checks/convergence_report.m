function report = convergence_report(M, files, shock, folder)
% Convergence checks of the online appendix (Figures II.1-II.3 and Table II.1): autocorrelation
% of order 20, inefficiency factors and Raftery-Lewis; plus the agreement between chains
% started at different points (split R-hat) and the effective number of draws
K = numel(files);  j = find(M.R.shocks == shock);  g = cell(1,K);  ll = cell(1,K);
for c = 1:K
    C = load(files{c});  g{c} = posterior_functions(M, C, j);  ll{c} = C.loglik;
end
names = {g{1}.name};  P = numel(names);  N = size(g{1}(1).x,1);  half = floor(N/2);  S = cell(P,1);
for p = 1:P
    nv = size(g{1}(p).x,2);  acf = zeros(K,nv);  ineff = acf;  need = acf;  burn = acf;  ess = acf;  m = zeros(2*K,nv);  v = m;
    for c = 1:K
        x = g{c}(p).x;
        [acf(c,:), ineff(c,:)] = chain_statistics(x, 20);
        ess(c,:) = effective_draws(x);
        [need(c,:), burn(c,:)] = raftery_lewis(x, 0.025, 0.025, 0.95);      % as in Primiceri (2005)
        for h = 1:2, part = x((h-1)*half+(1:half),:);  m(2*c-2+h,:) = mean(part);  v(2*c-2+h,:) = var(part); end
    end
    S{p} = struct('acf',mean(acf,1), 'ineff',mean(ineff,1), 'need',max(need,[],1), 'burn',max(burn,[],1), ...
                  'rhat',sqrt((half-1)/half + var(m)./mean(v)), 'ess',sum(ess,1));
end
S = [S{:}];
med = @(f) cellfun(@median,{S.(f)})';  big = @(f) cellfun(@max,{S.(f)})';
report = table(names', med('acf'), med('ineff'), big('ineff'), big('need'), big('burn'), med('rhat'), big('rhat'), ...
    100*cellfun(@(r) mean(r<1.05),{S.rhat})', cellfun(@min,{S.ess})', 'VariableNames', ...
    {'block','acf20','ineff_median','ineff_max','RL_draws_max','RL_burn_max','Rhat_median','Rhat_max','pct_Rhat_below_1_05','ESS_min'});
report.converged = report.pct_Rhat_below_1_05 >= 95 & report.RL_draws_max <= N & report.ESS_min >= 100;
fprintf('\n%d chains, %d stored draws each. Raftery-Lewis and ACF are in stored draws.\n', K, N);  disp(report)
fprintf('converged = at least 95%% of R-hat below 1.05, Raftery-Lewis within the stored draws and ESS above 100\n');
writetable(report, fullfile(folder,'convergence.csv'));
stat = cell2mat(arrayfun(@(a) [median(a.ineff) mean(a.ineff) min(a.ineff) max(a.ineff) quantile(a.ineff,[0.1 0.9])], S(:), 'UniformOutput',false));
fprintf('Inefficiency factors (Table II.1 of the appendix)\n');
disp(array2table(stat, 'VariableNames',{'Median','Mean','Min','Max','P10','P90'}, 'RowNames',names));
plot_convergence(S, names, g, ll, folder);
end
