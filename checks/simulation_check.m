function simulation_check(data, dates, variables, R, model, o, results, folder)
% Section V of the online appendix, for this model: estimate on simulated data with a known
% structural break close to the end of the sample (there, the Phillips curve becomes steeper;
% here, prices and activity become more sensitive to interest rates) and compare the estimated
% responses before and after the break with the true ones.
rng(100);  model.covid.on = false;  T = size(data,1);  n = size(data,2);  p = model.lags;
M = build_model(data, dates, variables, R, model);
broken = round(T*201/215);  monetary = find(M.R.shocks=="Monetary");
slow = ismember(M.names,["IP","Core"]);  rates = ismember(M.names,["Y1","Lending"]);

% True parameters: a date of a valid starting point, stationary before and after the break
found = false;
while ~found
    s = initialize_chain(M);
    for t = randperm(M.T)
        B = [s.B(:,t) s.B(:,t)];  L = s.L(:,:,[t t]);  Q = s.Q(:,:,[t t]);
        b = reshape(B(:,2),M.m,n);
        for l = 1:p, i = 1+(l-1)*n+find(rates);  b(i,slow) = 3*b(i,slow); end
        B(:,2) = b(:);
        if max_root(B(:,1),M)<0.99 && max_root(B(:,2),M)<0.99 && ...
           all(restriction_gaps(M,restriction_rows(M,B),L,Q)>0,'all'), found = true;  break, end
    end
end
% The intercept keeps the mean of the data before the break
for i = 1:2
    b = reshape(B(:,i),M.m,n);  A = eye(n);  for l = 1:p, A = A - b(1+(l-1)*n+(1:n),:)'; end
    b(1,:) = (A*(mean(data)./M.scale)')';  B(:,i) = b(:);
end
y = zeros(T+100,n);
for t = p+1:T+100
    x = [1; reshape(y(t-1:-1:t-p,:)',[],1)];
    y(t,:) = (reshape(B(:,1+(t-100>=broken)),M.m,n)'*x + L(:,:,1)*randn(n,1))';
end
true_irf = truth(M, B, L, Q, 36) .* M.scale';
sim = build_model(y(101:end,:).*M.scale, dates, variables, R, model);
files = arrayfun(@(c) fullfile(results,sprintf('simulation_%d.mat',c)), 1:o.chains, 'UniformOutput',false);
estimate_chains(sim, o, files);

t = [round(broken/4), sim.T];  K = cell(1,o.chains);          % a date before and one after
for c = 1:o.chains, K{c} = impulse_responses(sim, load(files{c}), t, 36); end
K = cat(5,K{:});  q = quantile(K,[0.16 0.84],5);
free = abs(true_irf) > 1e-9;  inside = true_irf>q(:,:,:,:,1) & true_irf<q(:,:,:,:,2);
fprintf('\nSimulated data: true responses inside the 68%% band, before the break %.0f%%, after %.0f%%\n', ...
    100*mean(inside(free & cat(4,true(size(inside,1:3)),false(size(inside,1:3))))), ...
    100*mean(inside(free & cat(4,false(size(inside,1:3)),true(size(inside,1:3))))));
f = figure('Visible','off','Position',[0 0 1200 650]);  tiledlayout('flow','TileSpacing','compact');  colour = lines(2);
for i = 1:n
    nexttile;  h = gobjects(1,2);
    for d = 1:2
        h(d) = plot_band(0:36, squeeze(K(i,monetary,:,d,:)), colour(d,:));
        plot(0:36, squeeze(true_irf(i,monetary,:,d)), '--', 'Color',colour(d,:), 'LineWidth',1.6);
    end
    yline(0,'k');  title(M.names(i));
end
legend(h, {'before the break','after'}, 'Location','best');
sgtitle('Simulated data: monetary shock. Solid: estimated; dashed: true');  save_figure(f, folder, 'simulation_check');
end

function r = max_root(b, M)
b = reshape(b,M.m,M.n)';
r = max(abs(eig([b(:,2:end); eye(M.n*(M.p-1)) zeros(M.n*(M.p-1),M.n)])));
end

function R = truth(M, B, L, Q, H)
R = permute(pagemtimes(response_matrices(M,B,H),'transpose',pagemtimes(L,Q),'none'),[1 2 4 3]);
end