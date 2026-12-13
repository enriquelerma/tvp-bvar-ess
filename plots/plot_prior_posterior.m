function plot_prior_posterior(M, files, folder)
% Are the data informative about how much the coefficients and volatilities move, or does the
% posterior repeat the prior?
%   prior_posterior_VB     (a) trace(VB)/trace(VBbar), VBbar = prior variance of B_1
%                          (b) sd of the monthly change of each coefficient, relative to VBbar
%                          (c) implied drift over the sample, in prior sd of B_1
%                          (d) trace(VB)/trace(VBbar) draw by draw, one line per chain
%   prior_posterior_Vd_Vg  variances of the changes of log variances and log-correlations
% The prior is simulated. Points and lines: medians; bands and bars: 90%
K = numel(files);  n = M.n;  k = M.k;  T = M.T;  draws = 2000;  [i,j] = find(tril(true(k)));
VB = cell(1,K);  Vz = VB;  ratio = VB;  bar = diag(M.P0);
for c = 1:K
    C = load(files{c},'VB','Vz');  VB{c} = double(C.VB(i==j,:));  Vz{c} = C.Vz;  ratio{c} = log10(sum(VB{c})/sum(bar));
end
VB = cat(2,VB{:});  Vz = cat(2,Vz{:});
VB0 = zeros(k,draws);  [~,half] = iwishrnd(M.V0B, M.nuB);
for d = 1:draws, VB0(:,d) = diag(iwishrnd(M.V0B, M.nuB, half)); end
Vz0 = 1./gamrnd(M.nuz/2, repmat(2./M.Sz,1,draws));
ratio0 = log10(sum(VB0)/sum(bar));  orange = [.85 .45 .15];  blue = [.1 .3 .6];

f = figure('Visible','off','Position',[0 0 1400 950]);  tiledlayout(2,2,'TileSpacing','compact');
nexttile;  hold on;  r = [ratio{:}];  edges = linspace(min([r ratio0]), max([r ratio0]), 41);
histogram(ratio0, edges, 'Normalization','pdf', 'FaceColor',orange, 'EdgeColor','none');
histogram(r, edges, 'Normalization','pdf', 'FaceColor',blue, 'EdgeColor','none');
legend({'Prior','Posterior'}, 'Location','best');  grid on;  xlabel('log_{10}');  title('(a) trace(V_B) / trace(VBbar)');
what = {'(b) sd of the monthly change of each coefficient / sd of B_1', sprintf('(c) Drift over %d months, in prior sd of B_1',T-1)};
for p = 1:2
    nexttile;  hold on;  scale = sqrt((T-1)^(p-1)./bar);
    h = [ribbon(sqrt(VB0).*scale, orange), ribbon(sqrt(VB).*scale, blue)];
    xline(M.m*(1:n-1)+0.5, 'Color',[.6 .6 .6]);  set(gca,'YScale','log');  xlim([1 k]);  grid on
    xlabel("coefficient, by equation: " + strjoin(M.names,', '));  title(what{p});
    if p == 1, legend(h, {'Prior','Posterior'}, 'Location','best'); end
end
nexttile;  hold on;  for c = 1:K, plot(ratio{c}); end
yline(median(ratio0), 'Color',orange, 'LineWidth',1.5);  grid on;  axis tight;  xlabel('stored draw, after the burn-in');
title('(d) log_{10} trace(V_B) / trace(VBbar) by chain (orange: prior median)');
sgtitle(sprintf('V_B: prior and posterior (k_B = %.3g, %d degrees of freedom)', sqrt(M.V0B(1)/M.nuB/M.P0(1)), M.nuB));
save_figure(f, folder, 'prior_posterior_VB');

[a,b] = ind2sub([n n], M.low);  label = {M.names, M.names(b)+"-"+M.names(a)};  el = {1:n, n+1:n+M.ng};
what = {'V_d: variance of the changes of log variances','V_g: variance of the changes of log-correlations'};
f = figure('Visible','off','Position',[0 0 1400 550]);  tiledlayout(1,3,'TileSpacing','compact');
for p = 1:2
    nexttile([1 p]);  hold on;  t = 1:numel(el{p});
    bars(t-0.12, Vz0(el{p},:), orange);  bars(t+0.12, Vz(el{p},:), blue);  grid on;  title(what{p});
    set(gca,'YScale','log','XTick',t,'XTickLabel',label{p},'XTickLabelRotation',45);  xlim([0.5 t(end)+0.5]);
end
h = legend({'Prior','Posterior'}, 'Orientation','horizontal');  h.Layout.Tile = 'south';
sgtitle('Volatility hyperparameters: prior and posterior');  save_figure(f, folder, 'prior_posterior_Vd_Vg');

m = @(v) median(median(v,2));
summary = [10^median(ratio0) 10^median(r); m(sqrt(VB0./bar)) m(sqrt(VB./bar)); m(sqrt((T-1)*VB0./bar)) m(sqrt((T-1)*VB./bar)); ...
           median(Vz0(1:n,:),2) median(Vz(1:n,:),2); m(Vz0(n+1:end,:)) m(Vz(n+1:end,:))];
rows = ["trace(VB)/trace(VBbar)","sd of the monthly change / sd of B_1","drift / sd of B_1","Vd, "+M.names,"Vg, all pairs"];
fprintf('\nMedians\n');  disp(array2table(summary, 'VariableNames',{'Prior','Posterior'}, 'RowNames',cellstr(rows)));
q = quantile(ratio0,[0.05 0.95]);
fprintf('Posterior draws of trace(VB) inside the 90%% prior interval: %.0f%% (about 90%%: the data add little)\n', 100*mean(r>q(1) & r<q(2)));
end

function h = ribbon(draws, colour)
q = quantile(draws,[0.05 0.5 0.95],2);  x = (1:size(q,1))';
fill([x; flipud(x)], [q(:,1); flipud(q(:,3))], colour, 'FaceAlpha',0.25, 'EdgeColor','none');
h = plot(x, q(:,2), 'Color',colour, 'LineWidth',1.5);
end

function bars(x, draws, colour)
q = quantile(draws,[0.05 0.5 0.95],2);
errorbar(x, q(:,2), q(:,2)-q(:,1), q(:,3)-q(:,2), 'o', 'Color',colour, 'MarkerFaceColor',colour, 'LineWidth',1.2);
end
