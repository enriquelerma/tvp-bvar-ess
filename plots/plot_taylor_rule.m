function plot_taylor_rule(M, files, shock, rate, reacts_to, folder)
% Contemporaneous coefficients of the policy equation, the one with the chosen shock, solved
% for the interest rate: rate_t = sum_j psi_j,t * y_j,t + lags + shock. With A_t = inv(L0_t)',
% psi_j = -A_t(j,shock)/A_t(rate,shock), in the units of the data. This model sets no bounds on
% psi. Where A_t(rate,shock) is close to zero psi is huge: the axis follows the 68% band
s = find(M.R.shocks == shock);  i = find(M.names == rate);  [~,v] = ismember(reacts_to, M.names);  P = cell(1,numel(files));
for c = 1:numel(files)
    C = load(files{c},'z','Q');  d = unique(round(linspace(1,size(C.z,3),min(size(C.z,3),500))));
    P{c} = zeros(numel(v),M.T,numel(d));
    for g = 1:numel(d)
        [~,Li] = covariance_factors(M, double(C.z(:,:,d(g))), zeros(M.n,M.T));
        a = reshape(pagemtimes(Li,'transpose',double(C.Q(:,s,:,d(g))),'none'),M.n,M.T) ./ M.scale';
        P{c}(:,:,g) = -a(v,:)./a(i,:);
    end
end
P = cat(3,P{:});
f = figure('Visible','off','Position',[0 0 1200 450]);  tiledlayout(1,numel(v),'TileSpacing','compact');
for k = 1:numel(v)
    draws = reshape(P(k,:,:),M.T,[]);  nexttile;  fan_chart(M.dates, draws, [0 .35 .65]);  yline(0,'k');
    q = quantile(draws,[0.16 0.84],2);  pad = range(q(:))/10;  ylim([min(q(:))-pad, max(q(:))+pad]);
    title("\psi on " + reacts_to(k));
end
sgtitle(shock + " equation, reaction of " + rate + " in the month: median, 68% and 90% bands");
save_figure(f, folder, 'taylor_rule');
end
