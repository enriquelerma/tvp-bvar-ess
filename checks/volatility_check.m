function report = volatility_check(M, files, folder)
% Does the estimated volatility explain the size of the surprises in the data? If so, the
% residuals divided by it, u_t = inv(c_t*L_t)*e_t, are independent N(0,1). For every draw, their
% variance, kurtosis and autocorrelation of the squares (Ljung-Box, 12 months) are compared
% with those of simulated N(0,1) series (posterior predictive check, Gelman et al.).
% p-values close to 0 or 1 are bad news: volatility too low, too high, or badly timed.
% Figure: VAR residuals and +-2 standard deviations of the model, covid scale included.
S = cell(1,numel(files));  P = S;  E = 0;  V = 0;  total = 0;
for f = 1:numel(files)
    C = load(files{f});  N = size(C.B,3);  pick = unique(round(linspace(1,N,min(N,200))));
    s = zeros(M.n,3,numel(pick));  p = s;
    for i = 1:numel(pick)
        k = pick(i);  q.B = double(C.B(:,:,k));  q.c = ones(1,M.T);
        if M.covid, q.c = covid_scale(M, C.covid(:,k)'); end
        e = residuals(M, q);  [L,Li] = covariance_factors(M, double(C.z(:,:,k)), zeros(M.n,M.T));
        u = reshape(sum(Li.*reshape(e,1,M.n,M.T),2),M.n,M.T);
        s(:,:,i) = moments(u);  p(:,:,i) = moments(randn(M.n,M.T)) > s(:,:,i);
        E = E + e.*q.c;  V = V + reshape(sum(L.^2,2),M.n,M.T).*q.c.^2;  total = total+1;
    end
    S{f} = s;  P{f} = p;
end
S = median(cat(3,S{:}),3);  P = mean(cat(3,P{:}),3);
report = table(M.names', S(:,1), P(:,1), S(:,2), P(:,2), P(:,3), all(P>0.01 & P<0.99,2), 'VariableNames', ...
    {'variable','variance','p_variance','kurtosis','p_kurtosis','p_squares_autocorrelation','passes'});
fprintf('\nVolatility: standardised residuals, should have variance 1 and kurtosis 3\n');  disp(report)
writetable(report, fullfile(folder,'volatility_check.csv'));

E = E/total.*M.scale';  V = 2*sqrt(V/total).*M.scale';
f = figure('Visible','off','Position',[0 0 1200 650]);  tiledlayout('flow','TileSpacing','compact');
for i = 1:M.n
    nexttile;  x = M.dates(:);
    fill([x; flipud(x)], [V(i,:) -fliplr(V(i,:))]', [.6 .1 .1], 'FaceAlpha',0.2, 'EdgeColor','none');  hold on
    plot(x, E(i,:), 'k', 'LineWidth',0.8);  grid on;  box off;  axis tight
    title(M.names(i) + sprintf(": %.0f%% inside", 100*mean(abs(E(i,:))<V(i,:))));
end
sgtitle('VAR residuals and \pm2 standard deviations of the model (about 95% should be inside)');
save_figure(f, folder, 'volatility_check');
end

function m = moments(u)
% Variance, kurtosis and Ljung-Box statistic of the squares for each row
T = size(u,2);  v = mean(u.^2,2);  w = u.^2 - v;  q = 0;
for l = 1:12, q = q + T*(T+2)/(T-l)*(sum(w(:,1+l:T).*w(:,1:T-l),2)./sum(w.^2,2)).^2; end
m = [v, mean(u.^4,2)./v.^2, q];
end