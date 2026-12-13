function plot_sigma_diag(M, files, folder)
% Diagonal of the covariance matrix of the VAR residuals, Sigma_t (covid scale not included)
%   sigma_diag         : median, 68% and 90% bands of all the chains
%   sigma_diag_chains  : one line per chain (median): they overlap if the chains have converged
% Dashed: residual variance of a VAR with constant parameters without 2020, as a reference
K = numel(files);  V = cell(1,K);
for c = 1:K
    C = load(files{c},'z');  V{c} = exp(double(C.z(1:M.n,:,:))) .* M.scale'.^2;      % z = log variances
end
keep = year(M.dates) ~= 2020;  x = M.x(:,keep)';  y = M.y(:,keep)';
constant = var(y - x*(x\y)) .* M.scale.^2;  all_ = cat(3,V{:});  colour = lines(K);
names = {'sigma_diag','sigma_diag_chains'};
titles = {'Diagonal of \Sigma_t: median, 68% and 90% bands, constant VAR (dashed)','Diagonal of \Sigma_t: one line per chain, constant VAR (dashed)'};
for k = 1:2
    f = figure('Visible','off','Position',[0 0 1200 650]);  tiledlayout('flow','TileSpacing','compact');
    for i = 1:M.n
        nexttile;  hold on;  grid on
        if k == 1, fan_chart(M.dates, squeeze(all_(i,:,:)), [0 .35 .65]);
        else, for c = 1:K, plot(M.dates, median(V{c}(i,:,:),3), 'Color',colour(c,:), 'LineWidth',1); end, end
        axis tight;  yline(constant(i),'k--');  title("Variance of " + M.names(i));
    end
    sgtitle(titles{k});  save_figure(f, folder, names{k});
end
end
