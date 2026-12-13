function plot_A1(M, files, lag, folder)
% Time-varying coefficients of the chosen lag (1: the matrix A_1,t): median, 68% and 90%
% bands. Row = equation, column = lagged variable, in the units of the data
n = M.n;  A = cell(1,numel(files));
position = (0:n-1)'*M.m + 1 + (lag-1)*n + (1:n);                  % equation x variable
for c = 1:numel(files)
    C = load(files{c},'B');
    A{c} = reshape(C.B(position(:),:,:), n, n, M.T, []) .* (M.scale'./M.scale);
end
A = cat(4,A{:});
f = figure('Visible','off','Position',[0 0 1700 1300]);  tiledlayout(n,n,'TileSpacing','compact','Padding','compact');
for i = 1:n
    for j = 1:n
        nexttile;  fan_chart(M.dates, double(reshape(A(i,j,:,:),M.T,[])), [0 .35 .65]);  yline(0,'k');
        set(gca,'FontSize',7);  title(sprintf('%s(t-%d) in %s', M.names(j), lag, M.names(i)), 'FontWeight','normal', 'FontSize',8);
    end
end
sgtitle(sprintf('Coefficients of lag %d by equation (rows): median, 68%% and 90%% bands', lag));
save_figure(f, folder, sprintf('A%d_coefficients', lag));
end
