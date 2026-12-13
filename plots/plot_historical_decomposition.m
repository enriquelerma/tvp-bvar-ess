function plot_historical_decomposition(M, files, folder)
% Posterior median of the contribution of each shock to the deviation of every variable from
% its baseline, and of the total with its 68% band. Growth rates are shown as 12-month rates.
% Medians and not means: a few draws with explosive coefficients dominate the mean. The bars
% therefore add up to the line only approximately
D = cell(1,numel(files));
for c = 1:numel(files)
    d = historical_decomposition(M, load(files{c}));  d = d(:,:,1:end-1,:);      % no baseline
    d(M.cumulate,:,:,:) = movsum(double(d(M.cumulate,:,:,:)),[11 0],2);  D{c} = d(:,12:end,:,:);
end
D = cat(4,D{:});  total = quantile(sum(D,3),[.16 .5 .84],4);  D = median(D,4);  dates = M.dates(12:end);
f = figure('Visible','off','Position',[0 0 1400 900]);  tiledlayout('flow','TileSpacing','compact');
for i = 1:M.n
    nexttile;  h = bar(dates, reshape(D(i,:,:),numel(dates),[]), 1, 'stacked', 'EdgeColor','none');
    h(end).FaceColor = [.75 .75 .75];  hold on
    l = plot(dates, reshape(total(i,:,:,:),numel(dates),3), 'k:');  set(l(2), 'LineStyle','-', 'LineWidth',1.2)
    grid on;  box off;  xlim(dates([1 end]))
    top = max(abs([total(i,:,:,2) sum(D(i,:,:),3)]));  ylim([-2.5 2.5]*top)      % the band may leave the axes
    if M.cumulate(i), title(M.names(i)+" (12-month rate)"); else, title(M.names(i)); end
end
lg = legend([h l(2) l(1)], [M.R.shocks "Other shocks" "Total, median" "68% band of the total"], 'Orientation','horizontal');
lg.Layout.Tile = 'south';
sgtitle('Historical decomposition: deviation from the baseline, posterior medians');  save_figure(f, folder, 'historical_decomposition');
end
