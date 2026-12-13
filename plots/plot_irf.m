function plot_irf(M, files, dates, H, folder)
% Impulse responses, one figure per shock: median and 68% band after 0..H months, with the
% coefficients of each of the chosen dates. Growth rates are cumulated (response of the level)
month = arrayfun(@(d) find(M.dates>=d,1), dates);
R = cellfun(@(f) impulse_responses(M, load(f), month, H), files, 'UniformOutput',false);  R = cat(5,R{:});
colour = lines(numel(dates));  unit = repmat("points",1,M.n);  unit(M.cumulate) = "%";
for j = 1:M.R.s
    f = figure('Visible','off','Position',[0 0 1200 650]);  tiledlayout('flow','TileSpacing','compact');
    for i = 1:M.n
        nexttile;  h = gobjects(1,numel(dates));
        for d = 1:numel(dates), h(d) = plot_band(0:H, squeeze(R(i,j,:,d,:)), colour(d,:)); end
        yline(0,'k');  title(M.names(i) + " (" + unit(i) + ")");  xlabel('months');
    end
    legend(h, string(dates,'yyyy-MM'), 'Location','best');
    sgtitle(M.R.shocks(j) + " shock, one standard deviation");
    save_figure(f, folder, char("irf_" + lower(M.R.shocks(j))));
end
end