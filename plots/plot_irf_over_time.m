function plot_irf_over_time(M, files, h, folder)
% Response after h months at every quarter of the sample, one figure per shock
t = 1:3:M.T;
R = cellfun(@(f) at_month(impulse_responses(M, load(f), t, h)), files, 'UniformOutput',false);  R = cat(4,R{:});
for j = 1:M.R.s
    f = figure('Visible','off','Position',[0 0 1200 650]);  tiledlayout('flow','TileSpacing','compact');
    for i = 1:M.n
        nexttile;  plot_band(M.dates(t), reshape(R(i,j,:,:),numel(t),[]), [0 .35 .65]);
        yline(0,'k');  title(M.names(i));
    end
    sgtitle(M.R.shocks(j) + " shock: response after " + h + " months, by date");
    save_figure(f, folder, char("irf_over_time_" + lower(M.R.shocks(j))));
end
end

function R = at_month(R), R = permute(R(:,:,end,:,:),[1 2 4 5 3]); end