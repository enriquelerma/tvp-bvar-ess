function plot_convergence(S, names, series, loglik, folder)
% Figures of convergence_report: autocorrelation, inefficiency factors, Raftery-Lewis and
% R-hat of every element, and trace plots of the worst element of each block by chain
P = numel(S);  K = numel(series);
what   = {'acf','ineff','need','burn','rhat'};
titles = {'Autocorrelation of order 20','Inefficiency factor','Raftery-Lewis: draws needed','Raftery-Lewis: burn-in','Split R-hat'};
for i = 1:numel(what)
    f = figure('Visible','off','Position',[0 0 1100 750]);  tiledlayout('flow','TileSpacing','compact');
    for p = 1:P, nexttile;  plot(S(p).(what{i}),'k');  title(names{p});  grid on;  box off;  axis tight; end
    sgtitle(titles{i});  save_figure(f, folder, ['convergence_' what{i}]);
end
f = figure('Visible','off','Position',[0 0 1100 750]);  tiledlayout('flow','TileSpacing','compact');
nexttile;  hold on;  for c = 1:K, plot(loglik{c}); end;  title('Log likelihood');  grid on;  axis tight
for p = 1:P
    [~,w] = max(S(p).rhat);  nexttile;  hold on;
    for c = 1:K, plot(series{c}(p).x(:,w)); end;  title([names{p} ' (worst)']);  grid on;  axis tight
end
sgtitle('Trace plots, one colour per chain');  save_figure(f, folder, 'convergence_traces');
end
