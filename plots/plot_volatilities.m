function plot_volatilities(M, files, folder)
% Standard deviation of the VAR residuals and, if estimated, covid scale
V = cell(1,numel(files));  K = V;
for c = 1:numel(files)
    C = load(files{c},'z','covid');  K{c} = C.covid;
    V{c} = exp(double(C.z(1:M.n,:,:))/2) .* M.scale';
end
V = cat(3,V{:});  K = cat(2,K{:});
f = figure('Visible','off','Position',[0 0 1200 650]);  tiledlayout('flow','TileSpacing','compact');
for i = 1:M.n, nexttile;  plot_band(M.dates, squeeze(V(i,:,:)), [.6 .1 .1]);  title(M.names(i)); end
if M.covid
    c = cell2mat(arrayfun(@(i) covid_scale(M,K(:,i)')', 1:size(K,2), 'UniformOutput',false));
    t = max(M.covid_start-2,1):min(M.covid_start+24,M.T);
    nexttile;  plot_band(M.dates(t), c(t,:), [.2 .2 .2]);  title('Covid scale (multiplies all)');
end
sgtitle('Standard deviation of the VAR residuals, covid scale excluded');  save_figure(f, folder, 'volatilities');
end