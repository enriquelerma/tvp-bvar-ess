function h = plot_band(x, draws, colour)
% Median and 68% band of draws (points x draws)
q = quantile(draws, [0.16 0.5 0.84], 2);  x = x(:);
fill([x; flipud(x)], [q(:,1); flipud(q(:,3))], colour, 'FaceAlpha',0.2, 'EdgeColor','none', 'HandleVisibility','off');
hold on;  h = plot(x, q(:,2), 'Color',colour, 'LineWidth',1.6);  grid on;  box off;  axis tight
end