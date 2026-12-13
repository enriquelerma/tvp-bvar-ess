function h = fan_chart(x, draws, colour)
% Median, 68% and 90% bands of draws (points x draws)
x = x(:);  q = quantile(draws, [0.05 0.95], 2);
fill([x; flipud(x)], [q(:,1); flipud(q(:,2))], colour, 'FaceAlpha',0.12, 'EdgeColor','none', 'HandleVisibility','off');
hold on;  h = plot_band(x, draws, colour);
end
