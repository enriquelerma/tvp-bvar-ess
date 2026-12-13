function save_figure(f, folder, name)
% PNG to look at and vector PDF for the paper
exportgraphics(f, fullfile(folder,[name '.png']), 'Resolution',150);
exportgraphics(f, fullfile(folder,[name '.pdf']), 'ContentType','vector');
close(f);
end