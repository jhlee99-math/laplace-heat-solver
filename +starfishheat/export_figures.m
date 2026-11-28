function export_figures(figures, exportDir, prefix)
%EXPORT_FIGURES  Save each figure as <exportDir>/<prefix>_<figure name>.png.

if ~isfolder(exportDir)
    mkdir(exportDir);
end
for k = 1:numel(figures)
    name = lower(strrep(figures(k).Name, ' ', '_'));
    file = fullfile(exportDir, sprintf('%s_%s.png', prefix, name));
    exportgraphics(figures(k), file, 'Resolution', 150, 'BackgroundColor', 'current');
    fprintf('Exported %s\n', file);
end
end
