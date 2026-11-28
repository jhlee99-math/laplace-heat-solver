function patchHandle = draw_field(results, targetValues, colormapMatrix, lineWidth)
%DRAW_FIELD  Smooth heat map of values given at the interior targets.

style = starfishheat.plot_style();
mesh = results.render_mesh;
targetValues = real(targetValues(:));
vertexValues = [targetValues; targetValues(mesh.boundary_source)];

patchHandle = patch('Faces', mesh.faces, 'Vertices', mesh.vertices, ...
    'FaceVertexCData', vertexValues, 'FaceColor', 'interp', 'EdgeColor', 'none');
colormap(gca, colormapMatrix);

axis equal tight off
hold on
plot(results.boundary, 'Color', style.ink, 'LineWidth', lineWidth);
end
