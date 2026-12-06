function draw_colorbar(colormap)

a = length(colormap);
b = floor(a/4);

final = zeros(b, a, 3);
for i = 1: b
    final(i, :, :) = colormap;
end

figure
imshow(final);
set(gcf, 'Position', [0, 0, 800, 400]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis("on"); set(gca, 'XTick', [], 'YTick', []);


end

