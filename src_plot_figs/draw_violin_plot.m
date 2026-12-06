function draw_violin_plot(data, modal_all, direction, color_list, scale_size)

counter = 1;
axis_min = inf;
axis_max = -inf;

for modal = modal_all
    
    eval(['y_data = data.', modal{1}, ';']);

    [f, yi] = ksdensity(y_data);
    f = f .* scale_size;
    qt25 = quantile(y_data, 0.25);
    qt75 = quantile(y_data, 0.75);
    med = median(y_data);
    outli_min=min(y_data(~isoutlier(y_data,'quartiles')));
    outli_max=max(y_data(~isoutlier(y_data,'quartiles')));

    if (yi(1) - (yi(end)-yi(1)) / 12) < axis_min
        axis_min = yi(1) - (yi(end)-yi(1)) / 12;
    end
    if (yi(end) + (yi(end)-yi(1)) / 12) > axis_max
        axis_max = yi(end) + (yi(end)-yi(1)) / 12;
    end

    % basic_pos = counter * 2 - 1;
    basic_pos = 0;

    if strcmp(direction, 'horizontal')
        a_violin = [yi(1),yi,yi(end)];
        b_violin = [0,f,0].*1.2+basic_pos+0.15;
    elseif strcmp(direction, 'vertical')
        b_violin = [yi(1),yi,yi(end)];
        a_violin = [0,f,0].*1.2+basic_pos+0.15;
    end

    fill(a_violin, b_violin, color_list(counter,:), ...
        'FaceAlpha',0.5, 'EdgeColor', [0, 0, 0], 'LineWidth', 1.5);
    
    counter = counter + 1;
end
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'FontSize', 30, 'FontName', 'Aptos');
set(gca, 'LineWidth', 2);

if strcmp(direction, 'horizontal')
    set(gca, 'XLim', [axis_min, axis_max]);
    set(gcf, 'Position', [0, 0, 900, 500]);
    set(gca, 'YTick', []);
    set(gca, 'YColor', 'none');
elseif strcmp(direction, 'vertical')
    set(gca, 'YLim', [axis_min, axis_max]);
    set(gcf, 'Position', [0, 0, 500, 900]);
    set(gca, 'XTick', []);
    set(gca, 'XColor', 'none');
end

end

