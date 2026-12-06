%% Supp Figure 5a: mapping cortex-to-cortex onto cortical surface.
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

cifti_file_path = '../results/SFC/human/group';
pic_path = '../results_figures/SuppFigure5';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));
c_map = c_map(129:256, :);

% plotting files onto surface and plotting colorbars.

roi = 'Schaefer200_Nettekoven68.2';

cifti_file = fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', 'SFC_REST_cort_to_cort_rsq.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.65]);
export_fig(fullfile(pic_path, 'SFC_REST_cort_to_cort_rsq.png'), '-m4', '-q100');
close;

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'SFC_REST_cort_to_cort_rsq_colorbar.png'), '-m4', '-q100');
close

%% Supp Figure 5a: cortex-to-cortex SFC distributions across Yeo7 networks
addpath('~/VDisk1/Xinyu/softwares/Violinplot-Matlab-master');
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));

SFC_path = '../results/SFC/human/group';
pic_path = fullfile('../results_figures/SuppFigure5');

yeo_7net_color = [
    0.470588235294118	0.0705882352941177	0.525490196078431
    0.274509803921569	0.509803921568627	0.705882352941177
    0	0.462745098039216	0.0549019607843137
    0.768627450980392	0.227450980392157	0.980392156862745
    0.862745098039216	0.972549019607843	0.643137254901961
    0.901960784313726	0.580392156862745	0.133333333333333
    0.803921568627451	0.243137254901961	0.305882352941177    
];
        
cort_roi = ft_read_cifti('./rois/Schaefer200.dlabel.nii');
roi_name = {'Schaefer200_Nettekoven68.2'};

for i = 1: length(roi_name)
    roi = roi_name{i};

    load(fullfile(SFC_path, roi, 'HCP_SFC', 'SFC_REST_cort_to_cort.mat'));
    rsq = res_mdl.rsq(1:200, 1);
    
    plot_val = struct();
    plot_val.Vis = rsq(contains(cort_roi.parcelslabel, 'Vis'));
    plot_val.Mot = rsq(contains(cort_roi.parcelslabel, 'SomMot'));
    plot_val.dATN = rsq(contains(cort_roi.parcelslabel, 'DorsAttn'));
    plot_val.vATN = rsq(contains(cort_roi.parcelslabel, 'SalVentAttn'));
    plot_val.LMB = rsq(contains(cort_roi.parcelslabel, 'Limbic'));
    plot_val.FPN = rsq(contains(cort_roi.parcelslabel, 'Cont'));
    plot_val.DMN = rsq(contains(cort_roi.parcelslabel, 'Default'));
    
    figure; hold;
    draw_box_plot_seperate(plot_val, {'Vis', 'Mot', 'dATN', 'vATN', 'LMB', 'FPN', 'DMN'},...
        'horizontal', yeo_7net_color);
    
    set(gcf, 'Position', [0, 0, 550, 650]);
    set(gca, 'Box', 'off'); 
    set(gca, 'FontName', 'Aptos', 'FontSize', 25);
    set(gca, 'LineWidth', 2);
    set(gca, 'TickLength', [0.02, 0.02]);
    set(gca, 'color', 'none'); set(gcf, 'color', 'none');
    set(gca, 'XLim', [-0.2, 0.8])
    set(gca, 'XTick', [0, 0.2, 0.4, 0.6])
    export_fig(fullfile(pic_path, 'Yeo7network_SFC_REST_noGSR_cort_to_noncort_rsq.png'), '-q100', '-m4');
    close;
    
    % ANOVA and post-hoc HSD
    label_ind = zeros(200, 1);
    label_ind(contains(cort_roi.parcelslabel, 'Vis')) = 1;
    label_ind(contains(cort_roi.parcelslabel, 'SomMot')) = 2;
    label_ind(contains(cort_roi.parcelslabel, 'DorsAttn')) = 3;
    label_ind(contains(cort_roi.parcelslabel, 'SalVentAttn')) = 4;
    label_ind(contains(cort_roi.parcelslabel, 'Limbic')) = 5;
    label_ind(contains(cort_roi.parcelslabel, 'Cont')) = 6;
    label_ind(contains(cort_roi.parcelslabel, 'Default')) = 7;
    
    [p, ~, stats] = anova1(rsq, label_ind);
    [c, m, h, gnames] = multcompare(stats, 'CriticalValueType', 'tukey-kramer');
    
end

%% Supp Figure 5a: FC decomposition distributions
addpath(genpath('./cortical_mapper'));
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');

pic_path = '../results_figures/SuppFigure5';
mkdir(pic_path);
        
color_list1 = [
    251, 129, 115
    253, 177, 93
];
color_list1 = color_list1 ./ 255;

color_list2 = [
    253, 184, 177
    254, 217, 176
];
color_list2 = color_list2 ./ 255;

roi = 'Schaefer200_Nettekoven68.2';

% cortex-to-cortex
plot_val = struct();
data = load(fullfile('../results/SFC/human/group', roi, 'HCP_SFC', 'FC_strength_REST_cort_to_cort.mat'));
plot_val.connected = data.FC_connected;
plot_val.unconnected = data.FC_not_connected;    

[~, p, ~, stats] = ttest2(plot_val.connected, plot_val.unconnected);
fprintf(['P = ', num2str(p), ', t = ', num2str(stats.tstat), '\n']);

figure; hold;
draw_box_plot_seperate(plot_val, {'unconnected', 'connected'},...
    'horizontal', [[0.8, 0.8, 0.8]; [0.4, 0.4, 0.4]]);
set(gca, 'YTickLabel', {'1', '2'});

set(gcf, 'Position', [0, 0, 700, 250]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [-0.3, 0.9])
export_fig(fullfile(pic_path, 'FC_strength_REST_conn_unconn_box_plot_cort_to_cort.png'), '-q100', '-m4');
close;

% cortex-to-cerebellum
plot_val = struct();
data = load(fullfile('../results/SFC/human/group', roi, 'HCP_SFC', 'FC_strength_REST_cort_to_noncort.mat'));
plot_val.connected = data.FC_connected;
plot_val.unconnected = data.FC_not_connected;    

[~, p, ~, stats] = ttest2(plot_val.connected, plot_val.unconnected);
fprintf(['P = ', num2str(p), ', t = ', num2str(stats.tstat), '\n']);

figure; hold;
draw_box_plot_seperate(plot_val, {'unconnected', 'connected'},...
    'horizontal', [[0.8, 0.8, 0.8]; [0.4, 0.4, 0.4]]);
set(gca, 'YTickLabel', {'1', '2'});

set(gcf, 'Position', [0, 0, 700, 250]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [-0.3, 0.9])
export_fig(fullfile(pic_path, 'FC_strength_REST_conn_unconn_box_plot_cort_to_noncort.png'), '-q100', '-m4');
close;


%% Supp Figure 5: delta FC null distributions of cortex-to-cortex, cortex-to-cerebellum connections.

file_path = '../results/SFC/human/group';
pic_path = '../results_figures/SuppFigure5';
mkdir(pic_path);

roi = 'Schaefer200_Nettekoven68.2';

% cortex-to-cortex
load(fullfile(file_path, roi, 'HCP_SFC', 'delta_FC_strength_REST_cort_to_cort.mat'));
x = delta_FC;
x_null = delta_FC_null;
x
figure; hold on;
set(gcf, 'Position', [0, 0, 700, 250]);
histogram(x_null, floor((max(x_null)-min(x_null))/((x-min(x_null))*0.05)), 'Normalization', 'pdf', 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none');
top_pos = max(get(gca, 'YLim'));
plot([x, x], [0, top_pos], 'r--', 'LineWidth', 2);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [0.011, 0.034])
set(gca, 'YLim', [0, top_pos]);
set(gca, 'YTick', [0, 200]); set(gca, 'YTickLabel', {'0', '0'});
export_fig(fullfile(pic_path, 'delta_FC_strength_REST_cort_to_cort.png'), '-q100', '-m4');
close;


% cortex-to-cerebellum
load(fullfile(file_path, roi, 'HCP_SFC', 'delta_FC_strength_REST_cort_to_noncort.mat'));
x = delta_FC;
x_null = delta_FC_null;
x
figure; hold on;
set(gcf, 'Position', [0, 0, 700, 250]);
histogram(x_null, floor((max(x_null)-min(x_null))/((x-min(x_null))*0.025)), 'Normalization', 'pdf', 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none');
top_pos = max(get(gca, 'YLim'));
plot([x, x], [0, top_pos], 'r--', 'LineWidth', 2);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [min(x_null) - 0.2*(x-min(x_null)), x + 0.2*(x-min(x_null))]);
set(gca, 'YLim', [0, top_pos]);
set(gca, 'YTick', [0, 1400]); set(gca, 'YTickLabel', {'0', '0'});
set(gca, 'XTick', [0.058, 0.06, 0.062]);
export_fig(fullfile(pic_path, 'delta_FC_strength_REST_cort_to_noncort.png'), '-q100', '-m4');
close;

