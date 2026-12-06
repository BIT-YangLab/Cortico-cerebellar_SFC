%% create cifti version roi-wise biological properties and mapping cortex.(cortex)
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));
addpath('~/VDisk1/Xinyu/softwares/npy-matlab-master/npy-matlab');
addpath(genpath('~/VDisk1/Xinyu/softwares/ENIGMA-master/matlab'));
addpath(genpath('./cortical_mapper'));

pic_path = fullfile('../results_figures/Figure3');
mkdir(pic_path);

schaefer200_roi = ft_read_cifti('./rois/Schaefer200.dlabel.nii');

cifti_template = ft_read_cifti('./rois/Schaefer200.dlabel.nii');
cifti_template = rmfield(cifti_template, {'parcels', 'parcelslabel', 'parcelsrgba'});

cifti_file_path = '../results_figures/Figure3/results_cifti';
mkdir(cifti_file_path);

% load biological properties
micro_G1 = readNPY('../results/bio_properties/cytoarchitecture_cortex/parc-200Parcels7Networks_desc-Micro_G1.npy')';
cmrglc = readmatrix('../results/bio_properties/aerobic_glycolysis/Castrillon2023_CMRGLC_schaefer200.csv');

% load SFC
roi = 'Schaefer200_Nettekoven68.2';
SFC_path = '../results/SFC/human/group';
load(fullfile(SFC_path, roi, 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));
SFC_cort2cbm = res_mdl.rsq(1:200);

max_roi_num = 200;
c_map = slanCM(4, 256);

for modal = {'micro_G1', 'cmrglc'}
    % create cifti version biological properties.
    eval(['bio_val = ', modal{1}, ';']);
    data = zeros(64984, 1);
    for j = 1: max_roi_num
        eval(['data(schaefer200_roi.parcels==j) = ', cell2mat(modal), '(j);']);
    end

    tmp_cifti_template = cifti_template;
    tmp_cifti_template.dscalar = data;
    ft_write_cifti(fullfile(cifti_file_path, cell2mat(modal)), tmp_cifti_template, 'parameter', 'dscalar');

    % mapping cortex
    create_combined_cortical_image(fullfile(cifti_file_path, [cell2mat(modal), '.dscalar.nii']), 'cmap', c_map, 'color_range', [min(bio_val), max(bio_val)]);
    [min(bio_val), max(bio_val)]
    export_fig(fullfile(pic_path, [cell2mat(modal), '.png']), '-m4', '-q100', '-silent');
    close;

    % draw scatters
    x = SFC_cort2cbm;
    y = bio_val;

    % enigma style
    r_val = roundn(corr(x, y, 'type', 'Spearman'), -2); 
    p_val = roundn(spin_test(x, y, 'parcellation_name', 'schaefer_200', 'n_rot', 1000, 'type', 'spearman'), -2);
    
    p = polyfit(x, y, 1);
    f = polyval(p, x);

    hold("on");
    plot(x, f, 'Color', [0,0,0], 'LineWidth', 3);
    scatter(x, y, 200, [0.5, 0.5, 0.5], 'fill', 'MarkerFaceAlpha', 0.3, 'MarkerEdgeAlpha', 0.3);
    annotation('textbox', [0.15, 0.9, 0.1, 0.1], 'FontName', 'Aptos', 'FontSize', 30,...
        'String', ['Spearman''s r = ', num2str(r_val), ', p = ', num2str(p_val)],...
        'BackgroundColor', 'none', 'EdgeColor', 'none');

    % better visual effects.
    set(gcf, 'Position', [0, 0, 700, 700]);
    set(gca, 'color', 'none'); set(gcf, 'color', 'none');
    set(gca, 'YLim', [1.05*min(y)-0.05*max(y), 1.05*max(y)-0.05*min(y)]);
    set(gca, 'XLim', [1.05*min(x)-0.05*max(x), 1.05*max(x)-0.05*min(x)]);
    set(gca, 'FontSize', 30, 'FontName', 'Aptos');
    set(gca, 'LineWidth', 2);

    out_fig_path = fullfile(pic_path, ['SFC_REST_cort_to_noncort_', cell2mat(modal), '.png']);
    export_fig(out_fig_path, '-m2', '-q100', '-silent');

    close;

end

draw_colorbar(c_map);
out_fig_path = fullfile(pic_path, 'bio_val_colorbar.png');
export_fig(out_fig_path, '-m2', '-q100', '-silent');
close;


%% Figure 3c: neuropeptides maps projecting cortex.

% plotting files onto surface and plotting colorbars.
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');
addpath(genpath('./cortical_mapper'));

cifti_file_path = '../results_figures/Figure3/results_cifti';
pic_path = fullfile('../results_figures/Figure3/Neuropeptides');
mkdir(pic_path);

neuropeptides_project = {
    'ADIPOR2',
    'GRPR',
    'CALCRL',
    'CCKBR',
    'EDNRB',
    'NPY1R',
    'GALR1',
    'VIPR1',
    'RXFP1',
    'NTSR1',
    'NPR2',
    'OPRK1',
    'SSTR1',
    'OXTR',
    'GHR'};

clist = ["#0c6c55","#308675","#53a094","#97bdb7","#f6f6f6","#f7ccbd","#f7a384","#f8794b","#f84f12"];
c_map = hex2rgb(clist);
c_map = interp1(1:size(c_map,1), c_map, linspace(1,size(c_map,1),256), 'linear');

for i = 1: length(neuropeptides_project)

    cifti_file = fullfile(cifti_file_path, ['Neuropeptides_', neuropeptides_project{i}, '.dscalar.nii']);
    create_combined_cortical_image(cifti_file, 'cmap', c_map);
    export_fig(fullfile(pic_path, ['Neuropeptides_', neuropeptides_project{i}, '.png']), '-m4', '-q100', '-silent');
    close;

end

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'Neuropeptides_colorbar.png'), '-q100', '-silent');
close;

%% Figure 3c: Neuropeptides heatmap
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/export_fig');
addpath(genpath('~/VDisk1/Xinyu/softwares/ENIGMA-master/matlab'));
addpath(genpath('../cortical_mapper'));

load('../results/SFC/human/group/Schaefer200_Nettekoven68.2/HCP_SFC/SFC_REST_cort_to_noncort.mat');
SFC = res_mdl.rsq(1:200);

load('../results/bio_properties/neuropeptides/Neuropeptides_map_Schaefer200.mat');
neuropeptide_map = Neuropeptides_map;
neuropeptide_name = readtable('../results/bio_properties/neuropeptides/receptor_gene_expression_Schaefer2018_400_7N_Tian_Subcortex_S4.csv');
neuropeptide_name = neuropeptide_name.Properties.VariableNames;

neuropeptides_project = {
    'ADIPOR2',
    'GRPR',
    'CALCRL',
    'CCKBR',
    'EDNRB',
    'NPY1R',
    'GALR1',
    'VIPR1',
    'RXFP1',
    'NTSR1',
    'NPR2',
    'OPRK1',
    'SSTR1',
    'OXTR',
    'GHR'};

[~, pos] = ismember(neuropeptides_project, neuropeptide_name);
neuropeptide_map = neuropeptide_map(:, pos);
neuropeptide_name = neuropeptide_name(pos);

SFC_name = {'c2n SFC REST'};

% check Spearman's r and its significance
corr_results = zeros(1, length(neuropeptide_name));
p_results = zeros(1, length(neuropeptide_name));

for j = 1: length(neuropeptide_name)
    x = SFC;
    y = neuropeptide_map(:, j);
    y(isnan(y)) = 0;
    corr_results(j) = corr(x, y, 'type', 'Spearman');
    p_results(j) = roundn(spin_test(x, y, 'parcellation_name', 'schaefer_200', 'n_rot', 1000, 'type', 'spearman'), -2);
end


% fdr correction
[~, ~, p_results_adj] = fdr(p_results(:));
p_results_adj = reshape(p_results_adj, 1, length(neuropeptide_name));

figure;
heatmap(neuropeptide_name, SFC_name, corr_results, CellLabelColor="none", ColorLimits=[-1, 1], FontName='Aptos');
c_map = slanCM(103, 256);
colormap(c_map);

set(gcf, 'Position', [0, 0, 1800, 128]);
set(gcf, 'color', 'none');

pic_path = fullfile('../results_figures/Figure3');
mkdir(pic_path);

export_fig(fullfile(pic_path, 'SFC_REST_cort_to_noncort_Neuropeptide_Heatmap.png'), '-m6', '-q100', '-silent');
close;

% plotting colorbar
draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'neuropeptide_heatmap_colorbar.png'), '-q100', '-silent');
close;


%% Figure 3: pMFM results

% ntm_list = readlines('../results/pMFM/ntm_list.txt');
% ntm_list(15) = []; % exclude gaba-abz, it is error
% ntm_list = ["homogeneous"; ntm_list];

ntm_list = [
    "M1"
    "a4b2"
    "VAChT"
    "D1"
    "DAT"
    "D2"
    "5-HT2A"
    "5-HT4"
    "5-HT1B"
    "5-HTT"
    "5-HT6"
    "5-HT1A"
    "NET"
    "homogeneous"
];

ntm_class = [
    "Acetycholine"
    "Acetycholine"
    "Acetycholine"
    "Dopamine"
    "Dopamine"
    "Dopamine"
    "Serotonin"
    "Serotonin"
    "Serotonin"
    "Serotonin"
    "Serotonin"
    "Serotonin"
    "Noradrenaline"
    "Homogeneous"
];

name = [
    "ntm_M1"
    "ntm_a4b2"
    "ntm_VAChT"
    "ntm_D1"
    "ntm_DAT"
    "ntm_D2"
    "ntm_5HT2A"
    "ntm_5HT4"
    "ntm_5HT1B"
    "ntm_5HTT"
    "ntm_5HT6"
    "ntm_5HT1A"
    "ntm_NET"
    "homo"
];

marker = repmat(ntm_list, 1, 10)';
marker_class = repmat(ntm_class, 1, 10)';

r = zeros(10, length(ntm_list));
plot_val = struct();
for i = 1: length(ntm_list)
    tmp_data = readmatrix(fullfile('../results/pMFM/results_ntm', ['test_', ntm_list{i}], 'test_all.csv'));
    r(:, i) = 1 - tmp_data(9, :);
    eval(['plot_val.', name{i} ' = 1 - tmp_data(9, :)'';']);
end

color_list = [
    repmat([111, 102, 175], 3, 1);
    repmat([107, 189, 179], 3, 1);
    repmat([235, 232, 103], 6, 1);
    repmat([211, 78, 98], 1, 1);
    repmat([128, 128, 128], 1, 1);
   
];
color_list = color_list ./ 255;

pic_path = fullfile('../results_figures/Figure3');
mkdir(pic_path);

figure; hold;
draw_box_plot_seperate(plot_val, cellstr(name), 'vertical', color_list)
set(gca, 'XTickLabel', {'', '', '', '', '', '', '', '', '', '', '', '', '', ''});

set(gcf, 'Position', [0, 0, 1200, 600]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'YLim', [-0.1, 0.6])
export_fig(fullfile(pic_path, 'pMFM_4classes.png'), '-q100', '-m4', '-silent');
close;

% check t-statistics
t_val = zeros(13, 1);
p_val = zeros(13, 1);
for i = 1: 13
    [~, p, ~, stats] = ttest2(r(:, i), plot_val.homo);
    p_val(i) = p;
    t_val(i) = stats.tstat;
end
[~, ~, p_val_adj] = fdr(p_val);

final_data = table(marker(:), marker_class(:), r(:));




