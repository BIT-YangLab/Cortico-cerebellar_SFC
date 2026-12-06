
%% MEG power
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));
addpath('~/VDisk1/Xinyu/softwares/npy-matlab-master/npy-matlab');
addpath(genpath('~/VDisk1/Xinyu/softwares/ENIGMA-master/matlab'));
addpath(genpath('./cortical_mapper'));

pic_path = fullfile('../results_figures/SuppFigure6');
mkdir(pic_path);

schaefer200_roi = ft_read_cifti('./rois/Schaefer200.dlabel.nii');

cifti_template = ft_read_cifti('./rois/Schaefer200.dlabel.nii');
cifti_template = rmfield(cifti_template, {'parcels', 'parcelslabel', 'parcelsrgba'});

cifti_file_path = '../results_figures/SuppFigure6/results_cifti';
mkdir(cifti_file_path);

% load SFC
roi = 'Schaefer200_Nettekoven68.2';
SFC_path = '../results/SFC/human/group';
load(fullfile(SFC_path, roi, 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));
SFC_cort2cbm = res_mdl.rsq(1:200);

max_roi_num = 200;
c_map = slanCM(14, 256);

% load MEG power
MEG_power_name = {'megalpha', 'megbeta', 'megdelta', 'meggamma1', 'meggamma2', 'megtheta'};
p_val_all = zeros(length(MEG_power_name), 1);
for i = 1: length(MEG_power_name)
    MEG_power = readmatrix(fullfile('../results/func_properties/MEG_power', ['HCPS1200_', MEG_power_name{i} '_schaefer200.csv']));

    % create cifti version biological properties.
    data = zeros(64984, 1);
    for j = 1: max_roi_num
        data(schaefer200_roi.parcels==j) = MEG_power(j);
    end

    tmp_cifti_template = cifti_template;
    tmp_cifti_template.dscalar = data;
    ft_write_cifti(fullfile(cifti_file_path, MEG_power_name{i}), tmp_cifti_template, 'parameter', 'dscalar');

    % mapping cortex
    create_combined_cortical_image(fullfile(cifti_file_path, [MEG_power_name{i}, '.dscalar.nii']), 'cmap', c_map, 'color_range', [min(MEG_power), max(MEG_power)]);
    [min(MEG_power), max(MEG_power)]
    export_fig(fullfile(pic_path, [MEG_power_name{i}, '.png']), '-m4', '-q100');
    close;

    % draw scatters
    y = SFC_cort2cbm;
    x = MEG_power;

    % enigma style
    r_val = roundn(corr(x, y, 'type', 'Spearman'), -2); 
    p_val = roundn(spin_test(x, y, 'parcellation_name', 'schaefer_200', 'n_rot', 1000, 'type', 'spearman'), -2);
    p_val_all(i) = p_val;

    p = polyfit(x, y, 1);
    f = polyval(p, x);

    hold("on");
    plot(x, f, 'Color', [0,0,0], 'LineWidth', 3);
    scatter(x, y, 200, [0.5, 0.5, 0.5], 'fill', 'MarkerFaceAlpha', 0.3, 'MarkerEdgeAlpha', 0.3);
    annotation('textbox', [0.15, 0.9, 0.1, 0.1], 'FontName', 'Aptos', 'FontSize', 30,...
        'String', ['Spearman''s r = ', num2str(r_val), ', p = ', num2str(p_val)],...
        'BackgroundColor', 'none', 'EdgeColor', 'none');

    % better visual effects.
    set(gcf, 'Position', [0, 0, 700, 600]);
    set(gca, 'color', 'none'); set(gcf, 'color', 'none');
    set(gca, 'YLim', [1.05*min(y)-0.05*max(y), 1.05*max(y)-0.05*min(y)]);
    set(gca, 'XLim', [1.05*min(x)-0.05*max(x), 1.05*max(x)-0.05*min(x)]);
    set(gca, 'FontSize', 30, 'FontName', 'Aptos');
    set(gca, 'LineWidth', 2);
    set(gca, 'YTick', [0.2, 0.4, 0.6])

    out_fig_path = fullfile(pic_path, ['SFC_REST_cort_to_noncort_', MEG_power_name{i}, '.png']);
    export_fig(out_fig_path, '-m2', '-q100');

    close;

end

[~, ~, p_val_all_fdr] = fdr(p_val_all);

draw_colorbar(c_map);
out_fig_path = fullfile(pic_path, 'MEG_power_colorbar.png');
export_fig(out_fig_path, '-m2', '-q100');
close;

%% NeuroSynth terms
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/export_fig');
addpath(genpath('~/VDisk1/Xinyu/softwares/ENIGMA-master/matlab'));

positive_color = [255, 109, 109]; positive_color = positive_color ./ 255;

load('../results/func_properties/NeuroSynth/cognitive_map200.mat');
cogn_map = cognitive_map200; clear cognitive_map200;
cogn_map([1, 102], :) = [];

% cog_term_id = [116 68 41 15 64 87 7 114 91 118 94 67 80 63 100 113 25 28];
cog_term_id = linspace(1, size(cogn_map, 2), size(cogn_map, 2));
cogn_map = cogn_map(:, cog_term_id);

load('../results/func_properties/NeuroSynth/cognitive_name.mat');
cogn_name = cognitive_name.textdata(1, 2:end);
cogn_name = cogn_name(cog_term_id);

roi = 'Schaefer200_Nettekoven68.2';
SFC_path = '../results/SFC/human/group';
load(fullfile(SFC_path, roi, 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));
SFC_cort2cbm = res_mdl.rsq(1:200);

% positive
r_val = zeros(size(cog_term_id));
p_val = zeros(size(cog_term_id));
for i = 1: length(cog_term_id)
    x = SFC_cort2cbm;
    y = cogn_map(:, i);

    r_val(i) = corr(x, y, 'type', 'Spearman');
    p_val(i) = 2*roundn(spin_test(x, y, 'parcellation_name', 'schaefer_200', 'n_rot', 1000, 'type', 'spearman'), -2);
end
[~, ~, p_val_adj] = fdr(p_val);
[r_val, ind] = sort(r_val, 'descend');

SFC_cort2cbm_cogname = cogn_name(ind);
p_val_adj = p_val_adj(ind);
p_val = p_val(ind);

% positive
SFC_cort2cbm_pos_cogname = SFC_cort2cbm_cogname;
SFC_cort2cbm_pos_cogname(~(p_val_adj < 0.05 & r_val > 0)) = cellstr("");
SFC_cort2cbm_pos_r_val = r_val(p_val_adj < 0.05 & r_val > 0);

% negative
SFC_cort2cbm_neg_cogname = SFC_cort2cbm_cogname;
SFC_cort2cbm_neg_cogname(~(p_val_adj < 0.05 & r_val < 0)) = cellstr("");
SFC_cort2cbm_neg_r_val = r_val(p_val_adj < 0.05 & r_val < 0);


