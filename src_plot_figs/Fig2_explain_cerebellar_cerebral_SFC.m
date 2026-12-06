
%% Figure 2 ab: mapping SFC coupling decomposition
addpath('./cortical_mapper');
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');

cifti_file_path = '../results/SFC_decompose/human/group';
pic_path = '../results_figures/Figure2';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));

roi = 'Schaefer200_Nettekoven68.2';
max_roi_num = 200;

schaefer200_roi = ft_read_cifti('./rois/Schaefer200.dlabel.nii');
cifti_template = ft_read_cifti('./rois/Schaefer200.dlabel.nii');
cifti_template = rmfield(cifti_template, {'parcels', 'parcelslabel', 'parcelsrgba'});

% ---- association / sensory 标签（S-A 轴，与原脚本一致：FC1 符号）----
fg1 = readmatrix('./rois/FC1_Schaefer200_Nettekoven68.csv');
lbl_ctx   = fg1(1:200) > 0;                 % 皮层种子标签（200×1 logical）
lbl_cb    = fg1(201:267) > 0;               % 小脑靶区标签（67×1 logical）

% cortex-to-cerebellum
res_tbl = readtable(fullfile('../results/SFC_decompose/human/group', roi, 'endpoint_modality_reduced/Step4_seed_level_edSFC_PI.csv'));

for modal = {'CC', 'CB'}
    for roi_name1 = {'asso', 'sens'}
        for roi_name2 = {'asso', 'sens'}
            if strcmp(roi_name1{:}, 'asso'), sour_modal = 'A'; else, sour_modal = 'S'; end
            if strcmp(roi_name2{:}, 'asso'), dest_modal = 'A'; else, dest_modal = 'S'; end
            
            edSFC = res_tbl(ismember(res_tbl.source_modality, sour_modal) & ismember(res_tbl.target_modality, dest_modal), :);


            data = NaN(64984, 1);
            cifti_file = fullfile(cifti_file_path, roi, 'cifti', ['SFC_decompose_REST_cort_to_noncort_', roi_name1{:}, '_to_', roi_name2{:}]);
            for j = 1: max_roi_num
                tmp_edSFC_matched = edSFC(ismember(edSFC.seed_id, j), :);
                if ~isempty(tmp_edSFC_matched)
                    data(schaefer200_roi.parcels==j) = getfield(tmp_edSFC_matched, ['edSFC_', modal{:}]);
                end
            end
            tmp_cifti_template = cifti_template;
            tmp_cifti_template.dscalar = data;
            ft_write_cifti(cifti_file, tmp_cifti_template, 'parameter', 'dscalar');
    
            % mapping cortex
            create_combined_cortical_image([cifti_file, '.dscalar.nii'], 'cmap', c_map, 'color_range', [-1, 1]);
            if strcmp(modal{:}, 'CC')
                export_fig(fullfile(pic_path, ['edSFC_REST_cort_to_cort_', roi_name1{:}, '_to_', roi_name2{:}, '.png']), '-m4', '-q100', '-silent');
            elseif strcmp(modal{:}, 'CB')
                export_fig(fullfile(pic_path, ['edSFC_REST_cort_to_noncort_', roi_name1{:}, '_to_', roi_name2{:}, '.png']), '-m4', '-q100', '-silent');
            end
            close;
        end
    end
end

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'SFC_decompose_REST_colorbar.png'), '-q100', '-silent');
close;

%% Figure 2c: Endpoint-decomposed SFC strength
addpath(genpath('./cortical_mapper'));
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');

pic_path = '../results_figures/Figure2';
mkdir(pic_path);
        
color_list = [
    255, 94, 105
    242, 170, 132
    242, 170, 132
    0, 114, 189
];
color_list = color_list ./ 255;
color_list = flip(color_list);

roi = 'Schaefer200_Nettekoven68.2';
res_tbl = readtable(fullfile('../results/SFC_decompose/human/group', roi, 'endpoint_modality_reduced/Step4_seed_level_edSFC_PI.csv'));

all_val = struct();

for modal = {'CC', 'CB'}

    plot_val = struct();
    
    data = res_tbl(ismember(res_tbl.source_modality, 'A') & ismember(res_tbl.target_modality, 'A'), :);
    plot_val.asso_asso = getfield(data, ['edSFC_', modal{:}]); all_val = setfield(all_val, [modal{:}, '_asso_asso'], plot_val.asso_asso);
    data = res_tbl(ismember(res_tbl.source_modality, 'A') & ismember(res_tbl.target_modality, 'S'), :);
    plot_val.asso_sens = getfield(data, ['edSFC_', modal{:}]); all_val = setfield(all_val, [modal{:}, '_asso_sens'], plot_val.asso_sens);
    data = res_tbl(ismember(res_tbl.source_modality, 'S') & ismember(res_tbl.target_modality, 'A'), :);
    plot_val.sens_asso = getfield(data, ['edSFC_', modal{:}]); all_val = setfield(all_val, [modal{:}, '_sens_asso'], plot_val.sens_asso);
    data = res_tbl(ismember(res_tbl.source_modality, 'S') & ismember(res_tbl.target_modality, 'S'), :);
    plot_val.sens_sens = getfield(data, ['edSFC_', modal{:}]); all_val = setfield(all_val, [modal{:}, '_sens_sens'], plot_val.sens_sens);
       
    figure; hold;
    draw_box_plot_seperate(plot_val, {'sens_sens', 'sens_asso', 'asso_sens', 'asso_asso'},...
        'horizontal', color_list);
    set(gca, 'YTickLabel', {'1', '2', '3', '4'});
    
    set(gcf, 'Position', [0, 0, 600, 500]);
    set(gca, 'Box', 'off');
    set(gca, 'FontName', 'Aptos', 'FontSize', 25);
    set(gca, 'LineWidth', 2);
    set(gca, 'TickLength', [0.02, 0.02]);
    set(gca, 'color', 'none'); set(gcf, 'color', 'none');
    set(gca, 'XLim', [-0.3, 0.9])
    
    if strcmp(modal{:}, 'CC')
        export_fig(fullfile(pic_path, 'edSFC_REST_cort_to_cort_distributions.png'), '-q100', '-m4', '-silent');
    elseif strcmp(modal{:}, 'CB')
        export_fig(fullfile(pic_path, 'edSFC_REST_cort_to_noncort_distributions.png'), '-q100', '-m4', '-silent');
    end
    close;
end

p_val = zeros(4, 1);
[~, p_val(1)] = ttest2(all_val.CC_asso_asso, all_val.CB_asso_asso);
[~, p_val(2)] = ttest2(all_val.CC_asso_sens, all_val.CB_asso_sens);
[~, p_val(3)] = ttest2(all_val.CC_asso_sens, all_val.CB_sens_asso);
[~, p_val(4)] = ttest2(all_val.CC_sens_sens, all_val.CB_sens_sens);
[~, ~, p_val_adj] = fdr(p_val);



%% Fig 2d: preference index 
addpath(genpath('./cortical_mapper'));
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');

pic_path = '../results_figures/Figure2';
mkdir(pic_path);
        
color_list = [
    255, 94, 105
    255, 197, 201
    242, 170, 132
    251, 229, 217
    242, 170, 132
    251, 229, 217
    0, 114, 189
    91, 189, 255
];
color_list = color_list ./ 255;
color_list = flip(color_list);

roi = 'Schaefer200_Nettekoven68.2';
res_tbl = readtable(fullfile('../results/SFC_decompose/human/group', roi, 'endpoint_modality_reduced/Step4_seed_level_edSFC_PI.csv'));

plot_val = struct();
for modal = {'CC', 'CB'}
    data = res_tbl(ismember(res_tbl.source_modality, 'A') & ismember(res_tbl.target_modality, 'A'), :);
    plot_val = setfield(plot_val, [modal{:}, '_asso_asso'], getfield(data, ['PI_', modal{:}]));
    data = res_tbl(ismember(res_tbl.source_modality, 'A') & ismember(res_tbl.target_modality, 'S'), :);
    plot_val = setfield(plot_val, [modal{:}, '_asso_sens'], getfield(data, ['PI_', modal{:}]));
    data = res_tbl(ismember(res_tbl.source_modality, 'S') & ismember(res_tbl.target_modality, 'A'), :);
    plot_val = setfield(plot_val, [modal{:}, '_sens_asso'], getfield(data, ['PI_', modal{:}]));
    data = res_tbl(ismember(res_tbl.source_modality, 'S') & ismember(res_tbl.target_modality, 'S'), :);
    plot_val = setfield(plot_val, [modal{:}, '_sens_sens'], getfield(data, ['PI_', modal{:}]));
end

figure; hold;
draw_box_plot_seperate(plot_val, {'CC_sens_sens', 'CB_sens_sens', 'CC_sens_asso', 'CB_sens_asso', 'CC_asso_sens', 'CB_asso_sens', 'CC_asso_asso', 'CB_asso_asso'},...
    'horizontal', color_list);

set(gca, 'YTick', [0.75, 1.75, 2.75, 3.75]);
set(gca, 'YTickLabel', {'1', '2', '3', '4'});
set(gca, 'XTick', [-0.5, -0.25, 0, 0.25, 0.5]);

set(gcf, 'Position', [0, 0, 600, 650]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [-0.58, 0.58])

export_fig(fullfile(pic_path, 'Preference_index_REST_distributions.png'), '-q100', '-m4', '-silent');
close;

p_val = zeros(4, 1);
t_val = zeros(4, 1);
[~, p_val(1), ~, stat] = ttest(plot_val.CC_asso_asso, plot_val.CB_asso_asso); t_val(1) = stat.tstat;
[~, p_val(2), ~, stat] = ttest(plot_val.CC_asso_sens, plot_val.CB_asso_sens); t_val(2) = stat.tstat;
[~, p_val(3), ~, stat] = ttest(plot_val.CC_sens_asso, plot_val.CB_sens_asso); t_val(3) = stat.tstat;
[~, p_val(4), ~, stat] = ttest(plot_val.CC_sens_sens, plot_val.CB_sens_sens); t_val(4) = stat.tstat;
[~, ~, p_val_adj] = fdr(p_val);
