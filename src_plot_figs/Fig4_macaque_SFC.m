

%% Figure 4a: mapping macaque SFC data onto cortical surface.
addpath('./functions/cortical_mapper');
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');

cifti_file_path = '../results/SFC/macaque/group';
pic_path = '../results_figures/Figure4';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));
c_map = c_map(129:256, :);

% Macaque TVB datasets
roi = 'Schaefer200_D99v2cbm40.1';

left_surf = fullfile('./surfaces/MacaqueYerkes19_v1.2.L.inflated.32k_fs_LR.surf.gii');
right_surf = fullfile('./surfaces/MacaqueYerkes19_v1.2.R.inflated.32k_fs_LR.surf.gii');

cifti_file = fullfile(cifti_file_path, roi, 'cifti', 'SFC_REST_noGSR_cort_to_noncort_rsq.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.8],  'left_surf_path', left_surf, 'right_surf_path', right_surf);
export_fig(fullfile(pic_path, 'SFC_REST_noGSR_macaqueTVB_cort_to_noncort_rsq.png'), '-m4', '-q100');
close;

% Mountsinai P datasets
roi = 'Schaefer200_D99v2cbm40.Macaque_Yerkes19.2';

left_surf = fullfile('./surfaces/MacaqueYerkes19_v1.2.L.inflated.32k_fs_LR.surf.gii');
right_surf = fullfile('./surfaces/MacaqueYerkes19_v1.2.R.inflated.32k_fs_LR.surf.gii');

cifti_file = fullfile(cifti_file_path, roi, 'cifti', 'SFC_REST_noGSR_cort_to_noncort_rsq.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.6],  'left_surf_path', left_surf, 'right_surf_path', right_surf);
export_fig(fullfile(pic_path, 'SFC_REST_noGSR_mountsinaiP_cort_to_noncort_rsq.png'), '-m4', '-q100');
close;

% Newcastle datasets
roi = 'Schaefer200_D99v2cbm40.1.25';

left_surf = fullfile('./surfaces/MacaqueYerkes19_v1.2.L.inflated.32k_fs_LR.surf.gii');
right_surf = fullfile('./surfaces/MacaqueYerkes19_v1.2.R.inflated.32k_fs_LR.surf.gii');

cifti_file = fullfile(cifti_file_path, roi, 'cifti', 'SFC_REST_noGSR_cort_to_noncort_rsq.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.8],  'left_surf_path', left_surf, 'right_surf_path', right_surf);
export_fig(fullfile(pic_path, 'SFC_REST_noGSR_Newcastle_cort_to_noncort_rsq.png'), '-m4', '-q100');
close;

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'SFC_REST_noGSR_cort_to_noncort_rsq_colorbar.png'), '-m4', '-q100');
close


%% Figure 4a: plotting SFC on 7 network (cortex-level)
addpath('~/VDisk1/Xinyu/softwares/Violinplot-Matlab-master');
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));

SFC_path = '../results/SFC/macaque/group';
pic_path = fullfile('../results_figures/Figure4');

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
roi_name = {'Schaefer200_D99v2cbm40.1', 'Schaefer200_D99v2cbm40.Macaque_Yerkes19.2', 'Schaefer200_D99v2cbm40.1.25'};
datasets_name = {'macaqueTVB', 'mountsinaiP', 'Newcastle'};

for i = 1: length(roi_name)
    roi = roi_name{i};
    dataset = datasets_name{i};

    load(fullfile(SFC_path, roi, 'SFC_REST_noGSR_cort_to_noncort.mat'));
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
    export_fig(fullfile(pic_path, ['Yeo7network_SFC_REST_noGSR_cort_to_noncort_rsq_', dataset, '.png']), '-q100', '-m4');
    close;
    
    % % ANOVA and post-hoc HSD
    % label_ind = zeros(200, 1);
    % label_ind(contains(cort_roi.parcelslabel, 'Vis')) = 1;
    % label_ind(contains(cort_roi.parcelslabel, 'SomMot')) = 2;
    % label_ind(contains(cort_roi.parcelslabel, 'DorsAttn')) = 3;
    % label_ind(contains(cort_roi.parcelslabel, 'SalVentAttn')) = 4;
    % label_ind(contains(cort_roi.parcelslabel, 'Limbic')) = 5;
    % label_ind(contains(cort_roi.parcelslabel, 'Cont')) = 6;
    % label_ind(contains(cort_roi.parcelslabel, 'Default')) = 7;
    % 
    % [p, ~, stats] = anova1(rsq, label_ind);
    % [c, m, h, gnames] = multcompare(stats, 'CriticalValueType', 'tukey-kramer');
    % 
    % % Pair-wise t-statistics
    % t_val = [];
    % p_val = [];
    % for i = 1: 7
    %     for j = i+1: 7
    %         [~, p, ~, stats] = ttest2(rsq(label_ind==i), rsq(label_ind==j));
    %         t_val = [t_val; i, j, stats.tstat];
    %         p_val = [p_val; i, j, p];
    %     end
    % end
    % 
    % [~, ~, p_val_adj] = fdr(p_val(:, 3));
    % p_val_adj = [p_val(:, 1:2), p_val_adj];
end

%% Figure 4b: mapping macaque data onto human cortex.
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

cifti_file_path = '../results/SFC/macaque/group';
pic_path = '../results_figures/Figure4';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));
c_map = c_map(129:256, :);

% Macaque TVB datasets
roi = 'Schaefer200_D99v2cbm40.1';

cifti_file = fullfile(cifti_file_path, roi, 'cifti', 'SFC_REST_noGSR_cort_to_noncort_rsq_space-human.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.8]);
export_fig(fullfile(pic_path, 'SFC_REST_noGSR_macaqueTVB_cort_to_noncort_rsq_space-human.png'), '-m4', '-q100');
close;

% MountSinai P datasets
roi = 'Schaefer200_D99v2cbm40.Macaque_Yerkes19.2';

cifti_file = fullfile(cifti_file_path, roi, 'cifti', 'SFC_REST_noGSR_cort_to_noncort_rsq_space-human.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.6]);
export_fig(fullfile(pic_path, 'SFC_REST_noGSR_mountsinaiP_cort_to_noncort_rsq_space-human.png'), '-m4', '-q100');
close;

% Newcastle datasets
roi = 'Schaefer200_D99v2cbm40.1.25';

cifti_file = fullfile(cifti_file_path, roi, 'cifti', 'SFC_REST_noGSR_cort_to_noncort_rsq_space-human.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.8]);
export_fig(fullfile(pic_path, 'SFC_REST_noGSR_Newcastle_cort_to_noncort_rsq_space-human.png'), '-m4', '-q100');
close;

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'SFC_REST_noGSR_cort_to_noncort_rsq_colorbar_space-human.png'), '-m4', '-q100');
close;

%% Figure 4b: Correlating macaque and human SFC
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));
addpath('~/VDisk1/Xinyu/softwares/npy-matlab-master/npy-matlab');
addpath(genpath('~/VDisk1/Xinyu/softwares/ENIGMA-master/matlab'));
addpath(genpath('./cortical_mapper'));

pic_path = fullfile('../results_figures/Figure4');
mkdir(pic_path);

% load SFC
load(fullfile('../results/SFC/human/group', 'Schaefer200_Nettekoven68.2', 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));
SFC_cort2cbm_human = res_mdl.rsq(1:200);
load(fullfile('../results/SFC/macaque/group', 'Schaefer200_D99v2cbm40.1', 'SFC_REST_noGSR_cort_to_noncort.mat'));
SFC_cort2cbm_macaqueTVB = res_mdl.rsq(1:200);
load(fullfile('../results/SFC/macaque/group', 'Schaefer200_D99v2cbm40.Macaque_Yerkes19.2', 'SFC_REST_noGSR_cort_to_noncort.mat'));
SFC_cort2cbm_mountsinaiP = res_mdl.rsq(1:200);
load(fullfile('../results/SFC/macaque/group', 'Schaefer200_D99v2cbm40.1.25', 'SFC_REST_noGSR_cort_to_noncort.mat'));
SFC_cort2cbm_Newcastle = res_mdl.rsq(1:200);

for modal = {'macaqueTVB', 'Newcastle'}
    % draw scatters
    x = eval(['SFC_cort2cbm_', modal{:}, ';']);
    y = SFC_cort2cbm_human;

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
    set(gcf, 'Position', [0, 0, 800, 700]);
    set(gca, 'color', 'none'); set(gcf, 'color', 'none');
    set(gca, 'YLim', [1.05*min(y)-0.05*max(y), 1.05*max(y)-0.05*min(y)]);
    set(gca, 'XLim', [1.05*min(x)-0.05*max(x), 1.05*max(x)-0.05*min(x)]);
    set(gca, 'YTick', [0, 0.2, 0.4, 0.6])
    set(gca, 'FontSize', 30, 'FontName', 'Aptos');
    set(gca, 'LineWidth', 2);

    out_fig_path = fullfile(pic_path, ['macaque_SFC_', modal{:}, '_and_human_SFC_correlation.png']);
    export_fig(out_fig_path, '-m2', '-q100', '-silent');

    close;

end
