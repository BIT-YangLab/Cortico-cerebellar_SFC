
%% Figure 2b: mapping relative contribution onto cortical surface.
addpath('~/VDisk1/Xinyu/softwares/spm12');
addpath('./cortical_mapper');
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');

cifti_file_path = '../results/SFC/human/group';
pic_path = '../results_figures/SuppFigure2';
mkdir(pic_path);

pred_seq = {'Gwei', 'PLwei', 'Eucdist'};
        
c_map = flip(slanCM(100, 256));

roi = 'Schaefer200_Nettekoven68.2';

for i = 1: length(pred_seq)
    % LMG
    cifti_file = fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', ['SFC_REST_cort_to_noncort_LMG_', pred_seq{i}, '.dscalar.nii']);
    create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [-0.3, 0.3]);
    export_fig(fullfile(pic_path, ['SFC_REST_cort_to_noncort_LMG_', pred_seq{i},'.png']), '-m4', '-q100', '-silent');
    close;

    % LMG relative
    cifti_file = fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', ['SFC_REST_cort_to_noncort_LMG_rel_', pred_seq{i}, '.dscalar.nii']);
    create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [-1, 1]);
    export_fig(fullfile(pic_path, ['SFC_REST_cort_to_noncort_LMG_rel_', pred_seq{i},'.png']), '-m4', '-q100', '-silent');
    close;    

end

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'SFC_REST_cort_to_noncort_colorbar.png'), '-q100', '-silent');
close;

%% Figure 2c: mapping relative contribution onto cerebellum surface.
addpath('~/VDisk1/Xinyu/softwares/spm12');
% initialize SPM12 first to use SUIT
addpath('./cortical_mapper');
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');

cifti_file_path = '../results/SFC/human/group';
pic_path = '../results_figures/SuppFigure2';
mkdir(pic_path);

pred_seq = {'Gwei', 'PLwei', 'Eucdist'};
        
c_map = flip(slanCM(100, 256));

% plotting files onto surface and plotting colorbars.
roi = 'Schaefer200_Nettekoven68.2';

for i = 1: length(pred_seq)
    % LMG
    gifti_file = gifti(fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', ['SFC_REST_noncort_to_cort_LMG_', pred_seq{i}, '.shape.gii']));
    set(gcf, 'Position', [0, 0, 1000, 1000]);
    set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
    set(gca, 'color', 'none'); set(gcf, 'color', 'none');
    axis off;
    suit_plotflatmap(gifti_file.cdata, 'cmap', c_map, 'cscale', [-0.15, 0.15]);
    export_fig(fullfile(pic_path, ['SFC_REST_noncort_to_cort_LMG_', pred_seq{i}, '.png']), '-m4', '-q100', '-slient');
    close;    

    % LMG relative
    gifti_file = gifti(fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', ['SFC_REST_noncort_to_cort_LMG_rel_', pred_seq{i}, '.shape.gii']));
    set(gcf, 'Position', [0, 0, 1000, 1000]);
    set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
    set(gca, 'color', 'none'); set(gcf, 'color', 'none');
    axis off;
    suit_plotflatmap(gifti_file.cdata, 'cmap', c_map, 'cscale', [-1, 1]);
    export_fig(fullfile(pic_path, ['SFC_REST_noncort_to_cort_LMG_rel_', pred_seq{i}, '.png']), '-m4', '-q100', '-slient');
    close;    

end

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'SFC_REST_noncort_to_cort_colorbar.png'), '-q100', '-silent');
close;

draw_colorbar(c_map(129:256, :));
export_fig(fullfile(pic_path, 'SFC_REST_noncort_to_cort_colorbar_half.png'), '-q100', '-silent');
close;
