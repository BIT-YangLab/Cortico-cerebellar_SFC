
%% Supp Figure 3: visualize some split half results
addpath('~/VDisk1/Xinyu/softwares/spm12')
% initialize SPM12 first to use SUIT
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

cifti_file_path = '../results/SFC/human/split_half';
pic_path = '../results_figures/SuppFigure3';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));
c_map = c_map(129:256, :);

roi = 'Schaefer200_Nettekoven68.2';

for n = [2, 4, 8]
    for half = 1: 2
        % cortex-to-cerebellum SFC split half
        cifti_file = fullfile(cifti_file_path, roi, 'cifti', ['split_', num2str(half), '_run_', num2str(n), '_SFC_REST_cort_to_noncort_rsq.dscalar.nii']);
        create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.65]);
        export_fig(fullfile(pic_path, ['split_', num2str(half), '_run_', num2str(n), '_SFC_REST_cort_to_noncort_rsq.png']), '-m4', '-q100');
        close;

        % cerebellum-to-cortex SFC split half
        gifti_file = gifti(fullfile(cifti_file_path, roi, 'cifti', ['split_', num2str(half), '_run_', num2str(n), '_SFC_REST_noncort_to_cort_rsq.shape.gii']));
        set(gcf, 'Position', [0, 0, 1000, 1000]);
        set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
        set(gca, 'color', 'none'); set(gcf, 'color', 'none');
        axis off;
        suit_plotflatmap(gifti_file.cdata, 'cmap', c_map, 'cscale', [0, 0.2]);
        export_fig(fullfile(pic_path, ['split_', num2str(half), '_run_', num2str(n), '_SFC_REST_noncort_to_cort_rsq.png']), '-m4', '-q100');
        close;
    end
end

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'split_half_SFC_REST_rsq_colorbar.png'), '-q100', '-silent');
close;

%% Supp Figure 3: Split-half corr between two halves and main result
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

corr_cort_to_noncort_split1_split2 = zeros(100, 1);
corr_noncort_to_cort_split1_split2 = zeros(100, 1);

for n = 1: 100
    data1 = load(fullfile('../results/SFC/human/split_half/Schaefer200_Nettekoven68.2', ['split_1_run_', num2str(n), '_SFC_REST_cort_to_noncort.mat']));
    data2 = load(fullfile('../results/SFC/human/split_half/Schaefer200_Nettekoven68.2', ['split_2_run_', num2str(n), '_SFC_REST_cort_to_noncort.mat']));
    corr_cort_to_noncort_split1_split2(n, 1) = corr(data1.res_mdl.rsq(1:200), data2.res_mdl.rsq(1:200), 'Type', 'Spearman');

    data1 = load(fullfile('../results/SFC/human/split_half/Schaefer200_Nettekoven68.2', ['split_1_run_', num2str(n), '_SFC_REST_noncort_to_cort.mat']));
    data2 = load(fullfile('../results/SFC/human/split_half/Schaefer200_Nettekoven68.2', ['split_2_run_', num2str(n), '_SFC_REST_noncort_to_cort.mat']));
    corr_noncort_to_cort_split1_split2(n, 1) = corr(data1.res_mdl.rsq(201:267), data2.res_mdl.rsq(201:267), 'Type', 'Spearman');
end

plot_val = struct();
plot_val.cort_to_noncort = corr_cort_to_noncort_split1_split2;
plot_val.noncort_to_cort = corr_noncort_to_cort_split1_split2;

color_list = [
    0.996078431372549	0.850980392156863	0.690196078431373
    0.984313725490196	0.505882352941176	0.450980392156863
];

pic_path = fullfile('../results_figures/SuppFigure3');
mkdir(fullfile(pic_path));

figure; hold;
draw_box_plot_seperate(plot_val, {'noncort_to_cort', 'cort_to_noncort'},...
    'horizontal', color_list);
set(gca, 'YTickLabel', {'', ''});

set(gcf, 'Position', [0, 0, 600, 350]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [0.96, 1.005])
export_fig(fullfile(pic_path, 'split_half_corr_rsq.png'), '-q100', '-m4', '-silent');
close;

%% Supp Figure 3: Split-half stability
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

main_result_SFC_cort_to_noncort = load('../results/SFC/human/group/Schaefer200_Nettekoven68.2/HCP_SFC/SFC_REST_cort_to_noncort.mat');
main_result_SFC_noncort_to_cort = load('../results/SFC/human/group/Schaefer200_Nettekoven68.2/HCP_SFC/SFC_REST_noncort_to_cort.mat');

corr_cort_to_noncort_split1_split2 = zeros(200, 1);
corr_noncort_to_cort_split1_split2 = zeros(200, 1);

for n = 1: 100
    data1 = load(fullfile('../results/SFC/human/split_half/Schaefer200_Nettekoven68.2', ['split_1_run_', num2str(n), '_SFC_REST_cort_to_noncort.mat']));
    data2 = load(fullfile('../results/SFC/human/split_half/Schaefer200_Nettekoven68.2', ['split_2_run_', num2str(n), '_SFC_REST_cort_to_noncort.mat']));
    corr_cort_to_noncort_split1_split2((n-1)*2+1, 1) = corr(main_result_SFC_cort_to_noncort.res_mdl.rsq(1:200), data1.res_mdl.rsq(1:200), 'Type', 'Spearman');
    corr_cort_to_noncort_split1_split2((n-1)*2+2, 1) = corr(main_result_SFC_cort_to_noncort.res_mdl.rsq(1:200), data2.res_mdl.rsq(1:200), 'Type', 'Spearman');

    data1 = load(fullfile('../results/SFC/human/split_half/Schaefer200_Nettekoven68.2', ['split_1_run_', num2str(n), '_SFC_REST_noncort_to_cort.mat']));
    data2 = load(fullfile('../results/SFC/human/split_half/Schaefer200_Nettekoven68.2', ['split_2_run_', num2str(n), '_SFC_REST_noncort_to_cort.mat']));
    corr_noncort_to_cort_split1_split2((n-1)*2+1, 1) = corr(main_result_SFC_noncort_to_cort.res_mdl.rsq(201:267), data1.res_mdl.rsq(201:267), 'Type', 'Spearman');
    corr_noncort_to_cort_split1_split2((n-1)*2+2, 1) = corr(main_result_SFC_noncort_to_cort.res_mdl.rsq(201:267), data2.res_mdl.rsq(201:267), 'Type', 'Spearman');
end

plot_val = struct();
plot_val.cort_to_noncort = corr_cort_to_noncort_split1_split2;
plot_val.noncort_to_cort = corr_noncort_to_cort_split1_split2;

color_list = [
    0.996078431372549	0.850980392156863	0.690196078431373
    0.984313725490196	0.505882352941176	0.450980392156863
];

pic_path = fullfile('../results_figures/SuppFigure3');
mkdir(fullfile(pic_path));

figure; hold;
draw_box_plot_seperate(plot_val, {'noncort_to_cort', 'cort_to_noncort'},...
    'horizontal', color_list);
set(gca, 'YTickLabel', {'', ''});

set(gcf, 'Position', [0, 0, 600, 350]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [0.78, 1.02])
export_fig(fullfile(pic_path, 'split_half_stability_corr_rsq.png'), '-q100', '-m4', '-silent');
close;

