%% Supp Figure 1a plotting cerebellar-cerebral connection matrix.
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab'));
addpath(genpath('~/VDisk1/Xinyu/plot_fig_subcortex'));
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));
addpath(genpath('../src/functions/fcn'));

pic_path = '../results_figures/SuppFigure1';

roi = 'Schaefer200_Nettekoven68.2';

FC = load(fullfile('../results/FC', 'human/group', roi, 'HCP_group_FC_REST.mat'));
FC = FC.group_FC; FC(211, :) = []; FC(:, 211) = [];
SC = load(fullfile('../results/SC', 'human/group', roi, 'HCP_group_SC.mat'));
SC = SC.group_SC; SC(211, :) = []; SC(:, 211) = [];
Euc = load(fullfile('../results/dist/human', roi, 'dist.mat'));
Euc = Euc.dist; Euc(211, :) = []; Euc(:, 211) = [];

Commun = communicability_wei(SC);
PL = distance_wei_floyd(SC, 'inv');

figure;
imshow(FC, [0, 1]);
c_map = flip(slanCM(101, 100));
colormap(c_map);
set(gcf, 'Position', [0, 0, 700, 700]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
export_fig(fullfile(pic_path, 'Matrix_FC_Schaefer200_Nettekoven68.png'), '-q100', '-m4', '-silent');
close;

figure;
imshow(SC, [0, 0.1]);
% imshow(SC, [0, 9]);
c_map = flip(slanCM(101, 100));
colormap(c_map);
set(gcf, 'Position', [0, 0, 700, 700]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
export_fig(fullfile(pic_path, 'Matrix_SC_Schaefer200_Nettekoven68.png'), '-q100', '-m4', '-silent');
close;

figure;
imshow(Commun, [0, 0.05]);
c_map = flip(slanCM(101, 100));
colormap(c_map);
set(gcf, 'Position', [0, 0, 700, 700]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
export_fig(fullfile(pic_path, 'Matrix_Communicability_Schaefer200_Nettekoven68.png'), '-q100', '-m4', '-silent');
close;

figure;
imshow(PL, [0, 50]);
% imshow(PL, [0, 0.8]);
c_map = flip(slanCM(101, 100));
colormap(c_map);
set(gcf, 'Position', [0, 0, 700, 700]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
export_fig(fullfile(pic_path, 'Matrix_Path_length_Schaefer200_Nettekoven68.png'), '-q100', '-m4', '-silent');
close;

figure;
imshow(Euc, [0, 100]);
c_map = flip(slanCM(101, 100));
colormap(c_map);
set(gcf, 'Position', [0, 0, 700, 700]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
export_fig(fullfile(pic_path, 'Matrix_Euclidean_dist_Schaefer200_Nettekoven68.png'), '-q100', '-m4', '-silent');
close;


draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'Matrix_colorbar.png'), '-m4', '-q100');
close

%% Supp Figure 1a: group-level FC/predictors distributions
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab'));
addpath(genpath('~/VDisk1/Xinyu/plot_fig_subcortex'));
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));
addpath(genpath('../src/functions/fcn'));

pic_path = '../results_figures/SuppFigure1';
mkdir(pic_path);

roi = 'Schaefer200_Nettekoven68.2';

FC = load(fullfile('../results/FC', 'human/group', roi, 'HCP_group_FC_REST.mat'));
FC = FC.group_FC; FC(211, :) = []; FC(:, 211) = [];
SC = load(fullfile('../results/SC', 'human/group', roi, 'HCP_group_SC.mat'));
SC = SC.group_SC; SC(211, :) = []; SC(:, 211) = [];
Euc = load(fullfile('../results/dist/human', roi, 'dist.mat'));
Euc = Euc.dist; Euc(211, :) = []; Euc(:, 211) = [];

Commun = communicability_wei(SC);
PL = distance_wei_floyd(SC, 'inv');

mask_all = triu(true(267), 1);
mask_within_cortex = false(267); mask_within_cortex(1:200, 1:200) = mask_all(1:200, 1:200);
mask_cortex_to_cbm = false(267); mask_cortex_to_cbm(1:200, 201:267) = mask_all(1:200, 201:267);
mask_within_cbm = false(267); mask_within_cbm(201:267, 201:267) = mask_all(201:267, 201:267);

distrib_color = [
    142, 217, 115;
    255, 94, 105;
    0, 114, 189;
    ];
distrib_color = distrib_color ./ 255;

% FC distribution
plot_val = struct();
plot_val.within_cortex = FC(mask_within_cortex);
plot_val.cortex_to_cbm = FC(mask_cortex_to_cbm);
plot_val.within_cbm = FC(mask_within_cbm);

figure; hold;
draw_violin_plot(plot_val, {'within_cortex', 'cortex_to_cbm', 'within_cbm'},...
    'horizontal', distrib_color, 0.2);
set(gca, 'YTickLabel', {'', '', ''});
set(gcf, 'Position', [0, 0, 700, 500]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [-0.3, 1.1]);
set(gca, 'YLim', [0, 2])
export_fig(fullfile(pic_path, 'Matrix_FC_distribution.png'), '-q100', '-m4', '-silent');
close;

% SC distribution
plot_val = struct();
plot_val.within_cortex = SC(mask_within_cortex);
plot_val.cortex_to_cbm = SC(mask_cortex_to_cbm);
plot_val.within_cbm = SC(mask_within_cbm);

figure; hold;
draw_violin_plot(plot_val, {'within_cortex', 'cortex_to_cbm', 'within_cbm'},...
    'horizontal', distrib_color, 0.006);
% draw_violin_plot(plot_val, {'within_cortex', 'cortex_to_cbm', 'within_cbm'},...
%     'horizontal', distrib_color, 0.5);
set(gca, 'YTickLabel', {'', '', ''});
set(gcf, 'Position', [0, 0, 700, 500]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [-0.04, 0.18]);
% set(gca, 'XLim', [-1, 7]);
set(gca, 'YLim', [0, 2])
export_fig(fullfile(pic_path, 'Matrix_SC_distribution.png'), '-q100', '-m4', '-silent');
close;


% Commun distribution
plot_val = struct();
plot_val.within_cortex = Commun(mask_within_cortex);
plot_val.cortex_to_cbm = Commun(mask_cortex_to_cbm);
plot_val.within_cbm = Commun(mask_within_cbm);

figure; hold;
draw_violin_plot(plot_val, {'within_cortex', 'cortex_to_cbm', 'within_cbm'},...
    'horizontal', distrib_color, 0.0008);
% draw_violin_plot(plot_val, {'within_cortex', 'cortex_to_cbm', 'within_cbm'},...
%     'horizontal', distrib_color, 0.004);
set(gca, 'YTickLabel', {'', '', ''});
set(gcf, 'Position', [0, 0, 700, 500]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [-0.01, 0.04]);
set(gca, 'YLim', [0, 2])
export_fig(fullfile(pic_path, 'Matrix_Communicability_distribution.png'), '-q100', '-m4', '-silent');
close;

% PL distribution
plot_val = struct();
plot_val.within_cortex = PL(mask_within_cortex);
plot_val.cortex_to_cbm = PL(mask_cortex_to_cbm);
plot_val.within_cbm = PL(mask_within_cbm);

figure; hold;
draw_violin_plot(plot_val, {'within_cortex', 'cortex_to_cbm', 'within_cbm'},...
    'horizontal', distrib_color, 4);
% draw_violin_plot(plot_val, {'within_cortex', 'cortex_to_cbm', 'within_cbm'},...
%     'horizontal', distrib_color, 0.1);
set(gca, 'YTickLabel', {'', '', ''});
set(gcf, 'Position', [0, 0, 700, 650]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [-10, 60]);
% set(gca, 'XLim', [-0.1, 0.9]);
set(gca, 'YLim', [0, 2])
export_fig(fullfile(pic_path, 'Matrix_Path_length_distribution.png'), '-q100', '-m4', '-silent');
close;

% Euclidean dist distribution
plot_val = struct();
plot_val.within_cortex = Euc(mask_within_cortex);
plot_val.cortex_to_cbm = Euc(mask_cortex_to_cbm);
plot_val.within_cbm = Euc(mask_within_cbm);

figure; hold;
draw_violin_plot(plot_val, {'within_cortex', 'cortex_to_cbm', 'within_cbm'},...
    'horizontal', distrib_color, 20);
set(gca, 'YTickLabel', {'', '', ''});
set(gcf, 'Position', [0, 0, 700, 500]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'XLim', [-10, 90]);
set(gca, 'YLim', [0, 2])
export_fig(fullfile(pic_path, 'Matrix_Euclidean_dist_distribution.png'), '-q100', '-m4', '-silent');
close;

