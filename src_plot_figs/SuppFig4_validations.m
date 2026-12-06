
%% Supp Figure 4a: Schaefer200_Nettekoven128 results.
addpath('~/VDisk1/Xinyu/softwares/spm12')
% initialize SPM12 first to use SUIT
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

cifti_file_path = '../results/SFC/human/group';
pic_path = '../results_figures/SuppFigure4';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));
c_map = c_map(129:256, :);

% plotting files onto surface and plotting colorbars.

roi = 'Schaefer200_Nettekoven128.2';

% cortex-to-cerebellum SFC
cifti_file = fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', 'SFC_REST_cort_to_noncort_rsq.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.65]);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_HCP_Schaefer200_Nettekoven128_cort_to_noncort_rsq.png'), '-m4', '-q100', '-silent');
close;

% cerebellum-to-cortex SFC
gifti_file = gifti(fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', 'SFC_REST_noncort_to_cort_rsq.shape.gii'));
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
suit_plotflatmap(gifti_file.cdata, 'cmap', c_map, 'cscale', [0, 0.2]);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_HCP_Schaefer200_Nettekoven128_noncort_to_cort_rsq.png'), '-m4', '-q100', '-silent');
close;

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_HCP_Schaefer200_Nettekoven128_colorbar.png'), '-q100', '-silent');
close;

%% Supp Figure 4a: Schaefer200_Nettekoven128 results: correlation and 7 network distribution.
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));
addpath(genpath('~/VDisk1/Xinyu/softwares/ENIGMA-master/matlab'));
addpath(genpath('./cortical_mapper'));
addpath(genpath('~/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab'));

pic_path = fullfile('../results_figures/SuppFigure4');
mkdir(pic_path);

% load SFC
load(fullfile('../results/SFC/human/group', 'Schaefer200_Nettekoven68.2', 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));
SFC_HCP_Schaefer200_Nettekoven68_cort_to_noncort = res_mdl.rsq(1:200);
load(fullfile('../results/SFC/human/group', 'Schaefer200_Nettekoven128.2', 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));
SFC_HCP_Schaefer200_Nettekoven128_cort_to_noncort = res_mdl.rsq(1:200);

% cortex-to-cerebellum SFC, compute correlations.
x = SFC_HCP_Schaefer200_Nettekoven68_cort_to_noncort;
y = SFC_HCP_Schaefer200_Nettekoven128_cort_to_noncort;

r_val = roundn(corr(x, y, 'type', 'Spearman'), -2); 
p_val = roundn(spin_test(x, y, 'parcellation_name', 'schaefer_200', 'n_rot', 1000, 'type', 'spearman'), -2); % enigma style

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

out_fig_path = fullfile(pic_path, 'Validation_SFC_REST_HCP_Schaefer200_Nettekoven128_cort_to_noncort_corr.png');
export_fig(out_fig_path, '-m2', '-q100', '-silent');
close;

%% Supp Figure 4b: Schaefer800_Nettekoven68 results.
addpath('~/VDisk1/Xinyu/softwares/spm12')
% initialize SPM12 first to use SUIT
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

cifti_file_path = '../results/SFC/human/group';
pic_path = '../results_figures/SuppFigure4';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));
c_map = c_map(129:256, :);

% plotting files onto surface and plotting colorbars.

roi = 'Schaefer800_Nettekoven68.2';

% cortex-to-cerebellum SFC
cifti_file = fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', 'SFC_REST_cort_to_noncort_rsq.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.65]);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_HCP_Schaefer800_Nettekoven68_cort_to_noncort_rsq.png'), '-m4', '-q100', '-silent');
close;

% cerebellum-to-cortex SFC
gifti_file = gifti(fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', 'SFC_REST_noncort_to_cort_rsq.shape.gii'));
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
suit_plotflatmap(gifti_file.cdata, 'cmap', c_map, 'cscale', [0, 0.2]);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_HCP_Schaefer800_Nettekoven68_noncort_to_cort_rsq.png'), '-m4', '-q100', '-silent');
close;

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_HCP_Schaefer800_Nettekoven68_colorbar.png'), '-q100', '-silent');
close;

%% Supp Figure 4b: Schaefer800_Nettekoven68 results: correlation.
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));
addpath(genpath('~/VDisk1/Xinyu/softwares/ENIGMA-master/matlab'));
addpath(genpath('./cortical_mapper'));
addpath(genpath('~/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab'));

pic_path = fullfile('../results_figures/SuppFigure4');
mkdir(pic_path);

% load SFC
load(fullfile('../results/SFC/human/group', 'Schaefer200_Nettekoven68.2', 'HCP_SFC', 'SFC_REST_noncort_to_cort.mat'));
SFC_HCP_Schaefer200_Nettekoven68_noncort_to_cort = res_mdl.rsq(201:268);
load(fullfile('../results/SFC/human/group', 'Schaefer800_Nettekoven68.2', 'HCP_SFC', 'SFC_REST_noncort_to_cort.mat'));
SFC_HCP_Schaefer800_Nettekoven68_noncort_to_cort = res_mdl.rsq(801:868);

euc_dist = load(fullfile('../results/dist/human', 'Schaefer200_Nettekoven68.2', 'dist.mat'), 'dist');
euc_dist = euc_dist.dist;
euc_dist(211, :) = []; euc_dist(:, 211) = []; % remove nan
euc_dist = 1 ./ euc_dist(201:267, 201:267);
euc_dist(eye(size(euc_dist)) == 1) = 1; % set diagonal to 1
moran_mem = compute_mem(euc_dist);

% cerebelllum-to-cortex SFC
x = SFC_HCP_Schaefer200_Nettekoven68_noncort_to_cort; x(11) = [];
y = SFC_HCP_Schaefer800_Nettekoven68_noncort_to_cort; y(11) = [];
y_rand = squeeze(moran_randomization(y, moran_mem, 1000));

r_val = corr(x, y, 'type', 'Spearman'); 
r_val_rand = corr(x, y_rand, 'type', 'Spearman');
if r_val > 0
    p_val = sum(r_val_rand > r_val) / length(r_val_rand);
else
    p_val = sum(r_val_rand < r_val) / length(r_val_rand);
end
r_val = roundn(r_val, -2);
p_val = roundn(p_val, -2);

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

out_fig_path = fullfile(pic_path, 'Validation_SFC_REST_HCP_Schaefer800_Nettekoven68_noncort_to_cort_corr.png');
export_fig(out_fig_path, '-m2', '-q100', '-silent');
close;

%% Supp Figure 4c: CHCP validation set: mapping cortex-to-cerebellum and cerebellum-to-cortex SFC onto surface
addpath('~/VDisk1/Xinyu/softwares/spm12')
% initialize SPM12 first to use SUIT
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

cifti_file_path = '../results/SFC/human/group';
pic_path = '../results_figures/SuppFigure4';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));
c_map = c_map(129:256, :);

% plotting files onto surface and plotting colorbars.

roi = 'Schaefer200_Nettekoven68.2';

% cortex-to-cerebellum SFC
cifti_file = fullfile(cifti_file_path, roi, 'CHCP_SFC', 'cifti', 'SFC_REST_cort_to_noncort_rsq.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.65]);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_CHCP_cort_to_noncort_rsq.png'), '-m4', '-q100', '-silent');
close;

% cerebellum-to-cortex SFC
gifti_file = gifti(fullfile(cifti_file_path, roi, 'CHCP_SFC', 'cifti', 'SFC_REST_noncort_to_cort_rsq.shape.gii'));
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
suit_plotflatmap(gifti_file.cdata, 'cmap', c_map, 'cscale', [0, 0.2]);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_CHCP_noncort_to_cort_rsq.png'), '-m4', '-q100', '-silent');
close;

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'Validation_SFC_REST_CHCP_colorbar.png'), '-q100', '-silent');
close;

%% Supp Figure 4c: CHCP validation set: correlation with HCP dataset.
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));
addpath(genpath('~/VDisk1/Xinyu/softwares/ENIGMA-master/matlab'));
addpath(genpath('./cortical_mapper'));
addpath(genpath('~/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab'));

pic_path = fullfile('../results_figures/SuppFigure4');
mkdir(pic_path);

% load SFC
roi = 'Schaefer200_Nettekoven68.2';

load(fullfile('../results/SFC/human/group', roi, 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));
SFC_HCP_cort_to_noncort = res_mdl.rsq(1:200);
load(fullfile('../results/SFC/human/group', roi, 'CHCP_SFC', 'SFC_REST_cort_to_noncort.mat'));
SFC_CHCP_cort_to_noncort = res_mdl.rsq(1:200);
load(fullfile('../results/SFC/human/group', roi, 'HCP_SFC', 'SFC_REST_noncort_to_cort.mat'));
SFC_HCP_noncort_to_cort = res_mdl.rsq(201:268);
load(fullfile('../results/SFC/human/group', roi, 'CHCP_SFC', 'SFC_REST_noncort_to_cort.mat'));
SFC_CHCP_noncort_to_cort = res_mdl.rsq(201:268);

euc_dist = load(fullfile('../results/dist/human', roi, 'dist.mat'), 'dist');
euc_dist = euc_dist.dist;
euc_dist(211, :) = []; euc_dist(:, 211) = []; % remove nan
euc_dist = 1 ./ euc_dist(201:267, 201:267);
euc_dist(eye(size(euc_dist)) == 1) = 1; % set diagonal to 1
moran_mem = compute_mem(euc_dist);


% cortex-to-cerebellum SFC
x = SFC_HCP_cort_to_noncort;
y = SFC_CHCP_cort_to_noncort;

r_val = roundn(corr(x, y, 'type', 'Spearman'), -2); 
p_val = roundn(spin_test(x, y, 'parcellation_name', 'schaefer_200', 'n_rot', 1000, 'type', 'spearman'), -2); % enigma style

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

out_fig_path = fullfile(pic_path, 'Validation_SFC_REST_CHCP_cort_to_noncort_corr.png');
export_fig(out_fig_path, '-m2', '-q100', '-silent');
close;


% cerebelllum-to-cortex SFC
x = SFC_HCP_noncort_to_cort; x(11) = [];
y = SFC_CHCP_noncort_to_cort; y(11) = [];
y_rand = squeeze(moran_randomization(y, moran_mem, 1000));

r_val = corr(x, y, 'type', 'Spearman'); 
r_val_rand = corr(x, y_rand, 'type', 'Spearman');
if r_val > 0
    p_val = sum(r_val_rand > r_val) / length(r_val_rand);
else
    p_val = sum(r_val_rand < r_val) / length(r_val_rand);
end
r_val = roundn(r_val, -2);
p_val = roundn(p_val, -2);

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

out_fig_path = fullfile(pic_path, 'Validation_SFC_REST_CHCP_noncort_to_cort_corr.png');
export_fig(out_fig_path, '-m2', '-q100', '-silent');
close;

