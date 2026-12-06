
%% Figure 1a: illustration map, vector of SFC
addpath(genpath('./cortical_mapper'));

pic_path = '../results_figures/Figure1';
mkdir(pic_path);

load('../results/SFC/human/group/Schaefer200_Nettekoven68.2/HCP_SFC/SFC_REST_cort_to_noncort.mat');
SFC_cort2cbm = res_mdl.rsq(1:200);
load('../results/SFC/human/group/Schaefer200_Nettekoven68.2/HCP_SFC/SFC_REST_noncort_to_cort.mat');
SFC_cbm2cort = res_mdl.rsq(201:268); 

c_map = slanCM(101, 256);

% SFC_cort2cbm
figure;
data =  SFC_cort2cbm(1:100);
heatmap(1, linspace(1, 100, 100), data, CellLabelColor="none", ColorLimits=[min(data), max(data)], FontName='Aptos');
colormap(c_map);
set(gcf, 'Position', [0, 0, 200, 1000]);
set(gcf, 'color', 'none');
colorbar("off");
export_fig(fullfile(pic_path, 'SFC_cort2cbm_illustration_vector.png'), '-m4', '-q100', '-silent');
close;

% SFC_cbm2cort
figure;
data =  SFC_cbm2cort(1:50);
heatmap(1, linspace(1, 50, 50), data, CellLabelColor="none", ColorLimits=[min(data), max(data)], FontName='Aptos');
colormap(c_map);
set(gcf, 'Position', [0, 0, 200, 500]);
set(gcf, 'color', 'none');
colorbar("off");
export_fig(fullfile(pic_path, 'SFC_cbm2cort_illustration_vector.png'), '-m4', '-q100', '-silent');
close;



%% Figure 1: mapping cortex-to-cerebellum and cerebellum-to-cortex SFC onto surface
addpath('~/VDisk1/Xinyu/softwares/spm12')
% initialize SPM12 first to use SUIT
addpath(genpath('./cortical_mapper'));
addpath('/usr/local/MATLAB/R2022a/toolbox/fieldtrip-20230309/external/gifti');

cifti_file_path = '../results/SFC/human/group';
pic_path = '../results_figures/Figure1';
mkdir(pic_path);
        
c_map = flip(slanCM(100, 256));
c_map = c_map(129:256, :);

% plotting files onto surface and plotting colorbars.

roi = 'Schaefer200_Nettekoven68.2';

% cortex-to-cerebellum SFC
cifti_file = fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', 'SFC_REST_cort_to_noncort_rsq.dscalar.nii');
create_combined_cortical_image(cifti_file, 'cmap', c_map, 'color_range', [0, 0.65]);
export_fig(fullfile(pic_path, 'SFC_REST_HCP_cort_to_noncort_rsq.png'), '-m4', '-q100');
close;

% cerebellum-to-cortex SFC
gifti_file = gifti(fullfile(cifti_file_path, roi, 'HCP_SFC', 'cifti', 'SFC_REST_noncort_to_cort_rsq.shape.gii'));
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
suit_plotflatmap(gifti_file.cdata, 'cmap', c_map, 'cscale', [0, 0.2]);
export_fig(fullfile(pic_path, 'SFC_REST_HCP_noncort_to_cort_rsq.png'), '-m4', '-q100');
close;

draw_colorbar(c_map);
export_fig(fullfile(pic_path, 'SFC_REST_HCP_colorbar.png'), '-q100');
close;

%% Fig 1 plotting SFC on 7 network (cortex-level)
addpath('~/VDisk1/Xinyu/softwares/Violinplot-Matlab-master');
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));

SFC_path = '../results/SFC/human/group';
pic_path = fullfile('../results_figures/Figure1');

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
roi = 'Schaefer200_Nettekoven68.2';

load(fullfile(SFC_path, roi, 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));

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
    'vertical', yeo_7net_color);
set(gca, 'XTickLabel', {'1', '2', '3', '4', '5', '6', '7'});

set(gcf, 'Position', [0, 0, 700, 600]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'YLim', [-0.1, 0.9])
export_fig(fullfile(pic_path, 'SFC_REST_HCP_cort_to_noncort_rsq_Yeo_7_network.png'), '-q100', '-m4', '-silent');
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


%% Fig 1b plotting SFC on 4 cortical hierarchy (cortex-level)
addpath('~/VDisk1/Xinyu/softwares/Violinplot-Matlab-master');
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));

SFC_path = '../results/SFC/human/group';
pic_path = fullfile('../results_figures/Figure1');

mesulam_color = [
    0.192156862745098	0.454901960784314	0.631372549019608
    0.886274509803922	0.505882352941176	0.172549019607843
    0.227450980392157	0.572549019607843	0.231372549019608
    0.749019607843137	0.243137254901961	0.243137254901961
];
        
cort_roi = ft_read_cifti('./rois/Schaefer200.dlabel.nii');
mesulam = load('./rois/mesulam_fsLR_32k.mat');
mesulam = mesulam.mesulam_c69;

mesulam_in_cort_roi = zeros(200, 1);
for i = 1: 200
    mesulam_in_cort_roi(i) = mode(mesulam(cort_roi.parcels==i));
end

roi = 'Schaefer200_Nettekoven68.2';

load(fullfile(SFC_path, roi, 'HCP_SFC', 'SFC_REST_cort_to_noncort.mat'));

rsq = res_mdl.rsq(1:200, 1);

plot_val = struct();
plot_val.Paralim = rsq(mesulam_in_cort_roi == 1);
plot_val.Hetero = rsq(mesulam_in_cort_roi == 2);
plot_val.Uni = rsq(mesulam_in_cort_roi == 3);
plot_val.Idio = rsq(mesulam_in_cort_roi == 4);

figure; hold;
draw_box_plot_seperate(plot_val, {'Paralim', 'Hetero', 'Uni', 'Idio'},...
    'vertical', mesulam_color);
set(gca, 'XTickLabel', {'1', '2', '3', '4'});

set(gcf, 'Position', [0, 0, 700, 600]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'YLim', [-0.1, 0.9])
export_fig(fullfile(pic_path, 'SFC_REST_HCP_cort_to_noncort_rsq_Mesulam_4_hierarchy.png'), '-q100', '-m4', '-silent');
close;

% ANOVA and post-hoc HSD
label_ind = mesulam_in_cort_roi;

[p, ~, stats] = anova1(rsq, label_ind);
[c, m, h, gnames] = multcompare(stats, 'CriticalValueType', 'tukey-kramer');

%% Fig 1 plotting SFC on 7 network. (cerebellum-level)
addpath('~/VDisk1/Xinyu/softwares/Violinplot-Matlab-master');
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));

SFC_path = '../results/SFC/human/group';
pic_path = fullfile('../results_figures/Figure1');

yeo_7net_color = [
    0.470588235294118	0.0705882352941177	0.525490196078431
    0.274509803921569	0.509803921568627	0.705882352941177
    0	0.462745098039216	0.0549019607843137
    0.768627450980392	0.227450980392157	0.980392156862745
    0.862745098039216	0.972549019607843	0.643137254901961
    0.901960784313726	0.580392156862745	0.133333333333333
    0.803921568627451	0.243137254901961	0.305882352941177    
];

yeo7net_noncort = MRIread('./rois/Yeo7network_noncort.nii.gz');
        
roi = 'Schaefer200_Nettekoven68.2';
roi_file = MRIread(fullfile('./rois', [roi, '.nii.gz']));
roi_existed = unique(roi_file.vol(roi_file.vol~=0));

cort_range = linspace(1, sum(roi_existed <= 200), sum(roi_existed <= 200));
noncort_range = linspace(length(cort_range) + 1, length(cort_range) + sum(roi_existed > 200), sum(roi_existed > 200));

parcel2net = zeros(length(noncort_range), 1);
for i = 1:length(noncort_range)
    major_net = mode(yeo7net_noncort.vol(roi_file.vol==roi_existed(noncort_range(i))));
    parcel2net(i) = major_net;
end 

load(fullfile(SFC_path, roi, 'HCP_SFC', 'SFC_REST_noncort_to_cort.mat'));
rsq = res_mdl.rsq(201:end); rsq(11) = [];

plot_val = struct();
plot_val.Vis = rsq(parcel2net==1);
plot_val.Mot = rsq(parcel2net==2);
plot_val.dATN = rsq(parcel2net==3);
plot_val.vATN = rsq(parcel2net==4); 
plot_val.LMB = rsq(parcel2net==5);
plot_val.FPN = rsq(parcel2net==6);
plot_val.DMN = rsq(parcel2net==7);

figure; hold
draw_box_plot_seperate(plot_val, {'Mot', 'dATN', 'vATN', 'FPN', 'DMN'},...
    'vertical', yeo_7net_color([2,3,4,6,7], :));
set(gca, 'XTickLabel', {'1', '2', '3', '4', '5'});

set(gcf, 'Position', [0, 0, 500, 550]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'YLim', [-0.08, 0.23]);
export_fig(fullfile(pic_path, 'SFC_REST_HCP_noncort_to_cort_rsq_Buckner_7_network.png'), '-q100', '-m4', '-silent');
close;

% ANOVA and post-hoc HSD
label_ind = parcel2net;
pos = parcel2net~=0 & parcel2net~=5;

[p, ~, stats] = anova1(rsq(pos), label_ind(pos));
[c, m, h, gnames] = multcompare(stats, 'CriticalValueType', 'tukey-kramer');


%% Fig 1b plotting SFC on cerebellar lobules (cerebellar-level)
addpath('~/VDisk1/Xinyu/softwares/Violinplot-Matlab-master');
addpath(genpath('./cortical_mapper'));

SFC_path = '../results/SFC/human/group';
pic_path = fullfile('../results_figures/Figure1');

anatom_color = slanCM(2, 9);

anatom_noncort = MRIread('./rois/atl-Anatom_space-MNI_dseg_merge_LR.nii.gz');
        
roi = 'Schaefer200_Nettekoven68.2';
roi_file = MRIread(fullfile('./rois', [roi, '.nii.gz']));
roi_existed = unique(roi_file.vol(roi_file.vol~=0));

cort_range = linspace(1, sum(roi_existed <= 200), sum(roi_existed <= 200));
noncort_range = linspace(length(cort_range) + 1, length(cort_range) + sum(roi_existed > 200), sum(roi_existed > 200));

parcel2net = zeros(length(noncort_range), 1);
for i = 1:length(noncort_range)
    major_net = mode(anatom_noncort.vol(roi_file.vol==roi_existed(noncort_range(i))));
    parcel2net(i) = major_net;
end 

load(fullfile(SFC_path, roi, 'HCP_SFC', 'SFC_REST_noncort_to_cort.mat'));
rsq = res_mdl.rsq(201:end); rsq(11) = [];

plot_val = struct();
plot_val.I_IV = rsq(parcel2net==1);
plot_val.V = rsq(parcel2net==2);
plot_val.VI = rsq(parcel2net==3);
plot_val.CrusI = rsq(parcel2net==4); 
plot_val.CrusII = rsq(parcel2net==5);
plot_val.VIIb = rsq(parcel2net==6);
plot_val.VIIIa = rsq(parcel2net==7);
plot_val.VIIIb = rsq(parcel2net==8);
plot_val.IX = rsq(parcel2net==9);
% plot_val.X = rsq(parcel2net==10);

figure; hold
draw_box_plot_seperate(plot_val, {'I_IV', 'V', 'VI', 'CrusI', 'CrusII', 'VIIb', 'VIIIa', 'VIIIb', 'IX'},...
    'vertical', anatom_color);
set(gca, 'XTickLabel', {'1', '2', '3', '4', '5', '6', '7', '8', '9'});

set(gcf, 'Position', [0, 0, 700, 550]);
set(gca, 'Box', 'off');
set(gca, 'FontName', 'Aptos', 'FontSize', 25);
set(gca, 'LineWidth', 2);
set(gca, 'TickLength', [0.02, 0.02]);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
set(gca, 'YLim', [-0.08, 0.23]);
export_fig(fullfile(pic_path, 'SFC_REST_HCP_noncort_to_cort_rsq_Anatom.png'), '-q100', '-m4', '-silent');
close;

% ANOVA and post-hoc HSD
label_ind = parcel2net;
pos = parcel2net~=0;

[p, ~, stats] = anova1(rsq(pos), label_ind(pos));
[c, m, h, gnames] = multcompare(stats, 'CriticalValueType', 'tukey-kramer');

