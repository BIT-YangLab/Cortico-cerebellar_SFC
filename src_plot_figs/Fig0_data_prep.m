%% Fig 0 Mapping cerebellar 7 network
addpath('~/VDisk1/Xinyu/softwares/spm12');
% NOTE: initialize SPM12 first to use SUIT
addpath('~/VDisk1/Xinyu/softwares/Violinplot-Matlab-master');
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));

SFC_path = '../results/SFC/human/group';
pic_path = fullfile('../results_figures/Figure0');
mkdir(pic_path);

yeo_7net_color = [
    0.470588235294118	0.0705882352941177	0.525490196078431
    0.274509803921569	0.509803921568627	0.705882352941177
    0	0.462745098039216	0.0549019607843137
    0.768627450980392	0.227450980392157	0.980392156862745
    0.862745098039216	0.972549019607843	0.643137254901961
    0.901960784313726	0.580392156862745	0.133333333333333
    0.803921568627451	0.243137254901961	0.305882352941177    
];

yeo7net_cbm = gifti('./rois/atl-Buckner7_dseg.label.gii');
Nettekoven_ROI_gifti = gifti('./rois/Nettekoven68.label.gii');

result_map = NaN(size(Nettekoven_ROI_gifti.cdata));
freq_map = NaN(size(Nettekoven_ROI_gifti.cdata));
for i = 1: max(Nettekoven_ROI_gifti.cdata(:))
    [M, F] = mode(yeo7net_cbm.cdata(Nettekoven_ROI_gifti.cdata==i));
    result_map(Nettekoven_ROI_gifti.cdata==i) = M;
    freq_map(Nettekoven_ROI_gifti.cdata==i) = F./length(yeo7net_cbm.cdata(Nettekoven_ROI_gifti.cdata==i));
end

figure;
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
suit_plotflatmap(result_map, 'cmap', yeo_7net_color, 'cscale', [1, 7]);
export_fig(fullfile(pic_path, 'cerebellum_7_net.png'), '-m4', '-q100');
close;

figure;
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
suit_plotflatmap(freq_map, 'cmap', hot);
export_fig(fullfile(pic_path, 'cerebellum_7_net_confidence.png'), '-m4', '-q100');
close;

%% Fig 0 Mapping cerebellar anatomical parcellation
addpath('~/VDisk1/Xinyu/softwares/spm12');
% NOTE: initialize SPM12 first to use SUIT
addpath('~/VDisk1/Xinyu/softwares/Violinplot-Matlab-master');
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/export_fig-3.38'));

SFC_path = '../results/SFC/human/group';
pic_path = fullfile('../results_figures/Figure0');
mkdir(pic_path);

anatom_color = slanCM(2, 9);

anatom_cbm = MRIread('./rois/atl-Anatom_space-MNI_dseg_merge_LR.nii.gz');
        
roi = 'Schaefer200_Nettekoven68.2';
roi_file = MRIread(fullfile('./rois', [roi, '.nii.gz']));
roi_existed = unique(roi_file.vol(roi_file.vol~=0));

cort_range = linspace(1, sum(roi_existed <= 200), sum(roi_existed <= 200));
noncort_range = linspace(length(cort_range) + 1, length(cort_range) + sum(roi_existed > 200), sum(roi_existed > 200));

Nettekoven_ROI_gifti = gifti('./rois/Nettekoven68.label.gii');

parcel2net = zeros(length(noncort_range), 1);
result_map = NaN(size(Nettekoven_ROI_gifti.cdata));
for i = 1:length(noncort_range)
    major_net = mode(anatom_cbm.vol(roi_file.vol==roi_existed(noncort_range(i))));
    parcel2net(i) = major_net;
    result_map(Nettekoven_ROI_gifti.cdata==roi_existed(noncort_range(i))-200) = major_net; 
end

figure;
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
suit_plotflatmap(result_map, 'cmap', anatom_color);
export_fig(fullfile(pic_path, 'cerebellum_anatom_parc.png'), '-m4', '-q100');
close;


%% Fig 0 Mesulam et al. 4 cortical hierarchy mapping onto cortical surface
addpath('~/VDisk1/Xinyu/softwares/cifti-matlab-2.1.0/');

template = cifti_read('./rois/Schaefer200.dlabel.nii');

mesulam_color = [
    0.192156862745098	0.454901960784314	0.631372549019608   1
    0.886274509803922	0.505882352941176	0.172549019607843   1
    0.227450980392157	0.572549019607843	0.231372549019608   1
    0.749019607843137	0.243137254901961	0.243137254901961   1
];

mesulam_name = {'Paralim', 'Hetero', 'Uni', 'Idio'};

mesulam = load('./rois/mesulam_fsLR_32k.mat');
mesulam = mesulam.mesulam_c69;

counter = ones(4, 1);

for i = 1: 200
    mesulam_i = mode(mesulam(template.cdata==i));
    template.diminfo{2}.maps.table(i+1).name = [mesulam_name{mesulam_i}, '_', num2str(counter(mesulam_i))];
    template.diminfo{2}.maps.table(i+1).rgba = mesulam_color(mesulam_i, :)';

    counter(mesulam_i) = counter(mesulam_i) + 1;
end

cifti_write(template, './rois/Mesulam_4_hierarchy.dlabel.nii');

%% Figure 0: cortical functional gradients, separate into S-A axis
addpath('~/VDisk1/Xinyu/softwares/cifti-matlab-2.1.0/');
addpath('./cortical_mapper');

pic_path = '../results_figures/Figure0';
mkdir(pic_path);

fg1 = readmatrix('./rois/fc_grad_schaefer200.csv');

% sensory
template = ft_read_cifti('./rois/Schaefer200.dlabel.nii');
data = nan(size(template.parcels));
rmfield(template, {'parcelslabel', 'parcelsrgba', 'parcels'});

for i = 1: 200
    data(template.parcels==i) = fg1(i);
end
data(data > 0) = nan; data(data < 0) = 1;
template.dscalar = data;
ft_write_cifti('./rois/cortical_sensory', template, 'parameter', 'dscalar');

c_map = [
    0, 0, 0
    0, 114, 189
];
c_map = c_map ./ 255;

create_combined_cortical_image('./rois/cortical_sensory.dscalar.nii', 'cmap', c_map, 'color_range', [0, 1]);
export_fig(fullfile(pic_path, 'cortical_sensory.png'), '-m4', '-q100');
close;

% association
template = ft_read_cifti('./rois/Schaefer200.dlabel.nii');
data = nan(size(template.parcels));
rmfield(template, {'parcelslabel', 'parcelsrgba', 'parcels'});

for i = 1: 200
    data(template.parcels==i) = fg1(i);
end
data(data < 0) = nan; data(data > 0) = 1;
template.dscalar = data;
ft_write_cifti('./rois/cortical_association', template, 'parameter', 'dscalar');

c_map = [
    0, 0, 0
    255, 94, 105
];
c_map = c_map ./ 255;

create_combined_cortical_image('./rois/cortical_association.dscalar.nii', 'cmap', c_map, 'color_range', [0, 1]);
export_fig(fullfile(pic_path, 'cortical_association.png'), '-m4', '-q100');
close;

%% Figure 0: cerebellar functional gradients, separate into S-A axis.
addpath('~/VDisk1/Xinyu/softwares/spm12');
% NOTE: initialize SPM12 first to use SUIT
addpath('./cortical_mapper');
addpath('~/VDisk1/Xinyu/plot_fig_subcortex/dependencies/slanCM');

pic_path = '../results_figures/Figure0';
mkdir(pic_path);

SAaxis = MRIread('./rois/Guell_cerebellum_gradient1.nii.gz');
        
roi = 'Schaefer200_Nettekoven68.2';
roi_file = MRIread(fullfile('./rois', [roi, '.nii.gz']));
roi_existed = unique(roi_file.vol(roi_file.vol~=0));
roi_flat = gifti(fullfile('./rois/Nettekoven68.label.gii'));

cort_range = linspace(1, sum(roi_existed <= 200), sum(roi_existed <= 200));
noncort_range = linspace(length(cort_range) + 1, length(cort_range) + sum(roi_existed > 200), sum(roi_existed > 200));

grad_data = nan(size(roi_flat.cdata));
parcel2net = nan(length(noncort_range), 1);
for i = 1:length(noncort_range)
    mean_grad = mean(SAaxis.vol(roi_file.vol==roi_existed(noncort_range(i))));
    parcel2net(i) = mean_grad;
    grad_data(roi_flat.cdata==i) = mean_grad;
end 

% flip negative data for visualization.
sens_data = -grad_data; sens_data(sens_data < 0) = nan; sens_data(sens_data > 0) = 0.75; 
asso_data = grad_data; asso_data(asso_data < 0) = nan; asso_data(asso_data > 0) = 0.75;

% sensory
figure;
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
c_map = [
    0, 0, 0
    0, 114, 189
];
c_map = c_map ./ 255;
suit_plotflatmap(sens_data, 'cmap', c_map, 'border', [], 'cscale', [0, 1], 'undermap', [0.85, 0.85, 0.85]);
export_fig(fullfile(pic_path, 'Cerebellar_sensory.png'), '-m4', '-q100');
close;

% association
figure;
set(gcf, 'Position', [0, 0, 1000, 1000]);
set(gca, 'xticklabel', []); set(gca, 'yticklabel', []); set(gca, 'zticklabel', []);
set(gca, 'color', 'none'); set(gcf, 'color', 'none');
axis off;
c_map = [
    0, 0, 0
    255, 94, 105
];
c_map = c_map ./ 255;
suit_plotflatmap(asso_data, 'cmap', c_map, 'border', [],  'cscale', [0, 1], 'undermap', [0.85, 0.85, 0.85]);
export_fig(fullfile(pic_path, 'Cerebellar_association.png'), '-m4', '-q100');
close;
