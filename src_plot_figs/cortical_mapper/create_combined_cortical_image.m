function create_combined_cortical_image(data_path, varargin)

func_path = fileparts(which("create_combined_cortical_image.m"));
addpath(fullfile(func_path, 'dependencies', 'slanCM'));
addpath(fullfile(func_path, 'dependencies', 'export_fig'));
addpath(fullfile(func_path, 'dependencies', 'other_colors'));

p = inputParser;
addParameter(p, 'left_surf_path', '', @ischar);
addParameter(p, 'right_surf_path', '', @ischar);
addParameter(p, 'color_range', [], @isnumeric);
addParameter(p, 'cmap', ROY_BIG_BL(256), @isnumeric);
% addParameter(p, 'view_style', 'horizontal', @ischar);
parse(p, varargin{:});

input_var = p.Results;

if ~exist(data_path, 'file') || ~endsWith(data_path, {'.dscalar.nii', '.dlabel.nii'})
    error('Not a valid input file path, please use CIFTI dscalar or dlabel files.');
end

if ~exist(input_var.left_surf_path, 'file') || ~endsWith(input_var.left_surf_path, '.surf.gii')
    warning('Valid left cortical surface file not found, using HCP S1200 inflated instead.')
    lh_surf = fullfile(func_path, 'surfaces', 'S1200.L.inflated_MSMAll.32k_fs_LR.surf.gii');
else
    lh_surf = input_var.left_surf_path;
end
if ~exist(input_var.right_surf_path, 'file' )|| ~endsWith(input_var.right_surf_path, '.surf.gii')
    warning('Valid right cortical surface file not found, using HCP S1200 inflated instead.')
    rh_surf = fullfile(func_path, 'surfaces', 'S1200.R.inflated_MSMAll.32k_fs_LR.surf.gii');
else
    rh_surf = input_var.right_surf_path;
end
lh_surf = gifti(lh_surf);
rh_surf = gifti(rh_surf);

% TODO: more flexible plotting style.
% view()
% switch input_var.view_style
%     case {'horizontal'}
% 
% end
        
medial_mask = load(fullfile(func_path,  'masks', 'fs_LR_32k_medial_mask.mat')); medial_mask = medial_mask.medial_mask;

data = ft_read_cifti(data_path);
data = data.dscalar(1:64984);
data(~medial_mask) = NaN;
data_lh = data(1:32492);
data_rh = data(32493:64984);

set(gcf, 'Position', [0, 0, 900, 700]);
layout = tiledlayout(2, 2);

layout.Position = [0.05, 0.05, 0.9, 0.9];

cmap = input_var.cmap;

if isempty(input_var.color_range)
    color_range = [min(data), max(data)];
    fprintf(['color_range: [', num2str(min(data)), ', ', num2str(max(data)), ']\n']);
else
    color_range = input_var.color_range;
end

nexttile(1);
plot_cortical_sheet(data_lh, 'surface', lh_surf, 'cmap', cmap, 'view_side', 'left', 'color_range', color_range);
nexttile(3);
plot_cortical_sheet(data_lh, 'surface', lh_surf, 'cmap', cmap, 'view_side', 'right', 'color_range', color_range);
nexttile(2);
plot_cortical_sheet(data_rh, 'surface', rh_surf, 'cmap', cmap, 'view_side', 'right', 'color_range', color_range);
nexttile(4);
plot_cortical_sheet(data_rh, 'surface', rh_surf, 'cmap', cmap, 'view_side', 'left', 'color_range', color_range);

layout.Padding = "tight";
layout.TileSpacing = "tight";
set(gca, 'color', 'none'); set(gcf, 'color', 'none');

end
