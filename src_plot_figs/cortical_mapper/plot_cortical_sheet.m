function plot_cortical_sheet(data, varargin)
%PLOT_CORTICAL_SHEET Summary of this function goes here
%   Detailed explanation goes here

p = inputParser;
addParameter(p, 'surface', '', @(surf_var)isa(surf_var, 'gifti'));
% addParameter(p, 'label_text', "", @ischar);
% addParameter(p, 'background', 'none', @ischar);
addParameter(p, 'color_range', [min(data) max(data)], @isnumeric);
addParameter(p, 'cmap', hot, @isnumeric);
addParameter(p, 'view_side', 'left', @ischar);
parse(p, varargin{:});

input_var = p.Results;

if strcmp(input_var.surface, '')
    error('Please specify a cortical surface.');
end

switch input_var.view_side
    case {'left', 'l', 'L'}
        view_angle = 270;
    case {'right', 'r', 'R'}
        view_angle = 90;
    case {'anterior', 'A', 'a'}
        view_angle = 180;
    case {'posterior', 'p', 'P'}
        view_angle = 0;
    otherwise
        error('Please specify a correct view direction. alternative: left, right, anterior, posterior.');
end

surf = input_var.surface;

% a = axes('position',[0, 0, 1, 1]);

% deal with color range
data(data < input_var.color_range(1)) = input_var.color_range(1);
data(data > input_var.color_range(2)) = input_var.color_range(2);

data = (data - input_var.color_range(1)) / (input_var.color_range(2) - input_var.color_range(1));
data = floor((size(input_var.cmap, 1) - 1) * data) + 1;
data_colors = zeros(size(data, 1), 3);
for i = 1: size(data, 1)
    if isnan(data(i))
        data_colors(i, :) = [0.7, 0.7, 0.7];
    else
        data_colors(i, :) = input_var.cmap(data(i), :);
    end
end

% plot figure
h = trisurf(surf.faces, surf.vertices(:, 1), surf.vertices(:, 2), surf.vertices(:, 3), 'EdgeColor', 'none');
h.FaceVertexCData = data_colors;
view(view_angle, 0);
daspect([1 1 1]); 
axis tight; 
camlight('headlight', 'infinite'); axis off; lighting gouraud; shading interp;
material([0.33, 0.56, 0.1, 0.1]);

% set(gca, 'InnerPosition', [0, 0, 1, 1]);
% set(gca, 'Colormap', input_var.cmap);

end

