%% Dist matrix for removing long connection, using euclidean distance.
% same roi list as in compute_SC.m (human; HCP/CHCP share the same ROIs)
roi_list = struct('name', {'Schaefer200_Nettekoven68.2', 'Schaefer800_Nettekoven68.2', 'Schaefer200_Nettekoven128.2'}, ...
                  'cortex', {200, 800, 200}, 'noncortex', {68, 68, 128});
dist_path = '../results/dist/human';

% ROI
for r = 1: length(roi_list)
    roi = roi_list(r).name;
    roi_file = MRIread(['./rois/', roi, '.nii.gz']);

    mkdir(fullfile(dist_path, roi));

    % the number of parcels is taken from the roi list; parcels that are
    % empty in the ROI file (e.g. No. 328 of Schaefer200_Nettekoven128.2)
    % keep a NaN centroid and are zero-padded in dist afterwards
    roi_nums = roi_list(r).cortex + roi_list(r).noncortex;
    roi_center_sub = nan(roi_nums, 3);

    for i = 1: roi_nums
        [x, y, z] = ind2sub(size(roi_file.vol), find(roi_file.vol==i));

        if ~isempty(x)
            roi_center_sub(i, :) = [mean(x), mean(y), mean(z)];
        end
    end

    dist_x = repmat(roi_center_sub(:, 1), 1, size(roi_center_sub, 1)) - repmat(roi_center_sub(:, 1), 1, size(roi_center_sub, 1))';
    dist_y = repmat(roi_center_sub(:, 2), 1, size(roi_center_sub, 1)) - repmat(roi_center_sub(:, 2), 1, size(roi_center_sub, 1))';
    dist_z = repmat(roi_center_sub(:, 3), 1, size(roi_center_sub, 1)) - repmat(roi_center_sub(:, 3), 1, size(roi_center_sub, 1))';

    dist = sqrt(dist_x.^2 + dist_y.^2 + dist_z.^2);
    % dist(isnan(dist)) = 0;

    save(fullfile(dist_path, roi, 'dist.mat'), 'dist', '-v7.3');
end
