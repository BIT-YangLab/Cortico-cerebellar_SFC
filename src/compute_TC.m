addpath('./functions');

for dataset = {'CHCP'}
    fprintf(['Processing dataset: ', dataset{:}, '...\n']);

    if dataset{:} == "HCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68.mat');
        data_path = '/home/xinyu/VDisk4/Xinyu/datasets_tmp/HCP_nifti_data_rsfmri_all';
        task_list = {'REST1_LR', 'REST1_RL', 'REST2_LR', 'REST2_RL'};
        roi_list = {'Schaefer200_Nettekoven68.2', 'Schaefer800_Nettekoven68.2', 'Schaefer200_Nettekoven128.2'};
    elseif dataset{:} == "CHCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68_CHCP.mat');
        data_path = '/home/xinyu/VDisk4/Xinyu/datasets_tmp/CHCP_nifti_data_rsfmri_all';
        task_list = {'REST1_AP', 'REST1_PA', 'REST2_AP', 'REST2_PA'};
        roi_list = {'Schaefer200_Nettekoven68.2'};
    end

    subject_list = char(config.subj_list);

    % Computation
    TC_path = config.TC_path;

    % Pre-load ROI masks (identical across subjects, so load only once)
    n_roi = length(roi_list);
    roi_all_cell = cell(1, n_roi);
    roi_mask_cell = cell(1, n_roi);
    roi_nums_vec = zeros(1, n_roi);
    dim_frame = [];
    for r = 1: n_roi
        roi_vol = MRIread(fullfile('./rois', [roi_list{r}, '.nii.gz']));
        roi_vol = roi_vol.vol(:);
        roi_all_cell{r} = roi_vol;
        roi_mask_cell{r} = roi_vol ~= 0;
        roi_nums_vec(r) = max(roi_vol);
        dim_frame = length(roi_vol);
    end

    for i = 1: size(subject_list, 1)
        disp(['Processing: ' num2str(i) '/' num2str(size(subject_list, 1)) ' subjects...'])

        parfor j = 1: length(task_list)
            fmri_path = fullfile(data_path, subject_list(i, :), ['rfMRI_', task_list{j}, '_hp2000_clean.nii.gz']);
            if exist(fmri_path, 'file')
                % read the fMRI data only once per (subject, task)
                indiv_timecourse = MRIread(fmri_path);
                indiv_timecourse = reshape(indiv_timecourse.vol, dim_frame, []);

                % extract time courses for each ROI from the same loaded data
                for r = 1: n_roi
                    roi_all = roi_all_cell{r};
                    roi_mask = roi_mask_cell{r};
                    roi_nums = roi_nums_vec(r);
                    roi = char(roi_list{r});

                    tc_vox = indiv_timecourse(roi_mask, :);
                    tc_vox = zscore(tc_vox, 0, 2);

                    TC = zeros(roi_nums, size(tc_vox, 2));
                    for k = 1: roi_nums
                        TC(k, :) = mean(tc_vox(roi_all(roi_mask)==k, :), 1);
                    end

                    mkdir(fullfile(TC_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)]));
                    save_file_spmd(fullfile(TC_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)], ['indiv_TC_', task_list{j}, '.mat']), TC, 'TC');
                end
            end
        end

        fprintf(['finish indiv ', dataset{:}, '_', subject_list(i, :), '\n']);
    end
end
