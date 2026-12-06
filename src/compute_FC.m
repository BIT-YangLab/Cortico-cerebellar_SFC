%% 1.1. compute individual roi-wise FC for human
addpath('./functions');

for dataset = {'HCP', 'CHCP'}
    fprintf(['Processing dataset: ', dataset{:}, '...\n']);

    if dataset{:} == "HCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68.mat');
        task_list = {'REST'};
        roi_list = {'Schaefer200_Nettekoven68.2', 'Schaefer800_Nettekoven68.2', 'Schaefer200_Nettekoven128.2'};
    elseif dataset{:} == "CHCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68_CHCP.mat');
        task_list = {'REST'};
        roi_list = {'Schaefer200_Nettekoven68.2'};
    end

    subject_list = char(config.subj_list);
    
    % Computation
    TC_path = config.TC_path;
    FC_path = config.FC_path;

    for tmp_roi = roi_list
        roi = tmp_roi{:};

        for i = 1: size(subject_list, 1)
            indiv_path = fullfile(TC_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)]);

            for task = task_list
                indiv_dir = dir([indiv_path, '/*', task{1}, '*']);
                
                if isempty(indiv_dir)
                    continue;
                end
            
                mkdir(fullfile(FC_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)]));

                indiv_timecourse = [];
                for j = 1: size(indiv_dir, 1)
                    tmp_indiv_timecourse = load_file_spmd(fullfile(indiv_path, indiv_dir(j).name), 'TC');

                    indiv_timecourse = [indiv_timecourse, tmp_indiv_timecourse];
                end
            
                indiv_FC = corr(indiv_timecourse', indiv_timecourse');
                indiv_FC(isnan(indiv_FC)) = 0; % exclusion for roi missing in Nettekoven2023
            
                save_file_spmd(fullfile(FC_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)], ['indiv_FC_', task{1}, '.mat']), indiv_FC, 'indiv_FC');
            end

            fprintf(['finish indiv ', dataset{:}, '_', subject_list(i, :), '\n']);
        end
    end
end


%% 1.1b. pad individual FC to full size for Schaefer200_Nettekoven128.2
% parcel No. 328 is empty in the ROI file, so the extracted individual FC
% is 327x327; append zero row/column to restore the full 328x328 size
addpath('./functions');

roi = 'Schaefer200_Nettekoven128.2';
roi_nums = 328;

for dataset = {'HCP', 'CHCP'}
    if dataset{:} == "HCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68.mat');
    elseif dataset{:} == "CHCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68_CHCP.mat');
    end

    subject_list = char(config.subj_list);
    FC_path = config.FC_path;

    for i = 1: size(subject_list, 1)
        indiv_FC_file = fullfile(FC_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)], 'indiv_FC_REST.mat');
        if exist(indiv_FC_file, 'file')
            indiv_FC = load(indiv_FC_file);
            indiv_FC = indiv_FC.indiv_FC;
            if size(indiv_FC, 1) < roi_nums
                indiv_FC(roi_nums, roi_nums) = 0;   % zero-padding at the tail
                save_file_spmd(indiv_FC_file, indiv_FC, 'indiv_FC');
                fprintf(['padded ', dataset{:}, '_', subject_list(i, :), '\n']);
            end
        end
    end
end


%% 1.2. compute individual roi-wise FC for macaque
addpath('./functions');

% data_path = '/home/xinyu/VDisk4/datasets/macaque_data/macaque_tvb/fMRI_preprocessed_noGSR';
% data_path = '/home/xinyu/VDisk4/Xinyu/Mountsinai-P_preproc/collect_preproc_fMRI';
data_path = '/home/xinyu/VDisk4/datasets/macaque_data/site-newcastle/site-newcastle_preproc/rsfmri_preprocessed';

% load('./sublists/config_mac_Schaefer200_D99v2cbm40_MountsinaiP.mat');
load('./sublists/config_mac_Schaefer200_D99v2cbm40_Newcastle.mat');
subject_list = char(config.subj_list);

% ROI
roi = config.ROI;   
roi_file = MRIread(fullfile('./rois', [roi, '.nii.gz']));
roi_all = roi_file.vol(:);
roi_nums = config.cortex_ROI_nums + config.noncortex_ROI_nums;

roi_mask = roi_file.vol(:)~=0;
dim_frame = length(roi_mask);

% Computation
FC_path = config.FC_path;

for i = 1: size(list, 1)
    indiv_path = fullfile(data_path, list(i, :));
    mkdir(fullfile(FC_path, 'indiv', roi, list(i, :)));

    indiv_dir = dir([indiv_path, '/*_rfMRI_prep_masked_censored_FWHM3.nii.gz']);
    % indiv_dir = dir([data_path, '/', list(i, :), '_ses-001_task-resting_run-1_space-template_desc-preproc_bold.nii.gz']);
    
    if isempty(indiv_dir)
        continue;
    end

    indiv_timecourse = [];
    for j = 1: size(indiv_dir, 1)
        tmp_indiv_timecourse = MRIread(fullfile(indiv_path, indiv_dir(j).name));
        % tmp_indiv_timecourse = MRIread(fullfile(data_path, indiv_dir(j).name));
        tmp_indiv_timecourse = reshape(tmp_indiv_timecourse.vol, dim_frame, []);
        tmp_indiv_timecourse = tmp_indiv_timecourse(roi_mask, :);
        tmp_indiv_timecourse = zscore(tmp_indiv_timecourse, 0, 2);
        
        indiv_timecourse = [indiv_timecourse, tmp_indiv_timecourse];
    end

    indiv_roi_timecourse = zeros(roi_nums, size(indiv_timecourse, 2));
    for j = 1: roi_nums
        indiv_roi_timecourse(j, :) = mean(indiv_timecourse(roi_all(roi_mask)==j, :), 1);
    end

    indiv_FC = corr(indiv_roi_timecourse', indiv_roi_timecourse');
    indiv_FC(isnan(indiv_FC)) = 0; % exclusion for roi missing in Nettekoven2023

    save_file_spmd(fullfile(out_path, 'indiv', roi, list(i, :), 'indiv_FC_REST_GSR.mat'), indiv_FC, 'indiv_FC');

    fprintf(['finish indiv ', list(i, :), '\n']);
end


%% 2.1. compute group-level roi-wise FC for human

for dataset = {'HCP', 'CHCP'}
    if dataset{:} == "HCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68.mat');
        task_list = {'REST'};
        % same roi_list as in compute_SC.m
        roi_list = struct('name', {'Schaefer200_Nettekoven68.2', 'Schaefer800_Nettekoven68.2', 'Schaefer200_Nettekoven128.2'}, ...
                          'cortex', {200, 800, 200}, 'noncortex', {68, 68, 128});
    elseif dataset{:} == "CHCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68_CHCP.mat');
        task_list = {'REST'};
        roi_list = struct('name', {'Schaefer200_Nettekoven68.2'}, ...
                          'cortex', {200}, 'noncortex', {68});
    end

    subject_list = char(config.subj_list);
    out_path = config.FC_path;

    % ROI
    for r = 1: length(roi_list)
        config.ROI = roi_list(r).name;
        config.cortex_ROI_nums = roi_list(r).cortex;
        config.noncortex_ROI_nums = roi_list(r).noncortex;

        roi = config.ROI;
        roi_nums = config.cortex_ROI_nums + config.noncortex_ROI_nums;
        mkdir(fullfile(out_path, 'group', roi));

        % Computation
        for task = task_list
            group_FC = zeros(roi_nums, roi_nums);
            counter = 0;
            for i = 1: size(subject_list, 1)
                fprintf(['Loading Subj ', subject_list(i, :), '...\n']);
                indiv_FC_path = fullfile(out_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)], ['indiv_FC_', task{1}, '.mat']);
                if exist(indiv_FC_path, 'file')
                    indiv_FC = load(indiv_FC_path);
                    indiv_FC = indiv_FC.indiv_FC;
                    group_FC = group_FC + indiv_FC;
                    counter =  counter + 1;
                end
            end
            group_FC = group_FC ./ counter;

            save(fullfile(out_path, 'group', roi, [dataset{:}, '_group_FC_', task{1}, '.mat']), 'group_FC', '-v7.3');
        end
    end
end

%% 2.2. compute group-level roi-wise FC for macaque

% load('./sublists/config_mac_Schaefer200_D99v2cbm40_MountsinaiP.mat');
load('./sublists/config_mac_Schaefer200_D99v2cbm40_Newcastle.mat');

list = char(config.subj_list);
FC_path = config.FC_path;

% ROI
roi = config.ROI;
roi_nums = config.cortex_ROI_nums + config.noncortex_ROI_nums;

mkdir(fullfile(FC_path, 'group', roi));

% Computation
for task = {'REST_GSR', 'REST_noGSR'}
    group_FC = zeros(roi_nums, roi_nums);
    counter = 0;
    for i = 1: size(list, 1)
        if exist(fullfile(FC_path, 'indiv', roi, list(i, :), ['indiv_FC_', task{1}, '.mat']), "file")
            indiv_FC = load(fullfile(FC_path, 'indiv', roi, list(i, :), ['indiv_FC_', task{1}, '.mat']));
            indiv_FC = indiv_FC.indiv_FC;
            group_FC = group_FC + indiv_FC;
            counter =  counter + 1;
        end
    end
    group_FC = group_FC ./ counter;

    save(fullfile(FC_path, 'group', roi, ['group_FC_', task{1}, '.mat']), 'group_FC', '-v7.3');
end

%% 3. compute group-level roi-wise FC for MFM model
addpath("functions");

load('./sublists/config_human_Schaefer200_Nettekoven68.mat');

FC_path = config.FC_path;
TC_path = config.TC_path;
roi = config.ROI;

mkdir(fullfile(FC_path, 'pMFM_modeling', roi));

for list = {'training', 'test', 'validation'}
    subject_list = char(readlines(['./sublists/', list{:}, '_subject_list.txt']));
    
    FC_all = [];
    FCD_CDF_all = [];

    for i = 1: size(subject_list, 1)
        disp(['Processing: ' num2str(i) '/' num2str(size(subject_list, 1)) ' subjects...'])
        
        for session = {'REST1_LR', 'REST1_RL', 'REST2_LR', 'REST2_RL'}
            input_path = fullfile(TC_path, 'indiv', roi, subject_list(i, :), ['indiv_TC_', session{:}, '.mat']);

            if exist(input_path, 'file')
                TC = load_file_spmd(input_path, 'TC');

                % only consider runs with 1200 frames to ensure that FCD matrix has consistent dimensions across runs
                if size(TC, 2) == 1200
                    TC = TC';

                    % TC exclude ROI No. 211. Since no
                    TC(:, 211) = [];
                    roi_nums = size(TC, 2);

                    FC = corr(TC, TC); 
                    FC(isnan(FC)) = 0; % special deal with some data.
                    FC_all = cat(3, FC_all, FC);

                    FCD_matrix = zeros(roi_nums*(roi_nums-1)/2, 1200 - 82);
                    % sliding window, slide one TR at a time
                    % Each sliding window covers roughly 1-min of BOLD signals. Since HCP time series has a TR of 0.72s,
                    % that is equivalent to approx. 83 frames
                    for j = 1: (1200 - 82)
                        TC_section = TC(j: j+82, :);
                        FC_section = corr(TC_section, TC_section);
                        FC_vec_section = FC_section(triu(true(size(FC_section, 1)), 1)); 
                        FCD_matrix(:, j) = FC_vec_section;
                    end

                    FCD_matrix = corr(FCD_matrix); 
                    % extract the upper triangle of FCD matrix (excluding the main diagonal)
                    FCD_vec = FCD_matrix(triu(true(size(FCD_matrix, 1)), 1)); 

                    % turn it into a PDF, 10000 bins 
                    FCD_PDF = histcounts(sort(FCD_vec), -1:0.0002:1);

                    % then turn it into a CDF
                    FCD_CDF = cumsum(FCD_PDF); 
                    FCD_CDF_all = cat(1, FCD_CDF_all, FCD_CDF);
                end
            end
        end  
    end
    % Do Fisher transformation before averaging FCs, then inverse Fisher
    % transformation after averaing FCs
    FC_all(FC_all > 1) = 1;
    FC_all(FC_all < -1) = -1;
    FC_all = atanh(FC_all);
    FC_all(isinf(FC_all) & FC_all > 0) = atanh(1-eps);
    FC_all(~isreal(FC_all) & real(FC_all) > 0) = atanh(1-eps);

    FC_all(isinf(FC_all) & FC_all < 0) = atanh(-1+eps);
    FC_all(~isreal(FC_all) & real(FC_all) < 0) = atanh(-1+eps);

    group_FC = tanh(mean(FC_all, 3));
    group_FCD_CDF = mean(FCD_CDF_all);
    group_FCD_CDF = round(group_FCD_CDF');

    writematrix(group_FC, fullfile(FC_path, 'pMFM_modeling', roi, ['group_FC_REST_', list{:}, '.csv']));
    save_file_spmd(fullfile(FC_path, 'pMFM_modeling', roi, ['group_FCD_CDF_REST_', list{:}, '.mat']), group_FCD_CDF, 'FCD');
end


%% 4. compute group-level roi-wise FC for human, split half
load('./sublists/config_human_Schaefer200_Nettekoven68.mat');

subject_list = char(config.subj_list);
FC_path = config.FC_path;

% ROI
roi = config.ROI;
roi_nums = config.cortex_ROI_nums + config.noncortex_ROI_nums;

mkdir(fullfile(FC_path, 'split_half', roi));
load('./sublists/split_half_analysis.mat');

% Computation
for task = {'REST'}
    indiv_FC_all = [];
    for i = 1: size(subject_list, 1)
        fprintf(['Loading Subj ', subject_list(i, :), '...\n']);
        indiv_FC_path = fullfile(FC_path, 'indiv', roi, subject_list(i, :), ['indiv_FC_', task{1}, '.mat']);
        if exist(indiv_FC_path, 'file')
            indiv_FC = load(indiv_FC_path);
            indiv_FC = indiv_FC.indiv_FC;
            
            indiv_FC_all = cat(3, indiv_FC_all, indiv_FC);
        end
    end

    for n = 1:100
        for half = 1:2
            tmp_subject_list = cell2mat(split_half{half}(:, n));
            sub_ind = ismember(string(subject_list), string(tmp_subject_list));
            tmp_indiv_FC_all = indiv_FC_all(:, :, sub_ind);

            group_FC = zeros(roi_nums, roi_nums);
            for i = 1: roi_nums
                for j = 1: roi_nums
                    indiv_FC_entry_all = tmp_indiv_FC_all(i, j, :);
                    indiv_FC_entry_all = indiv_FC_entry_all(:);
            
                    group_FC(i, j) = mean(indiv_FC_entry_all);
                end
            end
            group_FC(isnan(group_FC)) = 0;
            
            % the main diagonal is set to 0 (i.e. no recurrent connections)
            group_FC(logical(eye(roi_nums))) = 0;
        
            save(fullfile(FC_path, 'split_half', roi, ['split_', num2str(half), '_run_', num2str(n), '_group_FC_', task{1}, '.mat']), 'group_FC', '-v7.3');
        end
    end
end
