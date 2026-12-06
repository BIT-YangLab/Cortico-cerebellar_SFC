
%% Section 1.1. compute SFC group-level: human 
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab'));
addpath(genpath('./functions/fcn'));
% addpath('~/VDisk1/Xinyu/softwares/2019_03_03_BCT');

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

    %%%%%%%%%%  Main function  %%%%%%%%%%

    mkdir(config.SFC_path);
    output_SFC_path = fullfile(config.SFC_path, 'group');
    mkdir(output_SFC_path);

    fprintf('Preparing data...\n');

    % ROI
    for r = 1: length(roi_list)
        config.ROI = roi_list(r).name;
        config.cortex_ROI_nums = roi_list(r).cortex;
        config.noncortex_ROI_nums = roi_list(r).noncortex;

        % loading data
        roi = config.ROI;
        mkdir(fullfile(output_SFC_path, roi, [dataset{:}, '_SFC']));

        roi_num = config.cortex_ROI_nums + config.noncortex_ROI_nums;

        SC = load_file_spmd(fullfile(config.SC_path, 'group', roi, [dataset{:}, '_group_SC.mat']), 'group_SC');
        euc_dist = load_file_spmd(fullfile(config.dist_path, roi, 'dist.mat'), 'dist');
        SC_null = load_file_spmd(fullfile(config.SC_path, 'group', roi, [dataset{:}, '_group_SC_null.mat']), 'group_SC_null');

        % preserve existed
        roi_existed = intersect(find(mean(SC, 1) ~= 0), find(std(SC, 0, 1) ~= 0));
        tmp_SC = SC(roi_existed, roi_existed);

        % predictors
        pred_seq = {'Gwei', 'PLwei', 'Eucdist'};

        predictors = zeros(roi_num, roi_num, length(pred_seq));
        predictors(roi_existed, roi_existed, 1) = communicability_wei(tmp_SC);
        predictors(roi_existed, roi_existed, 2) = distance_wei_floyd(tmp_SC, 'inv');
        predictors(roi_existed, roi_existed, 3) = euc_dist(roi_existed, roi_existed);

        for task = task_list
            FC = load_file_spmd(fullfile(config.FC_path, 'group', roi, [dataset{:}, '_group_FC_', task{1}, '.mat']), 'group_FC');

            for i = 1: length(config.conn_type)
                range1_name = config.conn_type{i}.range1_name;
                range2_name = config.conn_type{i}.range2_name;

                if range1_name == "cort"
                    roi_1 = roi_existed(roi_existed <= config.cortex_ROI_nums);
                elseif range1_name == "noncort"
                    roi_1 = roi_existed(roi_existed > config.cortex_ROI_nums);
                end
                if range2_name == "cort"
                    roi_2 = roi_existed(roi_existed <= config.cortex_ROI_nums);
                elseif range2_name == "noncort"
                    roi_2 = roi_existed(roi_existed > config.cortex_ROI_nums);
                end

                % modeling SFC
                fprintf(['Fitting multi variable refression in ', roi, ', connection: ', range1_name, ' to ', range2_name, '\n']);

                res_mdl = struct();
                res_mdl.rsq = zeros(roi_num, 1);
                res_mdl.pred = pred_seq;
                res_mdl.LMG = zeros(roi_num, length(pred_seq));
                res_mdl.LMG_relative = zeros(roi_num, length(pred_seq));

                % fitting models
                for j = roi_1
                    X = zscore(squeeze(predictors(roi_2, j, :)));
                    y = zscore(FC(roi_2, j));

                    mdl = fitlm(X, y);
                    stat = compute_lmg_relative(X, y);

                    res_mdl.rsq(j) = mdl.Rsquared.Adjusted;
                    res_mdl.LMG(j, :) = stat.LMG;
                    res_mdl.LMG_relative(j, :) = stat.LMG_relative;
                end

                save(fullfile(output_SFC_path, roi, [dataset{:}, '_SFC'], ['SFC_', task{:}, '_', range1_name, '_to_', range2_name]), 'res_mdl', '-v7.3');

                % FC strength
                upper_pos = triu(true(roi_num), 1);
                all_pos = false(roi_num, roi_num); all_pos(roi_1, roi_2) = true;
                all_pos = all_pos & upper_pos;

                SC_sub = SC(all_pos);
                FC_connected = FC(all_pos); FC_connected = FC_connected(SC_sub~=0);
                FC_not_connected = FC(all_pos); FC_not_connected = FC_not_connected(SC_sub==0);
                save(fullfile(output_SFC_path, roi, [dataset{:}, '_SFC'], ['FC_strength_', task{:}, '_', range1_name, '_to_', range2_name, '.mat']), 'FC_connected', "FC_not_connected");

                % delta FC
                delta_FC = mean(FC_connected) - mean(FC_not_connected);
                delta_FC_null = zeros(1000, 1);
                for run = 1: 1000
                    SC_null_sub = SC_null(run, :, :);
                    SC_null_sub = SC_null_sub(all_pos);

                    FC_connected_null = FC(all_pos); FC_connected_null = FC_connected_null(SC_null_sub~=0);
                    FC_not_connected_null = FC(all_pos); FC_not_connected_null = FC_not_connected_null(SC_null_sub==0);
                    delta_FC_null(run) = mean(FC_connected_null) - mean(FC_not_connected_null);
                end
                save(fullfile(output_SFC_path, roi, [dataset{:}, '_SFC'], ['delta_FC_strength_', task{:}, '_', range1_name, '_to_', range2_name, '.mat']), 'delta_FC', "delta_FC_null");
            end
        end
    end
end

%% Section 1.2. plotting results on surface

pred_seq = {'Gwei', 'PLwei', 'Eucdist'};

for dataset = {'HCP'}
    if dataset{:} == "HCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68.mat');
        % task_list = {'REST', 'EMOTION', 'GAMBLING', 'LANGUAGE', 'MOTOR', 'RELATIONAL', 'SOCIAL', 'WM'};
        task_list = {'REST'};
        % same roi_list as in compute_SC.m
        roi_list = struct('name', {'Schaefer200_Nettekoven68.2', 'Schaefer800_Nettekoven68.2', 'Schaefer200_Nettekoven128.2'}, ...
                          'cortex', {200, 800, 200}, 'noncortex', {68, 68, 128}, ...
                          'cortex_ROI_file', {'./rois/Schaefer200.dlabel.nii', './rois/Schaefer800.dlabel.nii', './rois/Schaefer200.dlabel.nii'}, ...
                          'noncortex_ROI_file', {'./rois/Nettekoven68.label.gii', './rois/Nettekoven68.label.gii', './rois/Nettekoven128.label.gii'});
    elseif dataset{:} == "CHCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68_CHCP.mat');
        task_list = {'REST'};
        roi_list = struct('name', {'Schaefer200_Nettekoven68.2'}, ...
                          'cortex', {200}, 'noncortex', {68}, ...
                          'cortex_ROI_file', {'./rois/Schaefer200.dlabel.nii'}, ...
                          'noncortex_ROI_file', {'./rois/Nettekoven68.label.gii'});
    end

    %%%%%%%%%%  Main function  %%%%%%%%%%

    % ROI
    for r = 1: length(roi_list)
        config.ROI = roi_list(r).name;
        config.cortex_ROI_nums = roi_list(r).cortex;
        config.noncortex_ROI_nums = roi_list(r).noncortex;
        config.cortex_ROI_file = roi_list(r).cortex_ROI_file;
        config.noncortex_ROI_file = roi_list(r).noncortex_ROI_file;

        roi = config.ROI;

        % roi_existed derived from group SC (same definition as Section 1.1)
        SC = load_file_spmd(fullfile(config.SC_path, 'group', roi, [dataset{:}, '_group_SC.mat']), 'group_SC');
        roi_existed = intersect(find(mean(SC, 1) ~= 0), find(std(SC, 0, 1) ~= 0));

        % results dir
        output_SFC_path = fullfile(config.SFC_path, 'group', roi,  [dataset{:}, '_SFC']);
        output_cifti_path = fullfile(config.SFC_path, 'group', roi, [dataset{:}, '_SFC'], 'cifti');
        mkdir(output_cifti_path);


        for task = task_list
            for conn_i = 1: length(config.conn_type)
                range1_name = config.conn_type{conn_i}.range1_name;
                range2_name = config.conn_type{conn_i}.range2_name;

                % positions of existed parcels in range1
                if range1_name == "cort"
                    range1 = find(roi_existed <= config.cortex_ROI_nums);
                elseif range1_name == "noncort"
                    range1 = find(roi_existed > config.cortex_ROI_nums);
                end

                res_mdl = load_file_spmd(fullfile(output_SFC_path, ['SFC_', task{:}, '_', range1_name, '_to_', range2_name]), 'res_mdl');

                if range1_name == "cort"
                    roi_file = ft_read_cifti(config.cortex_ROI_file);
                    roi_template = roi_file.parcels;
                    rmfield(roi_file, {'parcelslabel', 'parcelsrgba'});
                    tmp_roi_existed = roi_existed;
                elseif range1_name == "noncort"
                    roi_file = gifti(config.noncortex_ROI_file);
                    roi_template = roi_file.cdata;
                    tmp_roi_existed = roi_existed - config.cortex_ROI_nums;
                end

                % R-square
                res = zeros(length(roi_template), 1);
                for j = range1
                    res(roi_template==tmp_roi_existed(j)) = res_mdl.rsq(roi_existed(j));
                end
                if range1_name == "cort"
                    tmp_base_info = roi_file;
                    tmp_base_info.dscalar = res;
                    ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{:}, '_', range1_name, '_to_', range2_name, '_rsq']), tmp_base_info, 'parameter', 'dscalar');
                elseif range1_name == "noncort"
                    tmp_base_info = gifti(single(res));
                    save(tmp_base_info, fullfile(output_cifti_path, ['SFC_', task{:}, '_', range1_name, '_to_', range2_name, '_rsq.shape.gii']), 'Base64Binary');
                end

                for i = 1: length(pred_seq)
                    % LMG
                    res = zeros(length(roi_template), 1);
                    for j = range1
                        res(roi_template==tmp_roi_existed(j)) = res_mdl.LMG(roi_existed(j), i);
                    end
                    if range1_name == "cort"
                        tmp_base_info = roi_file;
                        tmp_base_info.dscalar = res;
                        ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{:}, '_', range1_name, '_to_', range2_name, '_LMG_', pred_seq{i}]), tmp_base_info, 'parameter', 'dscalar');
                    elseif range1_name == "noncort"
                        tmp_base_info = gifti(single(res));
                        save(tmp_base_info, fullfile(output_cifti_path, ['SFC_', task{:}, '_', range1_name, '_to_', range2_name, '_LMG_', pred_seq{i}, '.shape.gii']), 'Base64Binary');
                    end

                    % LMG relative
                    res = zeros(length(roi_template), 1);
                    for j = range1
                        res(roi_template==tmp_roi_existed(j)) = res_mdl.LMG_relative(roi_existed(j), i);
                    end
                    if range1_name == "cort"
                        tmp_base_info = roi_file;
                        tmp_base_info.dscalar = res;
                        ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{:}, '_', range1_name, '_to_', range2_name, '_LMG_rel_', pred_seq{i}]), tmp_base_info, 'parameter', 'dscalar');
                    elseif range1_name == "noncort"
                        tmp_base_info = gifti(single(res));
                        save(tmp_base_info, fullfile(output_cifti_path, ['SFC_', task{:}, '_', range1_name, '_to_', range2_name, '_LMG_rel_', pred_seq{i}, '.shape.gii']), 'Base64Binary');
                    end

                end

            end

        end
    end

end

%% Section 2.1. compute SFC group-level: cerebellum in macaque
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab'));
addpath(genpath('./functions/fcn'));

% load('./sublists/config_mac_Schaefer200_D99v2cbm40_MountsinaiP.mat');
load('./sublists/config_mac_Schaefer200_D99v2cbm40_Newcastle.mat');

%%%%%%%%%%  Main function  %%%%%%%%%%

mkdir(config.SFC_path);
output_SFC_path = fullfile(config.SFC_path, 'group');
mkdir(output_SFC_path);

fprintf('Preparing data...\n');

% loading data
roi = config.ROI;
mkdir(fullfile(output_SFC_path, roi));

roi_existed = config.ROI_existed;
roi_num = config.cortex_ROI_nums + config.noncortex_ROI_nums;

SC = load_file_spmd(fullfile(config.SC_path, 'group', roi, 'group_SC.mat'), 'group_SC');
euc_dist = load_file_spmd(fullfile(config.dist_path, roi, 'dist.mat'), 'dist');

% preserve existed
SC = SC(roi_existed, roi_existed);

% predictors
pred_seq = {'Gwei', 'PLwei', 'Eucdist'};

predictors = zeros(length(roi_existed), length(roi_existed), length(pred_seq));
predictors(:, :, 1) = communicability_wei(SC);
predictors(:, :, 2) = distance_wei_floyd(SC, 'inv');
predictors(:, :, 3) = euc_dist(roi_existed, roi_existed);

for task = {'REST_GSR', 'REST_noGSR'}
    FC = load_file_spmd(fullfile(config.FC_path, 'group', roi, ['group_FC_', task{1}, '.mat']), 'group_FC');
    FC = FC(roi_existed, roi_existed);

    % modeling SFC
    for i = 1: length(config.conn_type)
        roi_1 = config.conn_type{i}.range1;
        roi_2 = config.conn_type{i}.range2;
        range1_name = config.conn_type{i}.range1_name;
        range2_name = config.conn_type{i}.range2_name;
        
        % multi variable regression.
        fprintf(['Fitting multi variable refression in ', roi, ', connection: ', range1_name, ' to ', range2_name, '\n']);
        
        res_mdl = struct();
        res_mdl.rsq = zeros(roi_num, 1);
        res_mdl.beta = struct();
        res_mdl.pred = pred_seq;
        res_mdl.beta = zeros(roi_num, length(pred_seq));
        res_mdl.LMG = zeros(roi_num, length(pred_seq));
        res_mdl.LMG_relative = zeros(roi_num, length(pred_seq));
                
        % fitting models
        for j = roi_1
            X = zscore(squeeze(predictors(roi_2, j, :))); 
            y = zscore(FC(roi_2, j));
        
            mdl = fitlm(X, y);
            stat = compute_lmg_relative(X, y);
        
            res_mdl.rsq(roi_existed(j)) = mdl.Rsquared.Adjusted;
            res_mdl.beta(roi_existed(j), :) = mdl.Coefficients.Estimate(2: length(pred_seq)+1);
            res_mdl.LMG(roi_existed(j), :) = stat.LMG;
            res_mdl.LMG_relative(roi_existed(j), :) = stat.LMG_relative;
        end
        
        save(fullfile(output_SFC_path, roi, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name]), 'res_mdl', '-v7.3');
    end
end


%% Section 2.2. plotting results on cortical surface macaque

pred_seq = {'Gwei', 'PLwei', 'Eucdist'};

% load('./sublists/config_mac_Schaefer200_D99v2cbm40_MountsinaiP.mat');
load('./sublists/config_mac_Schaefer200_D99v2cbm40_Newcastle.mat');

%%%%%%%%%%  Main function  %%%%%%%%%%

roi = config.ROI;
roi_existed = config.ROI_existed;

% results dir
output_SFC_path = fullfile(config.SFC_path, 'group', roi);
output_cifti_path = fullfile(config.SFC_path, 'group', roi, 'cifti');
mkdir(output_cifti_path);


for task = {'REST_GSR', 'REST_noGSR'}
    % cortico-cortical plotting on surface
    cort_roi_file = ft_read_cifti(config.cortex_ROI_file);
    cort_roi = cort_roi_file.parcels;
    rmfield(cort_roi_file, {'parcelslabel', 'parcelsrgba'});    
    
    range1_name = config.conn_type{3}.range1_name;
    range2_name = config.conn_type{3}.range2_name;
    range1 = config.conn_type{3}.range1;
    
    res_mdl = load_file_spmd(fullfile(output_SFC_path, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name]), 'res_mdl');
    
    % R-square
    res_cort = zeros(length(cort_roi), 1);
    for j = range1
        res_cort(cort_roi==roi_existed(j)) = res_mdl.rsq(roi_existed(j));
    end
    tmp_base_info = cort_roi_file;
    tmp_base_info.dscalar = res_cort;
    ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name, '_rsq']), tmp_base_info, 'parameter', 'dscalar');
    
    for i = 1: length(pred_seq)
        % beta value
        res_cort = zeros(length(cort_roi), 1);
        for j = range1
            res_cort(cort_roi==roi_existed(j)) = res_mdl.beta(roi_existed(j), i);
        end
        tmp_base_info = cort_roi_file;
        tmp_base_info.dscalar = res_cort;
        ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name, '_beta_', pred_seq{i}]), tmp_base_info, 'parameter', 'dscalar');

        % LMG relative
        res_cort = zeros(length(cort_roi), 1);
        for j = range1
            res_cort(cort_roi==roi_existed(j)) = res_mdl.LMG_relative(roi_existed(j), i);
        end
        tmp_base_info = cort_roi_file;
        tmp_base_info.dscalar = res_cort;
        ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name, '_LMG_rel_', pred_seq{i}]), tmp_base_info, 'parameter', 'dscalar');

    end
    
    
    
     
    % cortico-cerebellar plotting on surface
    cort_roi_file = ft_read_cifti(config.cortex_ROI_file);
    cort_roi = cort_roi_file.parcels;
    rmfield(cort_roi_file, {'parcelslabel', 'parcelsrgba'});    
    
    range1_name = config.conn_type{1}.range1_name;
    range2_name = config.conn_type{1}.range2_name;
    range1 = config.conn_type{1}.range1;
    
    res_mdl = load_file_spmd(fullfile(output_SFC_path, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name]), 'res_mdl');
    
    % R-square
    res_cort = zeros(length(cort_roi), 1);
    for j = range1
        res_cort(cort_roi==roi_existed(j)) = res_mdl.rsq(roi_existed(j));
    end
    tmp_base_info = cort_roi_file;
    tmp_base_info.dscalar = res_cort;
    ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name, '_rsq']), tmp_base_info, 'parameter', 'dscalar');
    
    for i = 1: length(pred_seq)
        % beta value
        res_cort = zeros(length(cort_roi), 1);
        for j = range1
            res_cort(cort_roi==roi_existed(j)) = res_mdl.beta(roi_existed(j), i);
        end
        tmp_base_info = cort_roi_file;
        tmp_base_info.dscalar = res_cort;
        ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name, '_beta_', pred_seq{i}]), tmp_base_info, 'parameter', 'dscalar');

        % LMG relative
        res_cort = zeros(length(cort_roi), 1);
        for j = range1
            res_cort(cort_roi==roi_existed(j)) = res_mdl.LMG_relative(roi_existed(j), i);
        end
        tmp_base_info = cort_roi_file;
        tmp_base_info.dscalar = res_cort;
        ft_write_cifti(fullfile(output_cifti_path, ['SFC_', task{1}, '_', range1_name, '_to_', range2_name, '_LMG_rel_', pred_seq{i}]), tmp_base_info, 'parameter', 'dscalar');

    end

end

%% Section 3.1. compute SFC group-level: human, split half analysis
addpath('./functions');
addpath(genpath('~/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab'));
addpath(genpath('./functions/fcn'));
% addpath('~/VDisk1/Xinyu/softwares/2019_03_03_BCT');

load('./sublists/config_human_Schaefer200_Nettekoven68_170subj.mat');

%%%%%%%%%%  Main function  %%%%%%%%%%

mkdir(config.SFC_path);
output_SFC_path = fullfile(config.SFC_path, 'split_half');
mkdir(output_SFC_path);

% loading data
roi = config.ROI;
mkdir(fullfile(output_SFC_path, roi));

roi_existed = config.ROI_existed;
roi_num = config.cortex_ROI_nums + config.noncortex_ROI_nums;

euc_dist = load_file_spmd(fullfile(config.dist_path, roi, 'dist.mat'), 'dist');

for n = 1: 100
    for half = 1: 2
        SC = load_file_spmd(fullfile(config.SC_path, 'split_half', roi, ['split_', num2str(half), '_run_', num2str(n), '_group_SC.mat']), 'group_SC');
        
        % preserve existed
        SC = SC(roi_existed, roi_existed);
        
        % predictors
        pred_seq = {'Gwei', 'PLwei', 'Eucdist'};
        
        predictors = zeros(length(roi_existed), length(roi_existed), length(pred_seq));
        predictors(:, :, 1) = communicability_wei(SC);
        predictors(:, :, 2) = distance_wei_floyd(SC, 'inv');
        predictors(:, :, 3) = euc_dist(roi_existed, roi_existed);
        
        for task = {'REST'}
            FC = load_file_spmd(fullfile(config.FC_path, 'split_half', roi, ['split_', num2str(half), '_run_', num2str(n), '_group_FC_', task{1}, '.mat']), 'group_FC');
            FC = FC(roi_existed, roi_existed);
        
            % modeling SFC
            for i = 1: 2
                roi_1 = config.conn_type{i}.range1;
                roi_2 = config.conn_type{i}.range2;
                range1_name = config.conn_type{i}.range1_name;
                range2_name = config.conn_type{i}.range2_name;
                
                % multi variable regression.
                fprintf(['Fitting multi variable refression in ', roi, ', connection: ', range1_name, ' to ', range2_name, '\n']);
                
                res_mdl = struct();
                res_mdl.rsq = zeros(roi_num, 1);
                res_mdl.beta = struct();
                res_mdl.pred = pred_seq;
                res_mdl.beta = zeros(roi_num, length(pred_seq));
                res_mdl.LMG = zeros(roi_num, length(pred_seq));
                res_mdl.LMG_relative = zeros(roi_num, length(pred_seq));
                        
                % fitting models
                for j = roi_1
                    X = zscore(squeeze(predictors(roi_2, j, :))); 
                    y = zscore(FC(roi_2, j));
                
                    mdl = fitlm(X, y);
                    stat = compute_lmg_relative(X, y);
                
                    res_mdl.rsq(roi_existed(j)) = mdl.Rsquared.Adjusted;
                    res_mdl.beta(roi_existed(j), :) = mdl.Coefficients.Estimate(2: length(pred_seq)+1);
                    res_mdl.LMG(roi_existed(j), :) = stat.LMG;
                    res_mdl.LMG_relative(roi_existed(j), :) = stat.LMG_relative;
                end
                
                save(fullfile(output_SFC_path, roi, ['split_', num2str(half), '_run_', num2str(n), '_SFC_', task{1}, '_', range1_name, '_to_', range2_name]), 'res_mdl', '-v7.3');
            end
        end
    end
end

%% Section 3.2. plotting results on surface, split half analysis

load('./sublists/config_human_Schaefer200_Nettekoven68.mat');

%%%%%%%%%%  Main function  %%%%%%%%%%

roi = config.ROI;
roi_existed = config.ROI_existed;

% results dir
output_SFC_path = fullfile(config.SFC_path, 'split_half');
output_cifti_path = fullfile(config.SFC_path, 'split_half', roi, 'cifti');
mkdir(output_cifti_path);

% plot 3 examplar runs
for n = [2, 4, 8]
    for half = 1: 2
        for task = {'REST'}
            % cortico-cerebellar plotting on surface
            cort_roi_file = ft_read_cifti(config.cortex_ROI_file);
            cort_roi = cort_roi_file.parcels;
            rmfield(cort_roi_file, {'parcelslabel', 'parcelsrgba'});
            
            range1_name = config.conn_type{1}.range1_name;
            range2_name = config.conn_type{1}.range2_name;
            range1 = config.conn_type{1}.range1;
            
            res_mdl = load_file_spmd(fullfile(output_SFC_path, roi, ['split_', num2str(half), '_run_', num2str(n), '_SFC_', task{1}, '_', range1_name, '_to_', range2_name]), 'res_mdl');
            
            % R-square
            res_cort = zeros(length(cort_roi), 1);
            for j = range1
                res_cort(cort_roi==roi_existed(j)) = res_mdl.rsq(roi_existed(j));
            end
            tmp_base_info = cort_roi_file;
            tmp_base_info.dscalar = res_cort;
            ft_write_cifti(fullfile(output_cifti_path, ['split_', num2str(half), '_run_', num2str(n), '_SFC_', task{1}, '_', range1_name, '_to_', range2_name, '_rsq']), tmp_base_info, 'parameter', 'dscalar');
            
                
            % cerebellar-cortical plotting on surface
            noncort_roi_file = gifti(config.noncortex_ROI_file);
            noncort_roi = noncort_roi_file.cdata;
            
            range1_name = config.conn_type{2}.range1_name;
            range2_name = config.conn_type{2}.range2_name;
            range1 = config.conn_type{2}.range1;
            
            res_mdl = load_file_spmd(fullfile(output_SFC_path, roi, ['split_', num2str(half), '_run_', num2str(n), '_SFC_', task{1}, '_', range1_name, '_to_', range2_name]), 'res_mdl');
            
            % R-square
            res_noncort = zeros(length(noncort_roi), 1);
            for j = range1
                res_noncort(noncort_roi==roi_existed(j)-config.cortex_ROI_nums) = res_mdl.rsq(roi_existed(j));
            end
            tmp_base_info = gifti(single(res_noncort));
            save(tmp_base_info, fullfile(output_cifti_path, ['split_', num2str(half), '_run_', num2str(n), '_SFC_', task{1}, '_', range1_name, '_to_', range2_name, '_rsq.shape.gii']), 'Base64Binary');
            
        end
    end
end