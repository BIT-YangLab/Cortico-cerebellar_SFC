
%% Section 1.0: pad individual SC to full size for Schaefer200_Nettekoven128.2
% parcel No. 328 is empty in the ROI file, so the extracted individual SC
% is 327x327; append zero row/column to restore the full 328x328 size

roi = 'Schaefer200_Nettekoven128.2';
roi_nums = 328;

for dataset = {'HCP', 'CHCP'}
    if dataset{:} == "HCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68.mat');
    elseif dataset{:} == "CHCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68_CHCP.mat');
    end

    subject_list = char(config.subj_list);
    SC_path = config.SC_path;

    for i = 1: size(subject_list, 1)
        indiv_SC_path = fullfile(SC_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)], 'indiv_SC.csv');
        if exist(indiv_SC_path, 'file')
            indiv_SC = readmatrix(indiv_SC_path);
            if size(indiv_SC, 1) < roi_nums
                indiv_SC(roi_nums, roi_nums) = 0;   % zero-padding at the tail
                writematrix(indiv_SC, indiv_SC_path);
                fprintf(['padded ', dataset{:}, '_', subject_list(i, :), '\n']);
            end
        end
    end
end

%% Section 1.1: compute group-level roi-wise SC for human, consensus SC

for dataset = {'HCP', 'CHCP'}
    if dataset{:} == "HCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68.mat');
        roi_list = struct('name', {'Schaefer200_Nettekoven68.2', 'Schaefer800_Nettekoven68.2', 'Schaefer200_Nettekoven128.2'}, ...
                          'cortex', {200, 800, 200}, 'noncortex', {68, 68, 128});
    elseif dataset{:} == "CHCP"
        load('./sublists/config_human_Schaefer200_Nettekoven68_CHCP.mat');
        roi_list = struct('name', {'Schaefer200_Nettekoven68.2'}, ...
                          'cortex', {200}, 'noncortex', {68});
    end

    subject_list = char(config.subj_list);
    SC_path = config.SC_path;

    % ROI
    for r = 1: length(roi_list)
        roi = roi_list(r).name;
        roi_nums = roi_list(r).cortex + roi_list(r).noncortex;
        mkdir(fullfile(SC_path, 'group', roi));

        % Computation
        indiv_SC_all = [];
        for i = 1: size(subject_list, 1)
            fprintf(['Loading Subj ', subject_list(i, :), '...\n']);
            indiv_SC_path = fullfile(SC_path, 'indiv', roi, [dataset{:}, '_', subject_list(i, :)], 'indiv_SC.csv');
            if exist(indiv_SC_path, 'file')
                indiv_SC = readmatrix(indiv_SC_path);

                indiv_SC(indiv_SC < 0) = 0;
                indiv_SC_all = cat(3, indiv_SC_all, indiv_SC);
            end
        end

        % keep track of how many subjects have zero in an entry
        zero_count_map = sum(indiv_SC_all == 0, 3);

        % mask out entries that are absent from more than 50% of the subjects 
        SC_mask = zero_count_map <= size(subject_list, 1)/2;
        indiv_SC_all = SC_mask .* indiv_SC_all;

        % take natural log of each entry and average the non-zeros values across
        % subjects
        group_SC = zeros(roi_nums, roi_nums);
        for i = 1: roi_nums
            for j = 1: roi_nums
                indiv_SC_entry_all = indiv_SC_all(i, j, :);
                indiv_SC_entry_all = indiv_SC_entry_all(:);
                group_SC(i, j) = mean(nonzeros(indiv_SC_entry_all));
            end
        end
        group_SC(isnan(group_SC)) = 0;

        % % prototype log
        % group_SC_log = group_SC;
        % for range1 = {1:config.cortex_ROI_nums, config.cortex_ROI_nums+1:config.cortex_ROI_nums+config.noncortex_ROI_nums}
        %     for range2 = {1:config.cortex_ROI_nums, config.cortex_ROI_nums+1:config.cortex_ROI_nums+config.noncortex_ROI_nums}
        %         tmp_group_SC = group_SC(range1{:}, range2{:});
        %         valid = isfinite(tmp_group_SC) & tmp_group_SC > 0;
        %         tmp_group_SC_ref = median(tmp_group_SC(valid));
        %         group_SC_log(range1{:}, range2{:}) = log1p(tmp_group_SC ./ tmp_group_SC_ref);
        %     end
        % end
        % group_SC = group_SC_log;

        % the main diagonal is set to 0 (i.e. no recurrent connections)
        group_SC(logical(eye(roi_nums))) = 0;

        save(fullfile(SC_path, 'group', roi, [dataset{:}, '_group_SC.mat']), 'group_SC', '-v7.3');
    end
end

%% Section 1.2: compute group-level roi-wise SC for macaque
load('./sublists/config_mac_Schaefer200_D99v2cbm40_MountsinaiP.mat');

list = char(config.subj_list);
out_path = config.SC_path;

% ROI
roi = config.ROI;
roi_nums = config.cortex_ROI_nums + config.noncortex_ROI_nums;
mkdir(fullfile(out_path, 'group', roi));

% Computation
group_SC = zeros(roi_nums, roi_nums);
for i = 1: size(list, 1)
    indiv_SC = readmatrix(fullfile(out_path, 'indiv', roi, ['indiv_SC_', list(i, :), '.csv']));
    % 0-1 standardized ?
    indiv_SC = indiv_SC .* (ones(roi_nums) - diag(ones(roi_nums, 1)));
    indiv_SC = (indiv_SC - min(indiv_SC(:))) / (max(indiv_SC(:)) - min(indiv_SC(:)));

%     % log-transformation for original streamline count
%     indiv_SC = log(indiv_SC + 1); % y = ln(x+1)
    group_SC = group_SC + indiv_SC ./ size(list, 1);
end

% 0-1 standardized
group_SC = (group_SC - min(group_SC(:))) ./ (max(group_SC(:)) - min(group_SC(:)));

save(fullfile(out_path, 'group', roi, 'group_SC.mat'), 'group_SC', '-v7.3');


%% Section 1.3: compute group-level roi-wise SC for MFM modeling for human
load('./sublists/config_human_Schaefer200_Nettekoven68.mat');
% load('./sublists/config_mac_Schaefer200_D99v2cbm40.mat');

out_path = config.SC_path;

% ROI
roi = config.ROI;
roi_nums = config.cortex_ROI_nums + config.noncortex_ROI_nums;
mkdir(fullfile(out_path, 'group', roi));

for list = {'training', 'test', 'validation'}
    subject_list = char(readlines(['./sublists/', list{:}, '_subject_list.txt']));

    % Computation
    indiv_SC_all = [];
    for i = 1: size(subject_list, 1)
        indiv_SC_path = fullfile(out_path, 'indiv', roi, ['indiv_SC_', subject_list(i, :), '.csv']);
        if exist(indiv_SC_path, 'file')
            indiv_SC = readmatrix(indiv_SC_path);

            indiv_SC(indiv_SC < 0) = 0;
            indiv_SC_all = cat(3, indiv_SC_all, indiv_SC);
        end
    end

    % keep track of how many subjects have zero in an entry
    zero_count_map = sum(indiv_SC_all == 0, 3);

    % mask out entries that are absent from more than 50% of the subjects 
    SC_mask = zero_count_map <= size(subject_list, 1)/2;
    indiv_SC_all = SC_mask .* indiv_SC_all;

    % take natural log of each entry and average the non-zeros values across
    % subjects
    group_SC = zeros(roi_nums, roi_nums);
    for i = 1: roi_nums
        for j = 1: roi_nums
            indiv_SC_entry_all = indiv_SC_all(i, j, :);
            indiv_SC_entry_all = indiv_SC_entry_all(:);
            % indiv_SC_entry_all_log = log(indiv_SC_entry_all);
            % indiv_SC_entry_all_log(isinf(indiv_SC_entry_all_log)) = 0;
            group_SC(i, j) = mean(nonzeros(indiv_SC_entry_all));
        end
    end
    group_SC(isnan(group_SC)) = 0;

    % the main diagonal is set to 0 (i.e. no recurrent connections)
    group_SC(logical(eye(roi_nums))) = 0;

    writematrix(group_SC, fullfile(out_path, 'group', roi, ['group_SC_', list{:}, '.csv']));

end

%% Section 1.4: compute group-level roi-wise SC for human, consensus SC, split half analysis
load('./sublists/config_human_Schaefer200_Nettekoven68.mat');

subject_list = char(config.subj_list);

out_path = config.SC_path;

% ROI
roi = config.ROI;
roi_nums = config.cortex_ROI_nums + config.noncortex_ROI_nums;
mkdir(fullfile(out_path, 'split_half', roi));

% Computation
indiv_SC_all = [];
for i = 1: size(subject_list, 1)
    fprintf(['Loading Subj ', subject_list(i, :), '...\n']);
    indiv_SC_path = fullfile(out_path, 'indiv', roi, ['indiv_SC_', subject_list(i, :), '.csv']);
    if exist(indiv_SC_path, 'file')
        indiv_SC = readmatrix(indiv_SC_path);

        indiv_SC(indiv_SC < 0) = 0;
        indiv_SC_all = cat(3, indiv_SC_all, indiv_SC);
    end
end

load('./sublists/split_half_analysis.mat');

for n = 1:100
    for half = 1:2
        tmp_subject_list = cell2mat(split_half{half}(:, n));
        sub_ind = ismember(string(subject_list), string(tmp_subject_list));
        tmp_indiv_SC_all = indiv_SC_all(:, :, sub_ind);
        
        % keep track of how many subjects have zero in an entry
        zero_count_map = sum(tmp_indiv_SC_all == 0, 3);
        
        % mask out entries that are absent from more than 50% of the subjects 
        SC_mask = zero_count_map <= sum(sub_ind)/2;
        tmp_indiv_SC_all = SC_mask .* tmp_indiv_SC_all;
        
        % take natural log of each entry and average the non-zeros values across
        % subjects
        group_SC = zeros(roi_nums, roi_nums);
        for i = 1: roi_nums
            for j = 1: roi_nums
                indiv_SC_entry_all = tmp_indiv_SC_all(i, j, :);
                indiv_SC_entry_all = indiv_SC_entry_all(:);
        
                group_SC(i, j) = mean(nonzeros(indiv_SC_entry_all));
            end
        end
        group_SC(isnan(group_SC)) = 0;
        
        % the main diagonal is set to 0 (i.e. no recurrent connections)
        group_SC(logical(eye(roi_nums))) = 0;
        
        save(fullfile(out_path, 'split_half', roi, ['split_', num2str(half), '_run_', num2str(n), '_group_SC.mat'] ), 'group_SC', '-v7.3');
    end
end