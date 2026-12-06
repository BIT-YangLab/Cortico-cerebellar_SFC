%% Fig 2 endpoint-modality comparison: reduced edSFC/PI analysis
% 本脚本实现《Fig2端点模态偏好与SFC差异重构_进一步精简执行方案》
% 中的 Step 1、2、3、4、9。
% 指标命名：edSFC = endpoint-decomposed structure-function coupling；
% PI = Preference Index，定义为 PI_t=edSFC_t-R。
%
% Step 3 只计算 B、E、edSFC、PI，不计算 w、C。
% Step 9 只对四个 delta_edSFC 生成空间零分布及原始 p 值。
% PI_dav 只作为描述性效应量；当前脚本不对 PI 执行 t 检验。
% 本脚本不进行 FDR 校正，检验族和多重比较校正由后续分析确定。
% Step 10（绘图）和 Step 11（选择结论）不在本脚本中实现。
%
% 运行要求：
% 1) MATLAB R2016b 或更新版本；
% 2) Statistics and Machine Learning Toolbox（fitlm）；
% 3) Brain Connectivity Toolbox（communicability_wei、distance_wei_floyd）；
% 4) BrainSpace MATLAB Toolbox（Step 9：compute_mem、moran_randomization）。
%
% 推荐按顺序运行各 section。结果保存为 ROI 水平 MAT 和 CSV，
% 不生成 CIFTI/GIFTI 文件。

%% Step 1 准备数据、预测变量和 A/S 标签
% 计算细节：
% 读取旧脚本使用的组平均 FC、组平均 SC、ROI Euclidean distance 和 FC1
% 标签；删除原始第 211 个 ROI；在完整 SC 网络上计算 communicability 和
% weighted shortest-path length；再提取 CC（皮层种子×皮层目标）和
% CB（皮层种子×小脑目标）。FC1>0 定义为 association，FC1<0 定义为 sensory。
%
% 本 section 的主要结果：
%   FC_CC / FC_CB       - CC、CB 的组平均 FC。
%   PRED_CC / PRED_CB   - 三个预测变量，第三维顺序记录在
%                         Step1.predictor_order。
%   label_ctx_A         - 皮层 A/S 标签，true=A，false=S。
%   label_cb_A          - 小脑 A/S 标签，true=A，false=S。
%   Step1.counts        - 皮层、小脑及 A/S 的 ROI 数量。

rng(20261028, 'twister');

cfg = struct();
cfg.random_seed = 20261028;
cfg.n_cortex = 200;
cfg.remove_original_roi = 211;
cfg.roi_name = 'Schaefer200_Nettekoven68.2';
cfg.small_denominator_ratio = 1e-8;

% TODO：填写原分析工程中包含 functions/ 和 rois/ 的目录。
% 该目录的上一级应包含原脚本使用的 results/。
cfg.code_root = '/home/xinyu/VDisk1/Xinyu/2024_annotated_connectome/Annotated_Connectomic/src';

cfg.functions_dir = fullfile(cfg.code_root, 'functions');
cfg.rois_dir = fullfile(cfg.code_root, 'rois');
cfg.results_root = fullfile(cfg.code_root, '..', 'results');

% 以下相对路径和变量名来自 compute_Fig2_endpoint_modality_SFC.m
% 以及 compute_SFC_decompose_SAaxis*.m。
cfg.fc_file = fullfile(cfg.results_root, 'FC', 'human', 'group', ...
    cfg.roi_name, 'HCP_group_FC_REST.mat');
cfg.sc_file = fullfile(cfg.results_root, 'SC', 'human', 'group', ...
    cfg.roi_name, 'HCP_group_SC.mat');
cfg.distance_file = fullfile(cfg.results_root, 'dist', 'human', ...
    cfg.roi_name, 'dist.mat');
cfg.label_file = fullfile(cfg.rois_dir, ...
    'FC1_Schaefer200_Nettekoven68.csv');
cfg.fc_variable = 'group_FC';
cfg.sc_variable = 'group_SC';
cfg.distance_variable = 'dist';

% 若 BrainSpace 已在 MATLAB path 中，可保持为空；否则填写工具箱根目录。
cfg.brainspace_dir = '/home/xinyu/VDisk1/Xinyu/softwares/BrainSpace-0.1.2/matlab';
cfg.n_spatial_null = 1000;
cfg.moran_procedure = 'singleton';

cfg.output_dir = fullfile(cfg.results_root, 'SFC_decompose', 'human', 'group', ...
    cfg.roi_name, 'endpoint_modality_reduced');
if ~isfolder(cfg.output_dir), mkdir(cfg.output_dir); end

assert(isfolder(cfg.functions_dir), ...
    '找不到 functions 目录：%s', cfg.functions_dir);
assert(isfolder(cfg.rois_dir), ...
    '找不到 rois 目录：%s', cfg.rois_dir);
addpath(genpath(cfg.functions_dir));
if ~isempty(cfg.brainspace_dir)
    assert(isfolder(cfg.brainspace_dir), ...
        'cfg.brainspace_dir 不存在：%s', cfg.brainspace_dir);
    addpath(genpath(cfg.brainspace_dir));
end

group_FC = load_named_matrix(cfg.fc_file, cfg.fc_variable);
group_SC = load_named_matrix(cfg.sc_file, cfg.sc_variable);
dist_all = load_named_matrix(cfg.distance_file, cfg.distance_variable);

assert(ismatrix(group_FC) && size(group_FC,1)==size(group_FC,2), ...
    'group_FC 必须为方阵。');
assert(isequal(size(group_FC), size(group_SC), size(dist_all)), ...
    'group_FC、group_SC 和 dist 必须具有相同尺寸。');

n_roi_before = size(group_FC,1);
assert(cfg.remove_original_roi>=1 && ...
    cfg.remove_original_roi<=n_roi_before, ...
    '待删除 ROI 索引 %d 超出矩阵范围。', cfg.remove_original_roi);

keep_roi = true(n_roi_before,1);
keep_roi(cfg.remove_original_roi) = false;
group_FC = group_FC(keep_roi,keep_roi);
group_SC = group_SC(keep_roi,keep_roi);
dist_all = dist_all(keep_roi,keep_roi);
group_FC = group_FC-diag(diag(group_FC));

fc1 = readmatrix(cfg.label_file);
fc1 = fc1(:);
if numel(fc1)==n_roi_before
    fc1 = fc1(keep_roi);
elseif numel(fc1)~=size(group_FC,1)
    error(['FC1 标签数为 %d；原矩阵 ROI 数为 %d，删除后为 %d。' ...
        '请核对标签文件和 ROI 顺序。'], ...
        numel(fc1), n_roi_before, size(group_FC,1));
end
assert(all(isfinite(fc1)) && all(fc1~=0), ...
    'FC1 标签必须全部为有限非零值，才能按正负号划分 A/S。');

assert(size(group_FC,1)>cfg.n_cortex, '删除 ROI 后没有小脑目标。');
n_cerebellum = size(group_FC,1)-cfg.n_cortex;
idx_ctx = 1:cfg.n_cortex;
idx_cb = cfg.n_cortex+(1:n_cerebellum);

communicability_all = communicability_wei(group_SC);
path_length_all = distance_wei_floyd(group_SC, 'inv');

FC_CC = group_FC(idx_ctx,idx_ctx);
FC_CB = group_FC(idx_ctx,idx_cb);
PRED_CC = cat(3, ...
    communicability_all(idx_ctx,idx_ctx), ...
    path_length_all(idx_ctx,idx_ctx), ...
    dist_all(idx_ctx,idx_ctx));
PRED_CB = cat(3, ...
    communicability_all(idx_ctx,idx_cb), ...
    path_length_all(idx_ctx,idx_cb), ...
    dist_all(idx_ctx,idx_cb));

label_ctx_A = fc1(idx_ctx)>0;
label_cb_A = fc1(idx_cb)>0;
distance_ctx = dist_all(idx_ctx,idx_ctx);
distance_cb = dist_all(idx_cb,idx_cb);

Step1 = struct();
Step1.counts = table(cfg.n_cortex, n_cerebellum, ...
    sum(label_ctx_A), sum(~label_ctx_A), ...
    sum(label_cb_A), sum(~label_cb_A), ...
    'VariableNames', {'n_cortex','n_cerebellum', ...
    'n_ctx_A','n_ctx_S','n_cb_A','n_cb_S'});
Step1.predictor_order = { ...
    'communicability','weighted_shortest_path','euclidean_distance'};
Step1.removed_original_roi = cfg.remove_original_roi;
Step1.roi_order_after_removal = find(keep_roi);
disp(Step1.counts);

modality = repmat("S",numel(fc1),1);
modality(fc1>0) = "A";
structure = [repmat("cortex",cfg.n_cortex,1); ...
    repmat("cerebellum",n_cerebellum,1)];
label_table = table((1:numel(fc1))', Step1.roi_order_after_removal, ...
    structure, fc1, modality, ...
    'VariableNames', {'processed_roi','original_roi','structure','FC1','modality'});
writetable(label_table, fullfile(cfg.output_dir, ...
    'Step1_ROI_labels.csv'));

save(fullfile(cfg.output_dir, 'Step1_inputs.mat'), ...
    'cfg','Step1','FC_CC','FC_CB','PRED_CC','PRED_CB', ...
    'label_ctx_A','label_cb_A','distance_ctx','distance_cb','-v7.3');

%% Step 2 用 fitlm 拟合完整 CC 和 CB 模型
% 计算细节：
% 对每个皮层种子使用该系统全部有效目标拟合
% z(FC) ~ z(communicability)+z(path length)+z(Euclidean distance)。
% CC 排除种子自身。后续 edSFC/PI 需要逐边预测和残差，因此不能只保存 adjusted R2。
%
% 本 section 的主要结果：
%   Step2.CC.R_adj / Step2.CB.R_adj       - 每个皮层 ROI 的总体 adjusted R2。
%   Step2.*.y、yhat、resid、valid_target  - 逐边标准化 FC、预测 FC、
%                                           残差和有效目标掩膜。
%   Step2.model_table                     - 每个 ROI 的 n、秩、R 和失败原因。

assert(exist('cfg','var')==1 && exist('FC_CC','var')==1, ...
    '请先运行 Step 1 section。');

self_index_CC = (1:cfg.n_cortex)';
Step2 = struct();
Step2.CC = fit_full_system(FC_CC,PRED_CC,self_index_CC,'CC');
Step2.CB = fit_full_system(FC_CB,PRED_CB, ...
    nan(cfg.n_cortex,1),'CB');

seed_id = (1:cfg.n_cortex)';
Step2.model_table = table(seed_id, ...
    Step2.CC.n_target,Step2.CB.n_target, ...
    Step2.CC.model_rank,Step2.CB.model_rank, ...
    Step2.CC.R_adj,Step2.CB.R_adj, ...
    Step2.CC.failure_reason,Step2.CB.failure_reason, ...
    'VariableNames', {'seed_id','n_CC','n_CB','rank_CC','rank_CB', ...
    'R_adj_CC','R_adj_CB','failure_CC','failure_CB'});

fprintf('Step 2 模型失败数：CC=%d，CB=%d。\n', ...
    sum(~isfinite(Step2.CC.R_adj)), ...
    sum(~isfinite(Step2.CB.R_adj)));
fprintf('fitlm adjusted R2 与公式重算的最大差：CC=%.3g，CB=%.3g。\n', ...
    max(abs(Step2.CC.R_adj-Step2.CC.R_formula),[],'omitnan'), ...
    max(abs(Step2.CB.R_adj-Step2.CB.R_formula),[],'omitnan'));

writetable(Step2.model_table, fullfile(cfg.output_dir, ...
    'Step2_full_model_quality.csv'));
save(fullfile(cfg.output_dir, 'Step2_full_models.mat'), ...
    'cfg','Step2','-v7.3');

%% Step 3 只计算每类端点的 B、E、edSFC、PI
% 计算细节：
% 不在 A/S 子集中重新拟合。使用 Step 2 完整模型固定的 y 和残差，
% 对 A、S 目标分别计算 B=sum(y-ybar)^2、E=sum(resid^2)、
% edSFC=1-aE/B、PI=edSFC-R。不计算 w 或 C。
% 当 B/SST<cfg.small_denominator_ratio 时，将 edSFC/PI 设为 NaN，并记录
% unstable_denominator=true；不把缺失值设为 0，也不截断负值。
%
% 本 section 的主要结果：
%   Step3.CC / Step3.CB 的 B、E、edSFC、PI - 行为种子，列1=A、列2=S。
%   Step3.seed_endpoint_table             - ROI 水平长表。
%   Step3.checks.max_abs_PI_identity_*     - PI=edSFC-R 的最大数值误差。
%   Step3.checks.n_unstable_*             - 不稳定 edSFC/PI 的数量。

assert(exist('Step2','var')==1, '请先运行 Step 2 section。');

Step3 = struct();
Step3.CC = compute_endpoint_edSFC_PI(Step2.CC,label_ctx_A, ...
    cfg.small_denominator_ratio);
Step3.CB = compute_endpoint_edSFC_PI(Step2.CB,label_cb_A, ...
    cfg.small_denominator_ratio);

Step3.seed_endpoint_table = [ ...
    endpoint_long_table_reduced(Step3.CC,Step2.CC,label_ctx_A,'CC'); ...
    endpoint_long_table_reduced(Step3.CB,Step2.CB,label_ctx_A,'CB')];

Step3.checks = table( ...
    max(abs(Step3.CC.PI-(Step3.CC.edSFC-Step2.CC.R_adj)), ...
        [],'all','omitnan'), ...
    max(abs(Step3.CB.PI-(Step3.CB.edSFC-Step2.CB.R_adj)), ...
        [],'all','omitnan'), ...
    sum(Step3.CC.unstable_denominator,'all'), ...
    sum(Step3.CB.unstable_denominator,'all'), ...
    sum(~isfinite(Step3.CC.edSFC),'all'), ...
    sum(~isfinite(Step3.CB.edSFC),'all'), ...
    'VariableNames', { ...
    'max_abs_PI_identity_CC','max_abs_PI_identity_CB', ...
    'n_unstable_CC','n_unstable_CB','n_missing_edSFC_CC','n_missing_edSFC_CB'});
disp(Step3.checks);

writetable(Step3.seed_endpoint_table, fullfile(cfg.output_dir, ...
    'Step3_seed_endpoint_edSFC_PI.csv'));
save(fullfile(cfg.output_dir, 'Step3_endpoint_edSFC_PI.mat'), ...
    'cfg','Step3','-v7.3');

%% Step 4 在四类连接内直接比较 CC 和 CB
% 计算细节：
% 按 seed_id 配对 CC 与 CB。分别在 A->A、A->S、S->A、S->S 中计算
% delta_edSFC=mean(edSFC_CB-edSFC_CC)。PI 保留 CC、CB 原始值，并计算
% PI_dav=(mean(PI_CB)-mean(PI_CC))/((SD_CB+SD_CC)/2)。成对 PI 保存在
% Step4.seed_table，供后续单独执行普通配对样本 t 检验。
% 两类统计量的空间参考区间和原始 p 值在 Step 9 生成。
%
% 本 section 的主要结果：
%   Step4.summary    - 四类的原始 PI 均值/标准差、PI_dav、
%                      delta_edSFC 和配对数。
%   Step4.seed_table - 每个种子的 CC、CB 原始 PI 和 edSFC 及 edSFC 配对差。

assert(exist('Step3','var')==1, '请先运行 Step 3 section。');

Step4 = cell_contrasts_reduced(Step3.CC,Step3.CB,label_ctx_A);
disp(Step4.summary);

writetable(Step4.summary, fullfile(cfg.output_dir, ...
    'Step4_four_cell_edSFC_PI.csv'));
writetable(Step4.seed_table, fullfile(cfg.output_dir, ...
    'Step4_seed_level_edSFC_PI.csv'));
save(fullfile(cfg.output_dir, 'Step4_direct_edSFC_PI.mat'), ...
    'cfg','Step4');

%% Step 9 只检验四个 delta_edSFC
% 计算细节：
% 使用 BrainSpace 的 compute_mem 和 moran_randomization，分别对皮层和
% 小脑 A/S 标签生成空间自相关受限替代图，并按排名恢复原 A/S 数量。
% 同一张皮层替代图同时用于 CC 种子、CC 目标和 CB 皮层种子；小脑替代图
% 只用于 CB 目标。固定完整模型的 FC、预测 FC、残差、R 和 a，只按替代
% 标签重算 B、E、edSFC 和四个 delta_edSFC。现有端点函数可同步形成 PI
% 中间量，但 PI、PI_dav 和配对 t 值均不汇总或写入空间零分布。
% 输出双侧原始 p_space；
% 本 section 不进行 FDR 校正。
%
% 本 section 的主要结果：
%   Step9.primary_table - 4 项的观察效应、零分布中位数、95%空间零分布
%                         参考区间和未校正 p_space。
%   Step9.null_stats    - n_null×4 的空间零分布。
%   Step9.PI_summary    - 四类原始 PI 均值/标准差、PI_dav 和配对种子数；
%                         不含 t 值或 PI p 值。

assert(exist('Step4','var')==1, '请先运行 Step 4 section。');
if ~isempty(cfg.brainspace_dir) && isfolder(cfg.brainspace_dir)
    addpath(genpath(cfg.brainspace_dir));
end
assert(exist('compute_mem','file')==2 && ...
    exist('moran_randomization','file')==2, ...
    ['未找到 BrainSpace 的 compute_mem 和 moran_randomization。' ...
    '请填写 cfg.brainspace_dir，或先将 BrainSpace 加入 MATLAB path。']);

n_null = cfg.n_spatial_null;
if n_null<5000
    warning(['当前 cfg.n_spatial_null=%d，小于方案建议的 5000。' ...
        '结果可用于预览；正式报告前建议重新运行至少 5000 次。'],n_null);
end

W_ctx = inverse_distance_weights(distance_ctx);
W_cb = inverse_distance_weights(distance_cb);
MEM_ctx = compute_mem(W_ctx,'spectrum','all');
MEM_cb = compute_mem(W_cb,'spectrum','all');

ctx_continuous_null = moran_randomization( ...
    double(label_ctx_A),MEM_ctx,n_null, ...
    'procedure',cfg.moran_procedure,'joint',true, ...
    'random_state',cfg.random_seed+1);
cb_continuous_null = moran_randomization( ...
    double(label_cb_A),MEM_cb,n_null, ...
    'procedure',cfg.moran_procedure,'joint',true, ...
    'random_state',cfg.random_seed+2);

ctx_continuous_null = reshape(ctx_continuous_null, ...
    numel(label_ctx_A),n_null);
cb_continuous_null = reshape(cb_continuous_null, ...
    numel(label_cb_A),n_null);

ctx_labels_null = rank_binarize( ...
    ctx_continuous_null,sum(label_ctx_A));
cb_labels_null = rank_binarize( ...
    cb_continuous_null,sum(label_cb_A));
assert(all(sum(ctx_labels_null,1)==sum(label_ctx_A)), ...
    '皮层替代标签未保持 A 数量。');
assert(all(sum(cb_labels_null,1)==sum(label_cb_A)), ...
    '小脑替代标签未保持 A 数量。');

fit_pair = struct('CC',Step2.CC,'CB',Step2.CB);
[observed_stats,statistic_names] = reduced_statistics( ...
    fit_pair,label_ctx_A,label_cb_A,cfg.small_denominator_ratio);
observed_crosscheck = max(abs( ...
    observed_stats-Step4.summary.delta_edSFC),[],'omitnan');
assert(observed_crosscheck<1e-10, ...
    ['Step 9 重算的观察统计量与 Step 4 不一致，' ...
    '最大差为 %.3g。'], observed_crosscheck);

null_stats = nan(n_null,numel(observed_stats));
progress_step = max(1,round(n_null/20));
fprintf('Step 9 空间零模型开始：%d 次，只计算 delta_edSFC。\n',n_null);
for b = 1:n_null
    null_stats(b,:) = reduced_statistics( ...
        fit_pair,ctx_labels_null(:,b),cb_labels_null(:,b), ...
        cfg.small_denominator_ratio)';
    if b==1 || mod(b,progress_step)==0 || b==n_null
        fprintf('Step 9 进度：%d/%d。\n',b,n_null);
    end
end

[null_median,null_q025,null_q975,p_space,n_valid_null] = ...
    spatial_null_summary(observed_stats,null_stats);

Step9 = struct();
Step9.statistic_names = statistic_names;
Step9.observed = observed_stats;
Step9.null_stats = null_stats;
Step9.ctx_labels_null = ctx_labels_null;
Step9.cb_labels_null = cb_labels_null;
Step9.observed_crosscheck = observed_crosscheck;
Step9.primary_table = table( ...
    statistic_names,observed_stats,null_median, ...
    null_q025,null_q975,p_space,n_valid_null, ...
    'VariableNames', {'statistic','observed','null_median', ...
    'null_q025','null_q975','p_space','n_valid_null'});

Step9.PI_summary = Step4.summary(:,{ ...
    'cell_names','n_pair_PI','mean_PI_CC','mean_PI_CB', ...
    'sd_PI_CC','sd_PI_CB','PI_dav'});
Step9.null_method = ['BrainSpace Moran spectral randomization; ' ...
    'inverse-distance weights; rank threshold preserves A/S counts'];
Step9.n_spatial_null = n_null;

disp(Step9.primary_table);
disp(Step9.PI_summary);

writetable(Step9.primary_table, fullfile(cfg.output_dir, ...
    'Step9_edSFC_spatial_null_raw_p.csv'));
writetable(Step9.PI_summary, fullfile(cfg.output_dir, ...
    'Step9_PI_effect_size_summary.csv'));
save(fullfile(cfg.output_dir, 'Step9_edSFC_spatial_null_raw_p.mat'), ...
    'cfg','Step9','-v7.3');

%% Local functions
function value = load_named_matrix(file_path,variable_name)
assert(isfile(file_path),'找不到输入文件：%s',file_path);
s = load(file_path,variable_name);
assert(isfield(s,variable_name), ...
    '文件 %s 中没有变量 %s。',file_path,variable_name);
value = s.(variable_name);
assert(isnumeric(value),'%s 必须是数值矩阵。',variable_name);
end

function result = fit_full_system(FC,PRED,self_index,system_name)
% 对每个种子拟合完整三预测变量模型，并保存逐边数据和残差。
n_seed = size(FC,1);
n_target = size(FC,2);
result = struct();
result.system = system_name;
result.y = nan(n_seed,n_target);
result.yhat = nan(n_seed,n_target);
result.resid = nan(n_seed,n_target);
result.valid_target = false(n_seed,n_target);
result.n_target = zeros(n_seed,1);
result.model_rank = nan(n_seed,1);
result.SST = nan(n_seed,1);
result.SSE = nan(n_seed,1);
result.a = nan(n_seed,1);
result.R_adj = nan(n_seed,1);
result.R_formula = nan(n_seed,1);
result.failure_reason = strings(n_seed,1);

for i = 1:n_seed
    Xi = squeeze(PRED(i,:,:));
    valid = isfinite(FC(i,:)) & all(isfinite(Xi),2)';
    if isfinite(self_index(i)) && ...
            self_index(i)>=1 && self_index(i)<=n_target
        valid(self_index(i)) = false;
    end
    cols = find(valid);
    n = numel(cols);
    result.n_target(i) = n;
    if n<=4
        result.failure_reason(i) = "n<=4";
        continue;
    end

    X = squeeze(PRED(i,cols,:));
    y = FC(i,cols)';
    if any(std(X,0,1)==0) || std(y)==0
        result.failure_reason(i) = "constant predictor or FC";
        continue;
    end

    Xz = zscore(X,0,1);
    yz = zscore(y,0,1);
    design_rank = rank([ones(n,1),Xz]);
    result.model_rank(i) = design_rank;
    if design_rank<4
        result.failure_reason(i) = "rank deficient";
        continue;
    end

    try
        mdl = fitlm(Xz,yz);
        yhat = predict(mdl,Xz);
        resid = yz-yhat;
        SST = sum((yz-mean(yz)).^2);
        SSE = sum(resid.^2);
        a = (n-1)/(n-4);

        result.y(i,cols) = yz;
        result.yhat(i,cols) = yhat;
        result.resid(i,cols) = resid;
        result.valid_target(i,cols) = true;
        result.SST(i) = SST;
        result.SSE(i) = SSE;
        result.a(i) = a;
        result.R_adj(i) = mdl.Rsquared.Adjusted;
        result.R_formula(i) = 1-a*SSE/SST;
        result.failure_reason(i) = "";
    catch ME
        result.failure_reason(i) = string(ME.identifier);
    end
end
end

function out = compute_endpoint_edSFC_PI(fit_result,target_A,ratio_tol)
% 使用固定完整模型，按目标 A/S 标签计算 B、E、edSFC、PI。
n_seed = size(fit_result.y,1);
target_A = logical(target_A(:));
assert(numel(target_A)==size(fit_result.y,2), ...
    '目标标签长度与模型目标数不一致。');

out = struct();
out.B = nan(n_seed,2);
out.E = nan(n_seed,2);
out.edSFC = nan(n_seed,2);
out.PI = nan(n_seed,2);
out.n_class = nan(n_seed,2);
out.unstable_denominator = false(n_seed,2);

for i = 1:n_seed
    valid_all = fit_result.valid_target(i,:);
    if ~isfinite(fit_result.R_adj(i)), continue; end
    ybar = mean(fit_result.y(i,valid_all));
    class_masks = {target_A',~target_A'};
    for t = 1:2
        mask = valid_all & class_masks{t};
        out.n_class(i,t) = sum(mask);
        if ~any(mask), continue; end

        B = sum((fit_result.y(i,mask)-ybar).^2);
        E = sum(fit_result.resid(i,mask).^2);
        out.B(i,t) = B;
        out.E(i,t) = E;

        ratio = B/fit_result.SST(i);
        if ~isfinite(ratio) || ratio<ratio_tol || B<=0
            out.unstable_denominator(i,t) = true;
            continue;
        end

        out.edSFC(i,t) = 1-fit_result.a(i)*E/B;
        out.PI(i,t) = out.edSFC(i,t)-fit_result.R_adj(i);
    end
end
end

function tbl = endpoint_long_table_reduced( ...
        metrics,fit_result,seed_A,system_name)
n_seed = size(metrics.B,1);
seed_id = repelem((1:n_seed)',2);
source_modality = repmat("S",2*n_seed,1);
source_modality(seed_A(seed_id)) = "A";
target_modality = repmat(["A";"S"],n_seed,1);
system = repmat(string(system_name),2*n_seed,1);
cell_name = source_modality+"_to_"+target_modality;
flatten = @(x) reshape(x.',[],1);

tbl = table(seed_id,system,source_modality,target_modality,cell_name, ...
    fit_result.n_target(seed_id),flatten(metrics.n_class), ...
    fit_result.model_rank(seed_id),fit_result.SST(seed_id), ...
    flatten(metrics.B),flatten(metrics.E),fit_result.a(seed_id), ...
    fit_result.R_adj(seed_id),flatten(metrics.edSFC),flatten(metrics.PI), ...
    flatten(metrics.unstable_denominator), ...
    'VariableNames', {'seed_id','system','source_modality', ...
    'target_modality','cell','n_total','n_class','model_rank', ...
    'SST','B','E','a','R','edSFC','PI','unstable_denominator'});
end

function out = cell_contrasts_reduced(metricsCC,metricsCB,seed_A)
cell_names = ["A_to_A";"A_to_S";"S_to_A";"S_to_S"];
source_is_A = [true;true;false;false];
target_col = [1;2;1;2];

n_pair_edSFC = zeros(4,1);
n_pair_PI = zeros(4,1);
mean_edSFC_CC = nan(4,1);
mean_edSFC_CB = nan(4,1);
delta_edSFC = nan(4,1);
mean_PI_CC = nan(4,1);
mean_PI_CB = nan(4,1);
sd_PI_CC = nan(4,1);
sd_PI_CB = nan(4,1);
PI_dav = nan(4,1);

for k = 1:4
    mask = seed_A==source_is_A(k);
    t = target_col(k);

    vq = mask & isfinite(metricsCC.edSFC(:,t)) & ...
        isfinite(metricsCB.edSFC(:,t));
    vp = mask & isfinite(metricsCC.PI(:,t)) & ...
        isfinite(metricsCB.PI(:,t));

    n_pair_edSFC(k) = sum(vq);
    n_pair_PI(k) = sum(vp);
    mean_edSFC_CC(k) = mean(metricsCC.edSFC(vq,t));
    mean_edSFC_CB(k) = mean(metricsCB.edSFC(vq,t));
    delta_edSFC(k) = mean(metricsCB.edSFC(vq,t)-metricsCC.edSFC(vq,t));
    [PI_dav(k),mean_PI_CC(k),mean_PI_CB(k),sd_PI_CC(k),sd_PI_CB(k)] = ...
        paired_dav(metricsCC.PI(vp,t),metricsCB.PI(vp,t));
end

out.summary = table(cell_names,n_pair_edSFC,n_pair_PI, ...
    mean_edSFC_CC,mean_edSFC_CB,delta_edSFC,mean_PI_CC,mean_PI_CB, ...
    sd_PI_CC,sd_PI_CB,PI_dav);

n_seed = size(metricsCC.edSFC,1);
seed_id = repelem((1:n_seed)',2);
source_modality = repmat("S",2*n_seed,1);
source_modality(seed_A(seed_id)) = "A";
target_modality = repmat(["A";"S"],n_seed,1);
cell_name = source_modality+"_to_"+target_modality;
flatten = @(x) reshape(x.',[],1);

edSFC_CC = flatten(metricsCC.edSFC);
edSFC_CB = flatten(metricsCB.edSFC);
PI_CC = flatten(metricsCC.PI);
PI_CB = flatten(metricsCB.PI);
out.seed_table = table(seed_id,source_modality,target_modality,cell_name, ...
    edSFC_CC,edSFC_CB,edSFC_CB-edSFC_CC,PI_CC,PI_CB, ...
    'VariableNames', {'seed_id','source_modality','target_modality', ...
    'cell','edSFC_CC','edSFC_CB','delta_edSFC','PI_CC','PI_CB'});
end

function [stats,names] = reduced_statistics( ...
        fit_pair,ctx_A,cb_A,ratio_tol)
% 每次替代只汇总四个 delta_edSFC；不计算 PI 检验统计量。
mCC = compute_endpoint_edSFC_PI(fit_pair.CC,ctx_A,ratio_tol);
mCB = compute_endpoint_edSFC_PI(fit_pair.CB,cb_A,ratio_tol);
cell_stats = spatial_cell_statistics(mCC,mCB,ctx_A);
stats = cell_stats.delta_edSFC;
names = ["delta_edSFC_AA";"delta_edSFC_AS";"delta_edSFC_SA";"delta_edSFC_SS"];
end

function out = spatial_cell_statistics(metricsCC,metricsCB,seed_A)
% Step 9 专用：不计算任何 PI 统计量，只计算 delta_edSFC。
source_is_A = [true;true;false;false];
target_col = [1;2;1;2];
out.delta_edSFC = nan(4,1);
for k = 1:4
    mask = seed_A==source_is_A(k);
    t = target_col(k);
    vq = mask & isfinite(metricsCC.edSFC(:,t)) & ...
        isfinite(metricsCB.edSFC(:,t));
    out.delta_edSFC(k) = mean( ...
        metricsCB.edSFC(vq,t)-metricsCC.edSFC(vq,t));
end
end

function [dav,mean_x,mean_y,sd_x,sd_y] = paired_dav(x,y)
% d_av 仅为描述性效应量；当前脚本不计算 PI 的 t 检验。
x = x(:); y = y(:);
valid = isfinite(x) & isfinite(y);
x = x(valid); y = y(valid);
mean_x = mean(x); mean_y = mean(y);
sd_x = std(x,0); sd_y = std(y,0);
denominator = (sd_x+sd_y)/2;
if numel(x)<2 || ~isfinite(denominator) || denominator<=eps
    dav = NaN;
else
    dav = (mean_y-mean_x)/denominator;
end
end

function W = inverse_distance_weights(D)
assert(ismatrix(D) && size(D,1)==size(D,2), ...
    '空间距离矩阵必须为方阵。');
D = (D+D')/2;
W = 1./D;
W(~isfinite(W)) = 0;
W(1:size(W,1)+1:end) = 0;
W = (W+W')/2;
assert(all(isfinite(W),'all') && ...
    max(abs(W-W'),[],'all')<1e-10, ...
    '逆距离权重矩阵无效或不对称。');
end

function labels = rank_binarize(values,n_A)
% 每列把数值最高的 n_A 个 ROI 设为 A，精确保留类别数。
[n_roi,n_rep] = size(values);
assert(n_A>0 && n_A<n_roi, ...
    'A 数量必须介于 1 和 nROI-1 之间。');
labels = false(n_roi,n_rep);
for b = 1:n_rep
    [~,ord] = sort(values(:,b),'descend');
    labels(ord(1:n_A),b) = true;
end
end

function [med,q025,q975,p,n_valid] = ...
        spatial_null_summary(observed,null_stats)
n_stat = numel(observed);
med = nan(n_stat,1);
q025 = med;
q975 = med;
p = med;
n_valid = zeros(n_stat,1);

for k = 1:n_stat
    x = null_stats(:,k);
    x = x(isfinite(x));
    n_valid(k) = numel(x);
    assert(~isempty(x), ...
        '统计量 %d 的空间零分布全部无效。',k);
    med(k) = median(x);
    qq = prctile(x,[2.5 97.5]);
    q025(k) = qq(1);
    q975(k) = qq(2);
    if ~isfinite(observed(k))
        continue;
    end
    p_upper = (1+sum(x>=observed(k)))/(numel(x)+1);
    p_lower = (1+sum(x<=observed(k)))/(numel(x)+1);
    p(k) = min(1,2*min(p_upper,p_lower));
end
end
