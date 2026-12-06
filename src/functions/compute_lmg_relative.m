function stats = compute_lmg_relative(X, y)
% COMPUTE_LMG_RELATIVE
% Compute standardized beta, R2, LMG, and relative importance.
%
% INPUT
%   X : n x p predictor matrix
%   y : n x 1 response vector
%
% OUTPUT (struct)
%   stats.beta          standardized beta coefficients
%   stats.R2            full model ordinary R2
%   stats.LMG           absolute LMG contributions
%   stats.LMG_relative  LMG normalized by total R2 (recommended)
%
% This implementation is designed for ROI-wise linear models.

% ---------- basic check ----------
y = y(:);
[n, p] = size(X);

if size(y,1) ~= n
    error('Size mismatch between y and X.');
end

% ---------- fit full model ----------
tbl = array2table([y X]);
varNames = ["y", "x" + string(1:p)];
tbl.Properties.VariableNames = varNames;

formula = "y ~ " + strjoin("x" + string(1:p), " + ");
mdl_full = fitlm(tbl, formula);
R2_full = mdl_full.Rsquared.Ordinary;

% ---------- standardized beta (reference only) ----------
Xz = zscore(X);
yz = zscore(y);
mdl_std = fitlm(Xz, yz);
beta_std = mdl_std.Coefficients.Estimate(2:end);

% ---------- compute LMG ----------
LMG = zeros(1, p);

perm_index = perms(1:p);
nPerm = size(perm_index, 1);

for k = 1:nPerm
    order = perm_index(k, :);
    S = [];

    R2_prev = 0;

    for j = 1:p
        S = [S order(j)];

        R2_curr = local_compute_R2(y, X(:, S));

        delta = R2_curr - R2_prev;
        LMG(order(j)) = LMG(order(j)) + delta;

        R2_prev = R2_curr;
    end
end

LMG = LMG / nPerm;

% ---------- relative importance ----------
if R2_full > 0
    LMG_relative = LMG / R2_full;
else
    LMG_relative = nan(size(LMG));
end

% ---------- pack output ----------
stats.beta = beta_std(:)';
stats.R2 = R2_full;
stats.LMG = LMG(:)';
stats.LMG_relative = LMG_relative(:)';

end


% ============================================================
function R2 = local_compute_R2(y, Xsub)
% Compute ordinary R2 using fitlm for a subset of predictors

tbl = array2table([y Xsub]);
p = size(Xsub, 2);

varNames = ["y", "x" + string(1:p)];
tbl.Properties.VariableNames = varNames;

formula = "y ~ " + strjoin("x" + string(1:p), " + ");
mdl = fitlm(tbl, formula);
R2 = mdl.Rsquared.Ordinary;

end
