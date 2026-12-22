function results = analyze_pilot_results(resultsDir, opts)
%ANALYZE_PILOT_RESULTS  Normalised gap, recovery time, ranks and tests.
%
%   results = analyze_pilot_results(resultsDir)
%   results = analyze_pilot_results(resultsDir, opts)
%
%   resultsDir : folder that contains tracking.csv (columns Block, Condition,
%                Operator, Epoch, Batch, TourEvaluations, BestCost)
%   opts (all optional):
%     operators    string array, display order (default PMX OX CX ERX AEX;
%                  operators found in the data but not listed are appended)
%     conditions   string array of conditions to analyse (default: all in the
%                  data, static first; e.g. static m10 m25 m50 m75)
%     firstEpoch   first epoch analysed (default 2; epoch 1 is identical in
%                  every condition)
%     threshold    recovery threshold in percent above the reference (default 5)
%     nBoot        bootstrap resamples over blocks (default 2000)
%     nPerm        sign-flip permutations for the rank-shift test (default 10000)
%     seed         RNG seed for the bootstrap (default 1; permutations use seed+1)
%     optimumFile  optional CSV with columns Block, Condition, Epoch, Optimum.
%                  If given, gaps are measured against these exact optima.
%                  Otherwise the reference is the best cost found by ANY
%                  operator in that block, condition and epoch.
%     outDir       output folder (default <resultsDir>/analysis)
%     onlyOperators analyse only these operators (e.g. the four classic ones
%                  of a five-operator run); default: all in the data
%
%   Metrics per run and epoch (all in percent above the reference):
%     FinalGap     gap at the last generation of the epoch
%     MeanGap      mean gap over all generations of the epoch (tracking quality)
%     RecoveryGens first generation with gap <= threshold; if never reached it
%                  is set to (generations per epoch + 1)
%   Epoch values are averaged to one score per block, operator and condition.
%   quantiles.csv gives Q0.10 (peak), Q0.50 (median) and Q0.90 (bad case) of
%   these block scores, as proposed by Ivkovic, Jakobovic and Golub (2016).
%   Blocks are the statistical unit: Friedman test with the Iman-Davenport
%   correction, Kendall's W, Holm-corrected Wilcoxon signed-rank tests, and a
%   bootstrap interval for the static-vs-dynamic rank agreement (Kendall tau).
%
%   Needs the Statistics and Machine Learning Toolbox.
%   UNTESTED in MATLAB: check the printed tables against run_summary.csv.

    if nargin < 1 || isempty(resultsDir), resultsDir = pwd; end
    if nargin < 2, opts = struct(); end
    opts = setDefaults(opts, resultsDir);
    if ~exist(opts.outDir, 'dir'), mkdir(opts.outDir); end

    % ---------------- load and prepare ----------------
    T = readtable(fullfile(resultsDir, 'tracking.csv'));
    T.Condition = string(T.Condition);
    T.Operator  = string(T.Operator);
    if ~isempty(opts.onlyOperators)        % e.g. the primary analysis on four operators
        T = T(ismember(T.Operator, opts.onlyOperators), :);
    end
    T = T(T.Epoch >= opts.firstEpoch, :);
    found = unique(T.Operator, 'stable');
    ops = [opts.operators(ismember(opts.operators, found)), ...
           setdiff(found(:).', opts.operators, 'stable')];
    K = numel(ops);
    if isempty(opts.conditions)
        % Every condition in the data, static first, then in file order.
        found = unique(T.Condition, 'stable').';
        conds = [found(found == "static"), found(found ~= "static")];
    else
        conds = opts.conditions(ismember(opts.conditions, unique(T.Condition)));
    end

    if strlength(opts.optimumFile) > 0
        O = readtable(opts.optimumFile);
        O.Condition = string(O.Condition);
        T = join(T, O(:, {'Block', 'Condition', 'Epoch', 'Optimum'}), ...
            'Keys', {'Block', 'Condition', 'Epoch'});
        T.Ref = T.Optimum;
    else
        g = findgroups(T.Block, T.Condition, T.Epoch);
        refv = splitapply(@min, T.BestCost, g);
        T.Ref = refv(g);
    end
    T.Gap = 100 * (T.BestCost ./ T.Ref - 1);
    T = sortrows(T, {'Condition', 'Block', 'Operator', 'Epoch', 'Batch'});
    maxBatch = max(T.Batch);

    % ---------------- per run and epoch ----------------
    [g, cond, blk, op, ep] = findgroups(T.Condition, T.Block, T.Operator, T.Epoch);
    FinalGap = splitapply(@(x) x(end), T.Gap, g);
    MeanGap = splitapply(@mean, T.Gap, g);
    RecoveryGens = splitapply(@(gap, b) firstBelow(gap, b, opts.threshold, maxBatch), ...
        T.Gap, T.Batch, g);
    M = table(cond, blk, op, ep, FinalGap, MeanGap, RecoveryGens);

    % ---------------- one score per block ----------------
    [gb, bCond, bBlk, bOp] = findgroups(M.cond, M.blk, M.op);
    B = table(bCond, bBlk, bOp, ...
        splitapply(@mean, M.FinalGap, gb), splitapply(@mean, M.MeanGap, gb), ...
        splitapply(@mean, M.RecoveryGens, gb), ...
        splitapply(@(r) mean(r > maxBatch), M.RecoveryGens, gb), ...
        'VariableNames', {'Condition', 'Block', 'Operator', 'FinalGap', 'MeanGap', ...
        'RecoveryGens', 'NeverRecovered'});
    writetable(B, fullfile(opts.outDir, 'block_scores.csv'));

    metrics = {'FinalGap', 'MeanGap', 'RecoveryGens'};
    blocks = unique(B.Block);
    nB = numel(blocks);

    % ---------------- quantiles over blocks (Ivkovic et al. 2016) ----------------
    % One value per block (run); lower is better for every metric, so
    % Q0.10 = peak, Q0.50 = median and Q0.90 = bad-case performance.
    qLevels = [0.10 0.50 0.90];
    qRows = {};
    for c = 1:numel(conds)
        for m = 1:numel(metrics)
            for k = 1:K
                v = B.(metrics{m})(B.Condition == conds(c) & B.Operator == ops(k));
                q = quantile(v, qLevels);
                qRows(end+1, :) = {conds(c), metrics{m}, ops(k), numel(v), ...
                    q(1), q(2), q(3), mean(v)}; %#ok<AGROW>
            end
        end
    end
    quantileTable = cell2table(qRows, 'VariableNames', {'Condition', 'Metric', 'Operator', ...
        'Blocks', 'Q10_peak', 'Q50_median', 'Q90_badCase', 'Mean'});
    writetable(quantileTable, fullfile(opts.outDir, 'quantiles.csv'));

    % ---------------- statistics ----------------
    summaryRows = {};
    friedRows = {};
    pairRows = {};
    meanRanks = struct();
    X = struct();
    for c = 1:numel(conds)
        for m = 1:numel(metrics)
            Xcm = blockMatrix(B, conds(c), metrics{m}, ops, blocks);
            X.(conds(c) + "_" + metrics{m}) = Xcm;
            fs = friedmanStats(Xcm);
            meanRanks.(conds(c) + "_" + metrics{m}) = fs.meanRank;
            friedRows(end+1, :) = {conds(c), metrics{m}, nB, fs.chi2, fs.p, fs.W, ...
                fs.IDF, fs.pID}; %#ok<AGROW>

            pairs = nchoosek(1:K, 2);
            p = nan(size(pairs, 1), 1);
            md = nan(size(pairs, 1), 1);
            for i = 1:size(pairs, 1)
                a = Xcm(:, pairs(i, 1));
                b = Xcm(:, pairs(i, 2));
                md(i) = median(a - b);
                try
                    p(i) = signrank(a, b);
                catch
                    p(i) = 1;
                end
            end
            padj = holm(p);
            for i = 1:size(pairs, 1)
                pairRows(end+1, :) = {conds(c), metrics{m}, ops(pairs(i, 1)), ...
                    ops(pairs(i, 2)), md(i), p(i), padj(i)}; %#ok<AGROW>
            end
            for k = 1:K
                summaryRows(end+1, :) = {conds(c), metrics{m}, ops(k), mean(Xcm(:, k)), ...
                    median(Xcm(:, k)), fs.meanRank(k)}; %#ok<AGROW>
            end
        end
    end
    summary = cell2table(summaryRows, 'VariableNames', ...
        {'Condition', 'Metric', 'Operator', 'MeanOverBlocks', 'MedianOverBlocks', 'MeanRank'});
    fried = cell2table(friedRows, 'VariableNames', ...
        {'Condition', 'Metric', 'Blocks', 'ChiSquare', 'pFriedman', 'KendallW', ...
        'ImanDavenportF', 'pImanDavenport'});
    pairwise = cell2table(pairRows, 'VariableNames', ...
        {'Condition', 'Metric', 'Operator1', 'Operator2', 'MedianDiff1Minus2', ...
        'pRaw', 'pHolm'});
    writetable(summary, fullfile(opts.outDir, 'operator_summary.csv'));
    writetable(fried, fullfile(opts.outDir, 'friedman_summary.csv'));
    writetable(pairwise, fullfile(opts.outDir, 'pairwise_holm.csv'));

    % ---------------- static vs each dynamic condition: rank agreement --------
    agreeRows = {};
    dynConds = conds(conds ~= "static");
    if any(conds == "static") && ~isempty(dynConds)
        previousRng = rng;
        restoreRng = onCleanup(@() rng(previousRng));
        rng(opts.seed, 'twister');
        for d = 1:numel(dynConds)
            for m = 1:numel(metrics)
                Xs = X.("static_" + metrics{m});
                Xd = X.(dynConds(d) + "_" + metrics{m});
                tau = kendallTau(mean(tiedrank(Xs.').', 1), mean(tiedrank(Xd.').', 1));
                boot = nan(opts.nBoot, 1);
                for r = 1:opts.nBoot
                    idx = randi(nB, nB, 1);
                    boot(r) = kendallTau(mean(tiedrank(Xs(idx, :).').', 1), ...
                        mean(tiedrank(Xd(idx, :).').', 1));
                end
                boot = boot(~isnan(boot));
                if isempty(boot), ci = [NaN NaN]; else, ci = prctile(boot, [2.5 97.5]); end
                agreeRows(end+1, :) = {dynConds(d), metrics{m}, tau, ci(1), ci(2)}; %#ok<AGROW>
            end
        end
        agree = cell2table(agreeRows, 'VariableNames', ...
            {'Condition', 'Metric', 'KendallTau', 'CI95Low', 'CI95High'});
        writetable(agree, fullfile(opts.outDir, 'rank_agreement.csv'));
    else
        agree = table();
    end

    % ---------------- rank shifts: does the ranking change? ----------------
    % Within each block, operators are ranked in static and in condition c.
    % Shift d(b,k) = rank in c - rank in static (positive = worse in c).
    % Global test: H0 says static and c are exchangeable within a block, so
    % each block's whole shift vector may flip sign. Statistic S = sum over
    % operators of (mean shift)^2; Monte Carlo sign-flip permutation test.
    % Per operator: Wilcoxon signed-rank test of d(:,k), Holm-corrected over
    % the K operators of one condition and metric.
    shiftRows = {};
    globalRows = {};
    if any(conds == "static") && ~isempty(dynConds)
        previousRng2 = rng;
        restoreRng2 = onCleanup(@() rng(previousRng2));
        rng(opts.seed + 1, 'twister');
        for d = 1:numel(dynConds)
            for m = 1:numel(metrics)
                Rs = tiedrank(X.("static_" + metrics{m}).').';
                Rd = tiedrank(X.(dynConds(d) + "_" + metrics{m}).').';
                Dlt = Rd - Rs;                              % blocks x operators
                S = sum(mean(Dlt, 1) .^ 2);
                flips = 2 * (rand(nB, opts.nPerm) < 0.5) - 1;  % +-1 per block
                Sperm = sum((flips.' * Dlt / nB) .^ 2, 2);
                pGlobal = (1 + sum(Sperm >= S - 1e-12)) / (opts.nPerm + 1);
                globalRows(end+1, :) = {dynConds(d), metrics{m}, nB, S, pGlobal}; %#ok<AGROW>
                p = ones(K, 1);
                for k = 1:K
                    if any(Dlt(:, k) ~= 0)
                        try
                            p(k) = signrank(Dlt(:, k));
                        catch
                            p(k) = 1;
                        end
                    end
                end
                padj = holm(p);
                for k = 1:K
                    shiftRows(end+1, :) = {dynConds(d), metrics{m}, ops(k), ...
                        mean(Rs(:, k)), mean(Rd(:, k)), mean(Dlt(:, k)), ...
                        mean(Dlt(:, k) > 0), mean(Dlt(:, k) < 0), p(k), padj(k)}; %#ok<AGROW>
                end
            end
        end
        shiftTests = cell2table(shiftRows, 'VariableNames', {'Condition', 'Metric', ...
            'Operator', 'StaticMeanRank', 'DynamicMeanRank', 'MeanShift', ...
            'ShareWorse', 'ShareBetter', 'pWilcoxon', 'pHolm'});
        shiftGlobal = cell2table(globalRows, 'VariableNames', {'Condition', 'Metric', ...
            'Blocks', 'SumSquaredMeanShift', 'pPermutation'});
        % Holm over the dynamic conditions, separately for each metric (the
        % primary metric is MeanGap = offline performance). The paper reports
        % pHolm; pBonferroni is kept so that older scripts still run.
        shiftGlobal.pBonferroni = min(1, shiftGlobal.pPermutation * numel(dynConds));
        shiftGlobal.pHolm = nan(height(shiftGlobal), 1);
        for m = 1:numel(metrics)
            sel = strcmp(string(shiftGlobal.Metric), metrics{m});
            if any(sel)
                shiftGlobal.pHolm(sel) = holm(shiftGlobal.pPermutation(sel));
            end
        end
        writetable(shiftTests, fullfile(opts.outDir, 'rank_shift_tests.csv'));
        writetable(shiftGlobal, fullfile(opts.outDir, 'rank_shift_global.csv'));
    else
        shiftTests = table();
        shiftGlobal = table();
    end

    % ---------------- curves: mean gap per generation ----------------
    [~, opIdx] = ismember(T.Operator, ops);
    fig = figure('Visible', 'off', 'Position', [100 100 900 350 * numel(conds)]);
    for c = 1:numel(conds)
        sel = T.Condition == conds(c);
        curves = accumarray([opIdx(sel), T.Batch(sel)], T.Gap(sel), ...
            [K, maxBatch], @mean);
        subplot(numel(conds), 1, c);
        plot(1:maxBatch, curves.', 'LineWidth', 1.2);
        grid on;
        xlabel('Generation within epoch');
        ylabel('Mean gap (%)');
        title(sprintf('%s: mean gap to reference (epochs >= %d)', conds(c), opts.firstEpoch));
        legend(ops, 'Location', 'northeast');
    end
    saveas(fig, fullfile(opts.outDir, 'gap_curves.png'));
    close(fig);

    % ---------------- report ----------------
    fprintf('\nBlocks: %d | operators: %s | epochs >= %d | reference: %s\n', nB, ...
        strjoin(ops, ', '), opts.firstEpoch, ternary(strlength(opts.optimumFile) > 0, ...
        'exact optima', 'best found by any operator'));
    disp(summary);
    disp(fried);
    disp(pairwise);
    if ~isempty(agree), disp(agree); end
    if ~isempty(shiftGlobal)
        fprintf('Rank shifts vs static (sign-flip permutation test, %d permutations):\n', opts.nPerm);
        disp(shiftGlobal);
        disp(shiftTests);
    end
    fprintf('Files written to %s\n', opts.outDir);
    if nB < 15
        fprintf(['NOTE: with %d blocks a Wilcoxon signed-rank test cannot give p below ' ...
            '%.4f, so treat these results as descriptive.\n'], nB, 2 / 2^nB);
    end

    results = struct('blockScores', B, 'summary', summary, 'friedman', fried, ...
        'pairwise', pairwise, 'agreement', agree, 'rankShiftGlobal', shiftGlobal, ...
        'rankShiftTests', shiftTests, 'quantiles', quantileTable, 'runs', M);
end

% ======================= helpers =======================

function opts = setDefaults(opts, resultsDir)
    d = struct('operators', ["PMX", "OX", "CX", "ERX", "EAX", "AEX"], 'onlyOperators', strings(1, 0), ...
        'conditions', strings(1, 0), 'firstEpoch', 2, 'threshold', 5, ...
        'nBoot', 2000, 'nPerm', 10000, 'seed', 1, 'optimumFile', "", ...
        'outDir', fullfile(resultsDir, 'analysis'));
    f = fieldnames(d);
    for i = 1:numel(f)
        if ~isfield(opts, f{i}) || isempty(opts.(f{i})), opts.(f{i}) = d.(f{i}); end
    end
    opts.operators = string(opts.operators);
    opts.onlyOperators = string(opts.onlyOperators);
    opts.conditions = string(opts.conditions);
    opts.optimumFile = string(opts.optimumFile);
end

function r = firstBelow(gap, b, thr, maxBatch)
    i = find(gap <= thr, 1);
    if isempty(i), r = maxBatch + 1; else, r = b(i); end
end

function X = blockMatrix(B, cond, metric, ops, blocks)
    X = nan(numel(blocks), numel(ops));
    for k = 1:numel(ops)
        for i = 1:numel(blocks)
            row = B.Condition == cond & B.Block == blocks(i) & B.Operator == ops(k);
            if any(row), X(i, k) = B.(metric)(find(row, 1)); end
        end
    end
    assert(~any(isnan(X(:))), 'Missing results for %s / %s.', cond, metric);
end

function s = friedmanStats(X)
    [nB, K] = size(X);
    R = tiedrank(X.').';                      % ranks within each block (row)
    s.meanRank = mean(R, 1);
    s.chi2 = 12 * nB / (K * (K + 1)) * (sum(s.meanRank .^ 2) - K * (K + 1) ^ 2 / 4);
    s.p = chi2cdf(s.chi2, K - 1, 'upper');
    s.W = s.chi2 / (nB * (K - 1));
    s.IDF = (nB - 1) * s.chi2 / (nB * (K - 1) - s.chi2);
    s.pID = fcdf(s.IDF, K - 1, (K - 1) * (nB - 1), 'upper');
end

function adj = holm(p)
    m = numel(p);
    [ps, ord] = sort(p(:));
    a = (m - (1:m).' + 1) .* ps;
    a = min(1, cummax(a));
    adj = zeros(m, 1);
    adj(ord) = a;
end

function tau = kendallTau(a, b)
    if numel(unique(a)) < 2 || numel(unique(b)) < 2
        tau = NaN;
    else
        tau = corr(a(:), b(:), 'Type', 'Kendall');
    end
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
