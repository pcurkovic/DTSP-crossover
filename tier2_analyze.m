function tier2_analyze(instance)
%TIER2_ANALYZE  Analyses of a tier-2 instance (no exact optima).
%   tier2_analyze('pcb442')
%
%   Uses the latest results/<instance>/ops5/run_*.
%   1. Best-known reference: per block, condition and epoch, the best tour
%      cost found by any of the five operators (results/<instance>/bestknown/
%      bestknown_file.csv). On the six core instances this reference gives the
%      same rank-shift conclusions as the exact optima (validate_bestknown.m).
%   2. Rank analyses against it: analysis_bestknown (five operators) and
%      analysis_bestknown_classic4 (H1, four classic operators).
%   3. If results/<instance>/bounds/bounds_file.csv exists (compute_lp_bounds):
%      gaps against the lower bound (analysis_lowerbound; these are upper
%      bounds on the true gaps) and the bracket width per map, best-known vs
%      bound (results/<instance>/bounds/bracket.csv).
    root = fileparts(mfilename('fullpath'));
    d = dir(fullfile(root, 'results', instance, 'ops5', 'run_*'));
    assert(~isempty(d), 'No results for %s.', instance);
    [~, k] = max([d.datenum]);
    run = fullfile(d(k).folder, d(k).name);
    bkDir = fullfile(root, 'results', instance, 'bestknown');
    if ~isfolder(bkDir), mkdir(bkDir); end
    bkFile = fullfile(bkDir, 'bestknown_file.csv');
    if ~isfile(bkFile)
        ds = tabularTextDatastore(fullfile(run, 'tracking.csv'), 'TextType', 'string');
        ds.SelectedVariableNames = {'Block', 'Condition', 'Epoch', 'BestCost'};
        ds.ReadSize = 2e6;
        parts = {};
        while hasdata(ds)
            parts{end + 1} = groupsummary(read(ds), {'Block', 'Condition', 'Epoch'}, 'min', 'BestCost'); %#ok<AGROW>
        end
        T = groupsummary(vertcat(parts{:}), {'Block', 'Condition', 'Epoch'}, 'min', 'min_BestCost');
        writetable(table(T.Block, T.Condition, T.Epoch, T.min_min_BestCost, ...
            'VariableNames', {'Block', 'Condition', 'Epoch', 'Optimum'}), bkFile);
    end
    analyze_pilot_results(run, struct('optimumFile', bkFile, 'outDir', fullfile(run, 'analysis_bestknown')));
    analyze_pilot_results(run, struct('optimumFile', bkFile, 'outDir', fullfile(run, 'analysis_bestknown_classic4'), ...
        'onlyOperators', ["PMX" "OX" "CX" "ERX"]));
    bFile = fullfile(root, 'results', instance, 'bounds', 'bounds_file.csv');
    if isfile(bFile)
        L = readtable(bFile, 'TextType', 'string');
        B = readtable(bkFile, 'TextType', 'string');
        B = renamevars(B, 'Optimum', 'BestKnown');
        Lb = renamevars(L(:, {'Block', 'Condition', 'Epoch', 'Optimum'}), 'Optimum', 'LowerBound');
        J = innerjoin(B, Lb, 'Keys', {'Block', 'Condition', 'Epoch'});
        J.BracketPct = 100 * (J.BestKnown ./ J.LowerBound - 1);
        assert(all(J.BracketPct >= -1e-9), 'A best-known tour is below the lower bound.');
        writetable(J, fullfile(root, 'results', instance, 'bounds', 'bracket.csv'));
        ch = J.Condition ~= "static" & J.Epoch >= 2;
        fprintf('%s bracket (best known vs bound): static median %.2f%%, changed maps median %.2f%%, 90th pct %.2f%%\n', ...
            instance, median(J.BracketPct(J.Condition == "static")), median(J.BracketPct(ch)), prctile(J.BracketPct(ch), 90));
        L = L(:, {'Block', 'Condition', 'Epoch', 'Optimum'});
        lbFile = fullfile(root, 'results', instance, 'bounds', 'lowerbound_reference.csv');
        writetable(L, lbFile);
        analyze_pilot_results(run, struct('optimumFile', lbFile, 'outDir', fullfile(run, 'analysis_lowerbound')));
    else
        fprintf('%s: no bounds file yet; lower-bound analysis skipped.\n', instance);
    end
end
