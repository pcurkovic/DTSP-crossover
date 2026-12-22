function compute_lp_bounds(instance, nBlocks, shard)
%COMPUTE_LP_BOUNDS  Subtour-LP lower bounds of every map of a tier-2 instance.
%   compute_lp_bounds('pcb442', 30, [i K])    shard i of K (blocks i, i+K, ...)
%   compute_lp_bounds('pcb442', 30, 'merge')  merge into bounds_file.csv
%
%   Tier-2 instances (more than 150 cities) have no exact optima. Each map
%   gets the Held-Karp bound (subtour_lp_bound), rounded up because the costs
%   are integers. The maps are regenerated exactly as in the GA study: the
%   original instance (static condition, every epoch) and makeDTSPWeights with
%   the block's environment seed 2000 + b for m = 0.10, 0.25, 0.50, 0.75.
%   Output: results/<instance>/bounds/bounds_file.csv with Block, Condition,
%   Epoch, Optimum (= lower bound; same columns as optimum_file.csv, so the
%   analysis can use it directly), Rounds, Seconds.
    root = fileparts(mfilename('fullpath'));
    addpath(root, fullfile(root, 'DTSP_Generator'));
    outDir = fullfile(root, 'results', instance, 'bounds');
    if ~isfolder(outDir), mkdir(outDir); end
    if ischar(shard) && strcmp(shard, 'merge')
        f = dir(fullfile(outDir, 'bounds_shard_*.csv'));
        T = vertcat(arrayfun(@(x) readtable(fullfile(x.folder, x.name), 'TextType', 'string'), f, 'UniformOutput', false));
        T = vertcat(T{:});
        T = sortrows(T, {'Condition', 'Block', 'Epoch'});
        assert(height(T) == nBlocks * 5 * 11, 'Expected %d rows, found %d.', nBlocks * 55, height(T));
        writetable(T, fullfile(outDir, 'bounds_file.csv'));
        fprintf('Wrote %s (%d maps, median %.1f s per LP).\n', fullfile(outDir, 'bounds_file.csv'), height(T), median(T.Seconds));
        return
    end
    coords = read_tsplib_coords(fullfile(root, 'data', [instance '.tsp']));
    D0 = floor(sqrt((coords(:, 1) - coords(:, 1).') .^ 2 + (coords(:, 2) - coords(:, 2).') .^ 2) + 0.5);
    [lb0, i0] = subtour_lp_bound(D0);
    lb0 = ceil(lb0 - 1e-6);
    fprintf('%s original map: bound %d (%.1f s)\n', instance, lb0, i0.seconds);
    mags = [0.10 0.25 0.50 0.75];
    rows = {};
    for b = shard(1):shard(2):nBlocks
        for e = 1:11
            rows(end + 1, :) = {b, "static", e, lb0, i0.rounds, i0.seconds}; %#ok<AGROW>
        end
        for k = 1:numel(mags)
            cond = string(sprintf('m%02d', round(100 * mags(k))));
            M = makeDTSPWeights(coords, mags(k), 11, 2000 + b, struct('sigmaFraction', 0.2, 'firstEpochChanged', false));
            assert(isequal(M(:, :, 1), D0));
            rows(end + 1, :) = {b, cond, 1, lb0, i0.rounds, i0.seconds}; %#ok<AGROW>
            for e = 2:11
                [lb, in] = subtour_lp_bound(M(:, :, e));
                rows(end + 1, :) = {b, cond, e, ceil(lb - 1e-6), in.rounds, in.seconds}; %#ok<AGROW>
            end
        end
        fprintf('block %d done (%s)\n', b, datestr(now, 'HH:MM'));
    end
    T = cell2table(rows, 'VariableNames', {'Block', 'Condition', 'Epoch', 'Optimum', 'Rounds', 'Seconds'});
    writetable(T, fullfile(outDir, sprintf('bounds_shard_%d.csv', shard(1))));
end
