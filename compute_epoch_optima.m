function outFile = compute_epoch_optima(instance, nBlocks, shard)
%COMPUTE_EPOCH_OPTIMA  Exact optimum of every environment of the dynamic pilot.
%   compute_epoch_optima('kroA100', 30)          all maps in this session
%   compute_epoch_optima('kroA100', 30, [i K])   shard i of K (run K sessions)
%   compute_epoch_optima('kroA100', 30, 'merge') write the optimum file
%
%   Rebuilds exactly the cost matrices of run_berlin52_pilot (same generator,
%   same environment seeds 2001.., same m values and nEpochs) and solves each
%   changed map with solve_tsp_exact (intlinprog). The maps depend only on the
%   block and m, not on the operator, so there are nBlocks x 4 x 10 changed
%   maps plus the original instance.
%
%   Shards append one line per solved map to
%   results/<instance>/optima/optima_shard_<i>.csv and skip maps already
%   there, so an interrupted shard can simply be restarted.
%   'merge' writes results/<instance>/optima/optimum_file.csv with columns
%   Block, Condition, Epoch, Optimum for analyze_pilot_results(...,
%   struct('optimumFile', ...)): static and epoch 1 use the original optimum.
    if nargin < 2 || isempty(nBlocks), nBlocks = 30; end
    if nargin < 3 || isempty(shard), shard = [1 1]; end
    root = fileparts(mfilename('fullpath'));
    addpath(fullfile(root, 'DTSP_Generator'));
    outDir = fullfile(root, 'results', instance, 'optima');
    [ok, msg] = mkdir(outDir);
    assert(ok, '%s', msg);

    % --- the pilot's design (keep in sync with run_berlin52_pilot) ---
    mags = [0.10 0.25 0.50 0.75];
    names = arrayfun(@(m) sprintf('m%02d', round(100 * m)), mags, 'UniformOutput', false);
    nEpochs = 11;
    genOpts = struct('sigmaFraction', 0.2, 'firstEpochChanged', false);
    environmentSeeds = 2001:(2000 + nBlocks);

    coords = read_tsplib_coords(fullfile(root, 'data', [instance '.tsp']));
    D0 = floor(sqrt((coords(:,1) - coords(:,1).').^2 + (coords(:,2) - coords(:,2).').^2) + 0.5);

    if ischar(shard) && strcmp(shard, 'merge')
        outFile = mergeOptima(outDir, instance, D0, nBlocks, names, nEpochs);
        return
    end
    shardI = shard(1);
    shardK = shard(2);
    outFile = fullfile(outDir, sprintf('optima_shard_%d.csv', shardI));
    done = readDone(outFile);
    if ~isfile(outFile)
        fid = fopen(outFile, 'w');
        fprintf(fid, 'Block,Condition,Epoch,Optimum,Seconds\n');
        fclose(fid);
    end

    groups = 1:(nBlocks * numel(mags));               % one group = block x m
    mine = groups(mod(groups - 1, shardK) == shardI - 1);
    fprintf('%s shard %d of %d: %d block x m groups, %d maps already solved.\n', ...
        instance, shardI, shardK, numel(mine), size(done, 1));
    started = tic;
    nSolved = 0;
    for g = mine
        block = ceil(g / numel(mags));
        d = g - (block - 1) * numel(mags);
        M = makeDTSPWeights(coords, mags(d), nEpochs, environmentSeeds(block), genOpts);
        assert(isequal(M(:, :, 1), D0), 'Generator epoch 1 differs from the instance.');
        for epoch = 2:nEpochs
            if any(done.Block == block & strcmp(done.Condition, names{d}) & done.Epoch == epoch)
                continue
            end
            [opt, ~, info] = solve_tsp_exact(M(:, :, epoch));
            fid = fopen(outFile, 'a');
            fprintf(fid, '%d,%s,%d,%d,%.2f\n', block, names{d}, epoch, round(opt), info.seconds);
            fclose(fid);
            nSolved = nSolved + 1;
            fprintf('[%s] block %2d %s epoch %2d: optimum %d (%.1f s)\n', ...
                instance, block, names{d}, epoch, round(opt), info.seconds);
        end
    end
    fprintf('%s shard %d of %d finished: %d maps solved in %.1f minutes.\n', ...
        instance, shardI, shardK, nSolved, toc(started) / 60);
end

function done = readDone(file)
    done = table(zeros(0, 1), cell(0, 1), zeros(0, 1), 'VariableNames', {'Block', 'Condition', 'Epoch'});
    if isfile(file)
        T = readtable(file, 'TextType', 'char', 'Delimiter', ',');
        if height(T) > 0
            done = T(:, {'Block', 'Condition', 'Epoch'});
            done.Condition = cellstr(done.Condition);
        end
    end
end

function outFile = mergeOptima(outDir, instance, D0, nBlocks, names, nEpochs)
    files = dir(fullfile(outDir, 'optima_shard_*.csv'));
    parts = cell(numel(files), 1);
    for i = 1:numel(files)
        parts{i} = readtable(fullfile(files(i).folder, files(i).name), 'TextType', 'char');
    end
    T = vertcat(parts{:});
    T = unique(T(:, {'Block', 'Condition', 'Epoch', 'Optimum'}), 'rows');
    expected = nBlocks * numel(names) * (nEpochs - 1);
    assert(height(T) == expected, '%s: %d of %d changed maps solved.', instance, height(T), expected);
    opt0 = solve_tsp_exact(D0);
    fprintf('%s: original optimum %d.\n', instance, round(opt0));
    % static (every epoch) and epoch 1 of every dynamic condition = original map
    [b, e] = ndgrid(1:nBlocks, 1:nEpochs);
    S = table(b(:), repmat({'static'}, numel(b), 1), e(:), repmat(round(opt0), numel(b), 1), ...
        'VariableNames', {'Block', 'Condition', 'Epoch', 'Optimum'});
    rows = {S};
    for d = 1:numel(names)
        rows{end+1} = table((1:nBlocks).', repmat(names(d), nBlocks, 1), ones(nBlocks, 1), ...
            repmat(round(opt0), nBlocks, 1), 'VariableNames', {'Block', 'Condition', 'Epoch', 'Optimum'}); %#ok<AGROW>
    end
    T.Condition = cellstr(T.Condition);
    out = sortrows(vertcat(rows{:}, T), {'Condition', 'Block', 'Epoch'});
    outFile = fullfile(outDir, 'optimum_file.csv');
    writetable(out, outFile);
    fprintf('Wrote %s (%d rows).\n', outFile, height(out));
end
