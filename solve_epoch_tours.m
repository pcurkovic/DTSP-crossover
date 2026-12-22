function solve_epoch_tours(instance, nBlocks, shard)
%SOLVE_EPOCH_TOURS  Certified optimum AND optimal tour of every environment.
%   solve_epoch_tours('kroA100', 30, [i K])   shard i of K (run K sessions)
%   solve_epoch_tours('kroA100', 30, 'merge') check and write the data set
%
%   Rebuilds the maps of the pilot (same generator, environment seeds
%   2001.., m = 0.10/0.25/0.50/0.75, 11 epochs) and solves each with
%   solve_tsp_exact, which stops only when the MILP gap is below 1 (integer
%   costs), so every value is a proven optimum. Shard 1 also solves the
%   original map (Block 0, Condition "original", Epoch 1).
%
%   Shards append to results/<instance>/optima/tours_shard_<i>.csv
%   (Block, Condition, Epoch, Optimum, Seconds, Iterations, Cuts, Tour) and
%   are resumable. 'merge' checks every tour (a permutation of 1..n whose
%   length on the regenerated map equals the optimum), compares the values
%   with optimum_file.csv of the first run, and writes optimal_tours.csv.
    root = fileparts(mfilename('fullpath'));
    addpath(fullfile(root, 'DTSP_Generator'));
    outDir = fullfile(root, 'results', instance, 'optima');
    if ~isfolder(outDir), mkdir(outDir); end
    mags = [0.10 0.25 0.50 0.75];
    names = arrayfun(@(m) sprintf('m%02d', round(100 * m)), mags, 'UniformOutput', false);
    nEpochs = 11;
    genOpts = struct('sigmaFraction', 0.2, 'firstEpochChanged', false);
    coords = read_tsplib_coords(fullfile(root, 'data', [instance '.tsp']));
    D0 = floor(sqrt((coords(:,1) - coords(:,1).').^2 + (coords(:,2) - coords(:,2).').^2) + 0.5);
    n = size(D0, 1);

    if ischar(shard) && strcmp(shard, 'merge')
        mergeTours(outDir, instance, coords, D0, n, nBlocks, mags, names, nEpochs, genOpts);
        return
    end
    outFile = fullfile(outDir, sprintf('tours_shard_%d.csv', shard(1)));
    done = strings(0, 1);
    if isfile(outFile)
        T = readtable(outFile, 'TextType', 'string', 'Delimiter', ',');
        done = T.Block + "_" + T.Condition + "_" + T.Epoch;
    else
        fid = fopen(outFile, 'w');
        fprintf(fid, 'Block,Condition,Epoch,Optimum,Seconds,Iterations,Cuts,Tour\n');
        fclose(fid);
    end
    if shard(1) == 1 && ~any(done == "0_original_1")
        writeRow(outFile, 0, 'original', 1, D0);
    end
    groups = 1:(nBlocks * numel(mags));
    mine = groups(mod(groups - 1, shard(2)) == shard(1) - 1);
    for g = mine
        b = ceil(g / numel(mags)); d = g - (b - 1) * numel(mags);
        M = makeDTSPWeights(coords, mags(d), nEpochs, 2000 + b, genOpts);
        assert(isequal(M(:, :, 1), D0), 'Generator epoch 1 differs from the instance.');
        for e = 2:nEpochs
            if any(done == sprintf('%d_%s_%d', b, names{d}, e)), continue, end
            writeRow(outFile, b, names{d}, e, M(:, :, e));
        end
        fprintf('[%s] block %d %s done\n', instance, b, names{d});
    end
end

function writeRow(outFile, b, cond, e, D)
    [opt, tour, info] = solve_tsp_exact(D);
    fid = fopen(outFile, 'a');
    fprintf(fid, '%d,%s,%d,%d,%.2f,%d,%d,%s\n', b, cond, e, round(opt), info.seconds, ...
        info.iterations, info.cuts, strjoin(string(tour), '-'));
    fclose(fid);
end

function mergeTours(outDir, instance, coords, D0, n, nBlocks, mags, names, nEpochs, genOpts)
    files = dir(fullfile(outDir, 'tours_shard_*.csv'));
    parts = cell(numel(files), 1);
    for i = 1:numel(files)
        parts{i} = readtable(fullfile(files(i).folder, files(i).name), 'TextType', 'string', 'Delimiter', ',');
    end
    T = vertcat(parts{:});
    [~, keep] = unique(T.Block + "_" + T.Condition + "_" + T.Epoch);
    T = T(keep, :);
    expected = nBlocks * numel(mags) * (nEpochs - 1) + 1;
    assert(height(T) == expected, '%s: %d of %d maps solved.', instance, height(T), expected);

    % every tour: permutation of 1..n and its length equals the optimum
    for b = 1:nBlocks
        for d = 1:numel(mags)
            M = makeDTSPWeights(coords, mags(d), nEpochs, 2000 + b, genOpts);
            for e = 2:nEpochs
                r = T(T.Block == b & T.Condition == names{d} & T.Epoch == e, :);
                checkTour(r, M(:, :, e), n);
            end
        end
    end
    checkTour(T(T.Condition == "original", :), D0, n);

    % compare with the first run (default tolerance)
    O = readtable(fullfile(outDir, 'optimum_file.csv'), 'TextType', 'string');
    C = T(T.Condition ~= "original", :);
    J = innerjoin(C, O, 'Keys', {'Block', 'Condition', 'Epoch'}, 'RightVariables', 'Optimum');
    diffs = J.Optimum_C - J.Optimum_O;
    opt0 = T.Optimum(T.Condition == "original");
    fprintf('%s: %d maps, all tours valid; original optimum %d (first run %d).\n', instance, height(T), ...
        opt0, O.Optimum(find(O.Condition == "static", 1)));
    fprintf('%s: %d optima differ from the first run (largest difference %d); median %d cut rounds, %d cuts, %.2f s.\n', ...
        instance, nnz(diffs), max(abs(diffs)), round(median(T.Iterations)), round(median(T.Cuts)), median(T.Seconds));
    if any(diffs)
        writetable(J(diffs ~= 0, :), fullfile(outDir, 'optima_changed_by_certified_solve.csv'));
    end
    T = sortrows(T, {'Condition', 'Block', 'Epoch'});
    writetable(T, fullfile(outDir, 'optimal_tours.csv'));
    fprintf('Wrote %s\n', fullfile(outDir, 'optimal_tours.csv'));
end

function checkTour(r, D, n)
    assert(height(r) == 1, 'Missing or duplicate map.');
    t = double(split(r.Tour, '-')).';
    assert(isequal(sort(t), 1:n), 'Tour is not a permutation (block %d, %s, epoch %d).', r.Block, r.Condition, r.Epoch);
    L = sum(D(sub2ind(size(D), t, t([2:end 1]))));
    assert(L == r.Optimum, 'Tour length %d differs from the optimum %d (block %d, %s, epoch %d).', ...
        L, r.Optimum, r.Block, r.Condition, r.Epoch);
end
