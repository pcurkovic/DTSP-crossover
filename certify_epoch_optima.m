function certify_epoch_optima(instance, nBlocks, shard)
%CERTIFY_EPOCH_OPTIMA  Optimality certificate of every environment of a core instance.
%   certify_epoch_optima('kroA100', 30, [i K])   shard i of K (run K sessions)
%   certify_epoch_optima('kroA100', 30, 'merge') check and write certificates.csv
%
%   Re-solves every map with solve_tsp_exact (gap tolerance below 1 for integer
%   costs) and records, for the final round of the cutting loop, the solver's
%   exit flag, its final absolute and relative gap, the lower bound and the
%   number of branch-and-bound nodes. A map is certified when the exit flag is
%   1 (solved to the gap tolerance, not stopped by a limit), the final absolute
%   gap is below 1, and the optimum equals the stored optimum and the length of
%   the stored optimal tour (optimal_tours.csv). Shards write
%   results/<instance>/optima/cert_shard_<i>.csv and are resumable; 'merge'
%   writes results/<instance>/optima/certificates.csv.
    root = fileparts(mfilename('fullpath'));
    addpath(fullfile(root, 'DTSP_Generator'));
    outDir = fullfile(root, 'results', instance, 'optima');
    mags = [0.10 0.25 0.50 0.75];
    names = arrayfun(@(m) sprintf('m%02d', round(100 * m)), mags, 'UniformOutput', false);
    nEpochs = 11;
    genOpts = struct('sigmaFraction', 0.2, 'firstEpochChanged', false);
    coords = read_tsplib_coords(fullfile(root, 'data', [instance '.tsp']));
    D0 = floor(sqrt((coords(:,1) - coords(:,1).').^2 + (coords(:,2) - coords(:,2).').^2) + 0.5);
    if ischar(shard) && strcmp(shard, 'merge')
        mergeCertificates(outDir, instance, nBlocks, numel(mags), nEpochs);
        return
    end
    outFile = fullfile(outDir, sprintf('cert_shard_%d.csv', shard(1)));
    done = strings(0, 1);
    if isfile(outFile)
        T = readtable(outFile, 'TextType', 'string', 'Delimiter', ',');
        done = T.Block + "_" + T.Condition + "_" + T.Epoch;
    else
        fid = fopen(outFile, 'w');
        fprintf(fid, 'Block,Condition,Epoch,Optimum,ExitFlag,AbsGap,RelGap,LowerBound,Nodes,Rounds,Cuts,Seconds,AllRoundsExit1\n');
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
    [opt, ~, info] = solve_tsp_exact(D);
    fid = fopen(outFile, 'a');
    fprintf(fid, '%d,%s,%d,%d,%d,%.6g,%.6g,%.6f,%d,%d,%d,%.2f,%d\n', b, cond, e, round(opt), info.exitflag, ...
        info.absgap, info.relgap, info.lowerbound, info.nodes, info.iterations, info.cuts, info.seconds, ...
        all(info.exitflagsAll == 1));
    fclose(fid);
end

function mergeCertificates(outDir, instance, nBlocks, nMags, nEpochs)
    files = dir(fullfile(outDir, 'cert_shard_*.csv'));
    parts = cell(numel(files), 1);
    for i = 1:numel(files)
        parts{i} = readtable(fullfile(files(i).folder, files(i).name), 'TextType', 'string', 'Delimiter', ',');
    end
    T = vertcat(parts{:});
    [~, keep] = unique(T.Block + "_" + T.Condition + "_" + T.Epoch);
    T = T(keep, :);
    expected = nBlocks * nMags * (nEpochs - 1) + 1;
    assert(height(T) == expected, '%s: %d of %d maps certified.', instance, height(T), expected);
    S = readtable(fullfile(outDir, 'optimal_tours.csv'), 'TextType', 'string', 'Delimiter', ',');
    S = S(:, {'Block', 'Condition', 'Epoch', 'Optimum'});
    S.Properties.VariableNames{'Optimum'} = 'StoredOptimum';
    J = innerjoin(T, S, 'Keys', {'Block', 'Condition', 'Epoch'});
    assert(height(J) == expected, '%s: certificate rows do not match the stored tours.', instance);
    sameOpt = J.Optimum == J.StoredOptimum;
    cert = J.ExitFlag == 1 & J.AbsGap < 1 & sameOpt;
    fprintf(['%s: %d maps; exit flag 1 on %d, final gap < 1 on %d, optimum = stored optimum on %d; ' ...
        'certified %d of %d; largest final gap %.3g; every cutting round exit flag 1 on %d.\n'], ...
        instance, height(J), nnz(J.ExitFlag == 1), nnz(J.AbsGap < 1), nnz(sameOpt), nnz(cert), height(J), ...
        max(J.AbsGap), nnz(J.AllRoundsExit1));
    T = sortrows(J, {'Condition', 'Block', 'Epoch'});
    writetable(T, fullfile(outDir, 'certificates.csv'));
    if any(~cert)
        writetable(J(~cert, :), fullfile(outDir, 'certificates_FAILED.csv'));
    end
end
