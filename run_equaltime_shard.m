function run_equaltime_shard(instance, shard, nBlocks)
%RUN_EQUALTIME_SHARD  Equal-time experiment, one MATLAB session's share.
%   run_equaltime_shard('kroA100', [i K])         shard i of K, 30 blocks
%   run_equaltime_shard('kroA100', 'merge')       merge every operator's shards
%
%   Every operator gets the same wall-clock time per epoch instead of the
%   same number of generations: OX keeps f = 10n generations, every other
%   operator gets 10n x (OX's time per generation / its own), measured on the
%   main study of the same instance (results/equaltime_budgets.csv, fixed
%   before these runs). Epoch 1 is scaled the same way. Static and m = 0.50,
%   the 30 blocks, seeds and maps of the main study. One run per operator:
%   results/<instance>/equaltime/<op>/run_*. Finished shards are skipped.
    if nargin < 3 || isempty(nBlocks), nBlocks = 30; end
    root = fileparts(mfilename('fullpath'));
    B = readtable(fullfile(root, 'results', 'equaltime_budgets.csv'), 'TextType', 'string');
    B = B(B.Instance == instance, :);
    assert(height(B) == 5, 'No budgets for %s.', instance);
    for k = 1:height(B)
        op = char(B.Operator(k));
        base = fullfile(root, 'results', instance, 'equaltime', op);
        sdir = fullfile(base, 'shards');
        s = struct('instance', instance, 'nBlocks', nBlocks, 'operators', {{op}}, 'nWorkers', 0, ...
            'changeMagnitudes', 0.5, 'evalsPerEpoch', 200 * B.GenerationsPerEpoch(k), 'shardDir', sdir);
        if ischar(shard) && strcmp(shard, 'merge')
            if ~isempty(dir(fullfile(base, 'run_*'))), continue, end
            s.mergeShards = true; s.resultsRoot = base;
            run_berlin52_pilot('pilot', s);
            continue
        end
        if isfile(fullfile(sdir, sprintf('shard_%d_of_%d.mat', shard(1), shard(2))))
            fprintf('%s %s: shard %d already done, skipped\n', instance, op, shard(1));
            continue
        end
        s.shard = shard; s.resultsRoot = base;
        t0 = tic;
        run_berlin52_pilot('pilot', s);
        fprintf('%s %s (%d generations per epoch): shard %d of %d done in %.1f min\n', ...
            instance, op, B.GenerationsPerEpoch(k), shard(1), shard(2), toc(t0) / 60);
    end
end
