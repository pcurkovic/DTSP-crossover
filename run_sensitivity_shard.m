function run_sensitivity_shard(instance, shard, nBlocks, only, base)
%RUN_SENSITIVITY_SHARD  One MATLAB session's share of the pc x pm grid.
%   run_sensitivity_shard('kroA100', [i K])          shard i of K, 10 blocks
%   run_sensitivity_shard('kroA100', [i K], 10, idx) only settings idx
%   Runs, for every setting of sensitivity_settings, the trials of shard i
%   (static and m = 0.50) and saves them in
%   results/sensitivity/<instance>/<setting>/shards. Settings whose shard file
%   already exists are skipped, so an interrupted session can be restarted.
    if nargin < 3 || isempty(nBlocks), nBlocks = 10; end
    S = sensitivity_settings();
    if nargin >= 4 && ~isempty(only), S = S(only); end
    root = fileparts(mfilename('fullpath'));
    if nargin < 5 || isempty(base), base = fullfile(root, 'results', 'sensitivity', instance); end
    for s = S
        sdir = fullfile(base, s.name, 'shards');
        if isfile(fullfile(sdir, sprintf('shard_%d_of_%d.mat', shard(1), shard(2))))
            fprintf('%s %s: shard %d already done, skipped\n', instance, s.name, shard(1));
            continue
        end
        t0 = tic;
        run_berlin52_pilot('pilot', struct('instance', instance, 'nBlocks', nBlocks, ...
            'operators', {s.ops}, 'nWorkers', 0, 'shard', shard, 'shardDir', sdir, ...
            'pc', s.pc, 'pm', s.pm, 'changeMagnitudes', 0.5, 'resultsRoot', fullfile(base, s.name)));
        fprintf('%s %s: shard %d of %d done in %.1f min\n', instance, s.name, shard(1), shard(2), toc(t0) / 60);
    end
end
