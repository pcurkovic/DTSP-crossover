function run_sensitivity_merge(instance, nBlocks, only, base)
%RUN_SENSITIVITY_MERGE  Merge the shards of every grid setting and analyse.
%   run_sensitivity_merge('kroA100')        all settings, 10 blocks
%   For each setting: merges the shard files into a normal results folder
%   (results/sensitivity/<instance>/<setting>/run_*) and runs
%   analyze_pilot_results against the exact optima (analysis_optimum/).
%   The no-crossover control is merged but not ranked (its operators are identical).
%   Settings that already have a results folder are skipped.
    if nargin < 2 || isempty(nBlocks), nBlocks = 10; end
    S = sensitivity_settings();
    if nargin >= 3 && ~isempty(only), S = S(only); end
    root = fileparts(mfilename('fullpath'));
    if nargin < 4 || isempty(base), base = fullfile(root, 'results', 'sensitivity', instance); end
    optFile = fullfile(root, 'results', instance, 'optima', 'optimum_file.csv');
    for s = S
        if ~isempty(dir(fullfile(base, s.name, 'run_*')))
            fprintf('%s %s: already merged, skipped\n', instance, s.name);
            continue
        end
        out = run_berlin52_pilot('pilot', struct('instance', instance, 'nBlocks', nBlocks, ...
            'operators', {s.ops}, 'nWorkers', 0, 'mergeShards', true, ...
            'shardDir', fullfile(base, s.name, 'shards'), ...
            'pc', s.pc, 'pm', s.pm, 'changeMagnitudes', 0.5, 'resultsRoot', fullfile(base, s.name)));
        if ~startsWith(s.name, 'control')
            analyze_pilot_results(out, struct('optimumFile', optFile, 'outDir', fullfile(out, 'analysis_optimum')));
        end
        fprintf('%s %s: merged into %s\n', instance, s.name, out);
    end
end
