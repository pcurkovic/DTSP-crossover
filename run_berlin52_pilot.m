function outputDir = run_berlin52_pilot(mode, overrides)
%RUN_BERLIN52_PILOT Validate or run the paired static/dynamic MCA pilot.
%   run_berlin52_pilot('validate') runs quick checks and writes no results.
%   run_berlin52_pilot runs the checks, then saves all trials in results/
%   (blocks x operators x conditions; 5 x 5 x 5 = 125 with the defaults).
%   run_berlin52_pilot('pilot', overrides) replaces settings fields without
%   editing this file, e.g. struct('nEpochs', 11, 'evalsPerEpoch', 104000).
%   Other TSPLIB EUC_2D instances in data/: struct('instance', 'kroA100').
%   Validation always uses Berlin52 (known optimum 7542); the chosen instance
%   is only used for the runs. Results go to results/<instance>/.
%
%   Trials run in parallel with settings.nWorkers workers (parfor; 0 = one at
%   a time without the Parallel Computing Toolbox). Every trial has fixed
%   seeds, so results are identical for any number of workers.
if nargin < 1 || isempty(mode)
    mode = 'pilot';
end
if nargin < 2
    overrides = struct();
end
mode = validatestring(mode, {'validate', 'pilot'});
root = fileparts(mfilename('fullpath'));
addpath(root);
addpath(fullfile(root, 'DTSP_Generator'));
validationFile = fullfile(root, 'data', 'berlin52.tsp');
% All five MCA crossovers are always validated (legacy fixtures), EAX by its
% own checks; settings.operators picks the ones that are run.
allOperators = {'PMX', 'OX', 'CX', 'ERX', 'AEX', 'EAX'};
crossovers = arrayfun(@makeCrossover, 1:5, 'UniformOutput', false);

validate_berlin52_pilot(read_berlin52_matrix(validationFile), crossovers);
validate_eax(read_berlin52_matrix(validationFile));
check_dtsp_weights(validationFile);
outputDir = '';
if strcmp(mode, 'validate')
    return
end

% settings = struct('populationSize', 200, 'pc', 0.7, 'pm', 0.4, 'k', 3, ...
%     'nBlocks', 5, 'nEpochs', 4, 'evalsPerEpoch', 20000, ...
%     'fractionChanged', 0.10, 'sigmaFraction', 0.10, 'rng', 'twister');
% populationSeeds = 101:105;
% environmentSeeds = 201:205;
% algorithmSeeds = 301:305;
% conditions = {'static', 'dynamic'};

% Earlier designs: (5 Nov - 6 Nov 09:05) nEpochs 4, evalsPerEpoch 200000, one
% dynamic condition m = 0.25; (6 Nov 09:16) nEpochs 11, evalsPerEpoch 20000.
% Current design follows Mavrovouniotis, Anastasiadou & Hadjimitsis,
% Algorithms 2023, 16, 545: 10 changes, one every f = 10n iterations
% (here generations; Berlin52: 520 generations x 200 tours = 104000
% evaluations per epoch); m = 0.10, 0.25, 0.50, 0.75.
%
% Dynamic costs come from DTSP_Generator/makeDTSPWeights (ACODTSP weight-change
% rule): each value in changeMagnitudes is one dynamic condition (m),
% sigmaFraction is the noise sd relative to the original edge cost. Epoch 1 is
% the original instance in every condition.
% instance: name of data/<instance>.tsp. evalsPerEpoch [] = the paper's
% f = 10n generations (10 * n * populationSize evaluations; 104000 for
% Berlin52, 200000 for kroA100). resultsRoot '' = results/<instance>.
settings = struct('instance', 'berlin52', 'populationSize', 200, 'pc', 0.7, 'pm', 0.4, 'k', 3, ...
    'nBlocks', 5, 'nEpochs', 11, 'evalsPerEpoch', [], ...
    'changeMagnitudes', [0.10 0.25 0.50 0.75], 'sigmaFraction', 0.2, 'rng', 'twister', ...
    'nWorkers', 3, 'stallFactor', 8, 'firstTrialTimeout', 300, 'maxRetries', 2, ...
    'lightTrace', true, 'resultsRoot', '', 'shard', [], 'shardDir', '', 'mergeShards', false, ...
    'operators', {allOperators}, 'onlyOperators', {{}}, 'previousRun', '', ...
    'epochFactor', 10, 'firstEpochFactor', [], 'checkpointEvery', 10);
% checkpointEvery: a shard saves its finished trials every that many trials,
% in shardDir and in a backup folder outside iCloud (~/DTSP_shard_backup), and
% a restarted shard resumes from the checkpoint (the trials are deterministic,
% so a resumed shard gives the same results as an uninterrupted one).
% nWorkers 3 leaves memory headroom on an 8 GB M1 (4 workers made it swap);
% stallFactor, firstTrialTimeout (s) and maxRetries control the watchdog that
% reruns trials stuck in MATLAB's slow interpreter (see the trial loop);
% lightTrace stores the best tour only at the end of each epoch (all best
% costs are still kept).
% operators: e.g. {'PMX','OX','CX','ERX'} leaves out AEX (weakest in the static
% study, no better as textbook AEX, and the slowest operator).
% Adding an operator to an existing study: shards with onlyOperators (e.g.
% {'EAX'}) run only that operator's trials of the full design; the merge with
% previousRun (folder of the earlier results) takes all other trials from that
% folder. Seeds depend only on the block, so the earlier trials are exactly
% what a full run would produce (checked: bit-identical).
settings = applyOverrides(settings, overrides);
tspFile = fullfile(root, 'data', [settings.instance '.tsp']);
coords = read_tsplib_coords(tspFile);
dx = coords(:, 1) - coords(:, 1).';
dy = coords(:, 2) - coords(:, 2).';
D = floor(sqrt(dx .^ 2 + dy .^ 2) + 0.5);       % TSPLIB nint, as in the generator
% Change interval f = epochFactor * n generations (paper protocol: 10n);
% firstEpochFactor sets a different length for epoch 1 (the original map),
% e.g. a 10n warm-up when the changed epochs run 20n. [] = same as the rest.
if isempty(settings.evalsPerEpoch)
    settings.evalsPerEpoch = settings.epochFactor * size(D, 1) * settings.populationSize;
end
settings.firstEpochEvals = [];
if ~isempty(settings.firstEpochFactor)
    settings.firstEpochEvals = settings.firstEpochFactor * size(D, 1) * settings.populationSize;
    fprintf('Epoch 1 (original map): %d generations; changed epochs: %d generations.\n', ...
        settings.firstEpochEvals / settings.populationSize, settings.evalsPerEpoch / settings.populationSize);
end
if isempty(settings.resultsRoot)
    settings.resultsRoot = fullfile(root, 'results', settings.instance);
end
fprintf('Instance %s: n = %d, %d evaluations (%d generations) per epoch.\n', ...
    settings.instance, size(D, 1), settings.evalsPerEpoch, ...
    settings.evalsPerEpoch / settings.populationSize);
operatorNames = cellstr(settings.operators);
[known, operatorIndex] = ismember(operatorNames, allOperators);
assert(all(known) && numel(unique(operatorNames)) == numel(operatorNames), ...
    'settings.operators must be distinct names from: %s', strjoin(allOperators, ', '));
populationSeeds  = 1001:(1000 + settings.nBlocks);
environmentSeeds = 2001:(2000 + settings.nBlocks);
algorithmSeeds   = 3001:(3000 + settings.nBlocks);
% Condition names double as MATLAB field names in the analysis: m10 = m 0.10.
dynamicNames = arrayfun(@(m) sprintf('m%02d', round(100 * m)), ...
    settings.changeMagnitudes, 'UniformOutput', false);
conditions = [{'static'}, dynamicNames];
nDynamic = numel(settings.changeMagnitudes);


previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng));
staticMatrices = repmat(D, 1, 1, settings.nEpochs);
scenarios = cell(settings.nBlocks, 1);
for block = 1:settings.nBlocks
    rng(populationSeeds(block), settings.rng);
    initialPopulation = zeros(settings.populationSize, size(D, 1));
    for i = 1:settings.populationSize
        initialPopulation(i, :) = randperm(size(D, 1));
    end
    % One schedule per magnitude; all use the block's environment seed.
    dynamicMatrices = cell(1, nDynamic);
    changes = cell(1, nDynamic);
    generatorInfo = cell(1, nDynamic);
    for d = 1:nDynamic
        [dynamicMatrices{d}, changes{d}, generatorInfo{d}] = makeSchedule(coords, D, ...
            settings, settings.changeMagnitudes(d), environmentSeeds(block));
    end
    scenarios{block} = struct('initialPopulation', initialPopulation, ...
        'dynamicMatrices', {dynamicMatrices}, 'edgeChanges', {changes}, ...
        'generatorInfo', {generatorInfo}, 'dynamicConditions', {dynamicNames});
end

nOperators = numel(operatorNames);
nConditions = numel(conditions);
nTrials = settings.nBlocks * nConditions * nOperators;
% Trial list in the same rotated order as before (operator order rotates and
% the first condition alternates per block); with workers they run in any order.
trialBlock = zeros(nTrials, 1);
trialOp = zeros(nTrials, 1);
trialCond = zeros(nTrials, 1);
trial = 0;
for block = 1:settings.nBlocks
    operatorOrder = mod((0:nOperators-1) + (block-1), nOperators) + 1;
    conditionOrder = mod((0:nConditions-1) + (block-1), nConditions) + 1;
    for op = operatorOrder
        for condition = conditionOrder
            trial = trial + 1;
            trialBlock(trial) = block;
            trialOp(trial) = op;
            trialCond(trial) = condition;
        end
    end
end
% Per-trial inputs as sliced variables: each worker receives only the cost
% matrices of the trial it runs (cells share memory in this session).
trialMatrices = cell(nTrials, 1);
trialPopulations = cell(nTrials, 1);
for t = 1:nTrials
    scenario = scenarios{trialBlock(t)};
    if trialCond(t) == 1
        trialMatrices{t} = staticMatrices;
    else
        trialMatrices{t} = scenario.dynamicMatrices{trialCond(t) - 1};
    end
    trialPopulations{t} = scenario.initialPopulation;
end
trialSeeds = algorithmSeeds(trialBlock).';

% Trials are sent to the workers one at a time (parfeval) with a watchdog.
% On parallel workers, about 5-10% of ERX trials on kroA100 fell into MATLAB's
% slow interpreter and took 30-80x longer; the same trial rerun was normal.
% A trial running longer than stallFactor x the median time of its operator
% (firstTrialTimeout before any trial of that operator has finished) is
% cancelled, the workers are restarted and the trial is rerun. Seeds are fixed
% per trial, so a rerun gives exactly the same result. After maxRetries
% reruns a trial runs without a time limit.
%
% Shards (recommended on this Mac): instead of parallel workers, start K
% separate MATLAB processes with settings.shard = [i K]; process i runs trials
% i, i+K, i+2K, ... one after another and saves them in settings.shardDir.
% Parallel workers repeatedly got stuck at the same trials, while ordinary
% MATLAB sessions never did. Then one more call with mergeShards = true
% collects all shards and writes the usual results. See run_instances_sharded.sh.
gaSettings = settings;
runs = cell(nTrials, 1);
trialCost = zeros(nTrials, 1);
trialElapsed = nan(nTrials, 1);
trialRetries = zeros(nTrials, 1);
allStarted = tic;
nDone = 0;
nTarget = nTrials;
if ~isempty(settings.shard)
    shardI = settings.shard(1);
    shardK = settings.shard(2);
    eligible = 1:nTrials;
    if ~isempty(settings.onlyOperators)
        eligible = reshape(find(ismember(operatorNames(trialOp), settings.onlyOperators)), 1, []);
    end
    mine = eligible(mod((1:numel(eligible)) - 1, shardK) == shardI - 1);
    nTarget = numel(mine);
    fprintf('Shard %d of %d: running %d of %d trials in this MATLAB session.\n', ...
        shardI, shardK, nTarget, nTrials);
    % Checkpoints (not matched by the merge pattern shard_*_of_*.mat) in the
    % shard folder and in a backup folder outside iCloud; resume from either.
    backupDir = shardBackupDir(settings.shardDir);
    ckName = sprintf('checkpoint_shard_%d_of_%d.mat', shardI, shardK);
    finalName = sprintf('shard_%d_of_%d.mat', shardI, shardK);
    isDone = false(nTrials, 1);
    ck = loadShardFile({settings.shardDir, backupDir}, ckName);
    if ~isempty(ck)
        assert(ck.nTrials == nTrials && all(ismember(ck.mine, mine)), ...
            'Checkpoint %s belongs to a different design.', ckName);
        for j = 1:numel(ck.mine)
            assert(ck.shardRuns{j}.algorithmSeed == trialSeeds(ck.mine(j)), 'Seed mismatch in checkpoint %s.', ckName);
        end
        runs(ck.mine) = ck.shardRuns;
        trialCost(ck.mine) = ck.shardCost;
        isDone(ck.mine) = true;
        nDone = numel(ck.mine);
        fprintf('Resumed %d of %d trials from %s.\n', nDone, nTarget, ckName);
    end
    sinceSave = 0;
    for t = mine
        if isDone(t), continue, end
        [trace, elapsed] = runOneTrial(trialMatrices{t}, trialPopulations{t}, ...
            gaSettings, operatorIndex(trialOp(t)), trialSeeds(t));
        recordTrial(t, trace, elapsed);
        isDone(t) = true;
        sinceSave = sinceSave + 1;
        if sinceSave >= settings.checkpointEvery && nDone < nTarget
            S = struct('mine', mine(isDone(mine)), 'nTrials', nTrials);
            S.shardRuns = runs(S.mine);
            S.shardCost = trialCost(S.mine);
            saveShardFile({settings.shardDir, backupDir}, ckName, S, false);
            sinceSave = 0;
        end
    end
    S = struct('mine', mine, 'shardRuns', {runs(mine)}, 'shardCost', trialCost(mine), 'nTrials', nTrials);
    saved = saveShardFile({settings.shardDir, backupDir}, finalName, S, true);
    outputDir = saved{1};
    fprintf('Shard %d of %d finished in %.1f minutes: %s\n', shardI, shardK, ...
        toc(allStarted) / 60, outputDir);
    return
end
if settings.mergeShards
    files = dir(fullfile(settings.shardDir, 'shard_*_of_*.mat'));
    % shard files that only reached the backup folder (project folder unavailable at save time)
    extra = dir(fullfile(shardBackupDir(settings.shardDir), 'shard_*_of_*.mat'));
    extra = extra(~ismember({extra.name}, {files.name}));
    for i = 1:numel(extra)
        fprintf('Shard %s taken from the backup folder %s.\n', extra(i).name, extra(i).folder);
    end
    files = [files; extra];
    assert(~isempty(files), 'No shard files in %s.', settings.shardDir);
    for i = 1:numel(files)
        part = load(fullfile(files(i).folder, files(i).name));
        assert(part.nTrials == nTrials, 'Shard %s belongs to a different design.', files(i).name);
        runs(part.mine) = part.shardRuns;
        trialCost(part.mine) = part.shardCost;
    end
    if ~isempty(settings.previousRun)
        % all trials not run in the shards come from the earlier results
        prev = load(fullfile(settings.previousRun, 'pilot_results.mat'), 'runs');
        key = @(r) sprintf('%d|%s|%s', r.block, r.condition, r.operator);
        prevKeys = cellfun(key, prev.runs, 'UniformOutput', false);
        nTaken = 0;
        for t = find(cellfun(@isempty, runs)).'
            k = sprintf('%d|%s|%s', trialBlock(t), conditions{trialCond(t)}, operatorNames{trialOp(t)});
            j = find(strcmp(prevKeys, k));
            assert(numel(j) == 1, 'Trial %s not found (or not unique) in %s.', k, settings.previousRun);
            r = prev.runs{j};
            if ~isfield(r, 'reruns'), r.reruns = 0; end
            r = orderfields(r, {'block', 'condition', 'operator', 'populationSeed', 'environmentSeed', ...
                'algorithmSeed', 'trackingCost', 'elapsedSeconds', 'reruns', 'trace'});
            assert(r.algorithmSeed == trialSeeds(t), 'Seed mismatch for trial %s.', k);
            runs{t} = r;
            trialCost(t) = r.trackingCost;
            nTaken = nTaken + 1;
        end
        fprintf('Took %d trials from %s.\n', nTaken, settings.previousRun);
    end
    missing = find(cellfun(@isempty, runs));
    if ~isempty(missing)
        error('Shards are missing %d trials (first: %d).', numel(missing), missing(1));
    end
    fprintf('Merged %d shards with %d trials from %s.\n', numel(files), nTrials, settings.shardDir);
    nWorkers = -1;                        % nothing left to run
else
    nWorkers = startPool(settings.nWorkers);
    warmUpPool(nWorkers, size(D, 1), numel(allOperators));
    fprintf('Running %d trials with %d parallel workers (watchdog %gx median).\n', ...
        nTrials, nWorkers, settings.stallFactor);
end
if nWorkers == -1
    % merged from shards
elseif nWorkers == 0
    for t = 1:nTrials
        [trace, elapsed] = runOneTrial(trialMatrices{t}, trialPopulations{t}, ...
            gaSettings, operatorIndex(trialOp(t)), trialSeeds(t));
        recordTrial(t, trace, elapsed);
    end
else
    queue = 1:nTrials;                 % trials not yet finished, in order
    activeTrial = zeros(1, 0);
    activeFuture = parallel.FevalFuture.empty(1, 0);
    activeStart = zeros(1, 0);
    nStalls = 0;
    while nDone < nTrials
        % keep every worker busy
        while numel(activeTrial) < nWorkers && ~isempty(queue)
            t = queue(1);
            queue(1) = [];
            f = parfeval(@runOneTrial, 2, trialMatrices{t}, trialPopulations{t}, ...
                gaSettings, operatorIndex(trialOp(t)), trialSeeds(t));
            activeTrial(end+1) = t; %#ok<AGROW>
            activeFuture(end+1) = f; %#ok<AGROW>
            activeStart(end+1) = NaN; %#ok<AGROW>
        end
        [k, trace, elapsed] = fetchNext(activeFuture, 2);
        if ~isempty(k)
            recordTrial(activeTrial(k), trace, elapsed);
            activeTrial(k) = [];
            activeFuture(k) = [];
            activeStart(k) = [];
        end
        % watchdog: time since each trial actually started on a worker
        for k = 1:numel(activeFuture)
            if isnan(activeStart(k)) && strcmp(activeFuture(k).State, 'running')
                activeStart(k) = toc(allStarted);
            end
        end
        stalled = false(size(activeTrial));
        for k = 1:numel(activeTrial)
            t = activeTrial(k);
            if isnan(activeStart(k)) || trialRetries(t) >= settings.maxRetries
                continue
            end
            same = trialOp(1:nTrials) == trialOp(t) & ~isnan(trialElapsed);
            if any(same)
                limit = max(60, settings.stallFactor * median(trialElapsed(same)));
            else
                limit = settings.firstTrialTimeout;
            end
            stalled(k) = toc(allStarted) - activeStart(k) > limit;
        end
        if any(stalled)
            nStalls = nStalls + 1;
            for k = find(stalled)
                t = activeTrial(k);
                trialRetries(t) = trialRetries(t) + 1;
                fprintf('[watchdog] Block %d | %s | %s exceeded its time limit; rerun %d.\n', ...
                    trialBlock(t), operatorNames{trialOp(t)}, conditions{trialCond(t)}, trialRetries(t));
            end
            % cancel everything in flight, restart the workers, requeue in order
            cancel(activeFuture);
            queue = [activeTrial, queue]; %#ok<AGROW>
            activeTrial = zeros(1, 0);
            activeFuture = parallel.FevalFuture.empty(1, 0);
            activeStart = zeros(1, 0);
            nWorkers = startPool(settings.nWorkers, true);
            warmUpPool(nWorkers, size(D, 1), numel(allOperators));
        end
    end
    fprintf('Watchdog restarts: %d.\n', nStalls);
end
fprintf('All trials finished in %.1f minutes.\n', toc(allStarted) / 60);

    function recordTrial(t, trace, elapsed)
        cost = mean(reshape(trace.cost(:, 2:end), [], 1));
        trialCost(t) = cost;
        trialElapsed(t) = elapsed;
        runs{t} = struct('block', trialBlock(t), 'condition', conditions{trialCond(t)}, ...
            'operator', operatorNames{trialOp(t)}, 'populationSeed', populationSeeds(trialBlock(t)), ...
            'environmentSeed', environmentSeeds(trialBlock(t)), ...
            'algorithmSeed', trialSeeds(t), 'trackingCost', cost, ...
            'elapsedSeconds', elapsed, 'reruns', trialRetries(t), 'trace', trace);
        nDone = nDone + 1;
        fprintf('[%3d/%d done] Block %d | %s | %s | %.1f s\n', nDone, nTarget, ...
            trialBlock(t), operatorNames{trialOp(t)}, conditions{trialCond(t)}, elapsed);
    end
trackingCost = zeros(settings.nBlocks, nOperators, nConditions);
trackingCost(sub2ind(size(trackingCost), trialBlock, trialOp, trialCond)) = trialCost;

outputDir = saveResults(root, settings, scenarios, staticMatrices, ...
    runs, trackingCost, operatorNames, conditions);
fprintf('\nPilot complete. Results saved in:\n%s\n', outputDir);
end

function [matrices, changes, info] = makeSchedule(coords, D0, settings, m, seed)
% Dynamic schedule from makeDTSPWeights. The generator uses its own RandStream
% seeded with the environment seed, so the global RNG is not touched.
opts = struct('sigmaFraction', settings.sigmaFraction, 'firstEpochChanged', false);
[matrices, info] = makeDTSPWeights(coords, m, settings.nEpochs, seed, opts);
info.m = m;
assert(isequal(matrices(:, :, 1), D0), ...
    'Generator epoch 1 must equal the static Berlin52 matrix.');
n = size(D0, 1);
upper = triu(true(n), 1);
changes = cell(settings.nEpochs-1, 1);
for epoch = 2:settings.nEpochs
    previous = matrices(:, :, epoch-1);
    current = matrices(:, :, epoch);
    % Edges whose cost differs from the previous epoch (a re-drawn edge can
    % keep its old cost after truncation, so it is not listed).
    [i, j] = find(upper & current ~= previous);
    edge = sub2ind([n, n], i, j);
    changes{epoch-1} = table(i, j, D0(edge), previous(edge), current(edge), ...
        'VariableNames', {'City1', 'City2', 'OriginalCost', 'OldCost', 'NewCost'});
end
end

function outputDir = saveResults(root, settings, scenarios, staticMatrices, ...
    runs, trackingCost, operatorNames, conditions)
runRows = cell(size(runs));
epochRows = cell(size(runs));
trackingRows = cell(size(runs));
for i = 1:numel(runs)
    run = runs{i};
    trace = run.trace;
    id = table(run.block, {run.condition}, {run.operator}, ...
        'VariableNames', {'Block', 'Condition', 'Operator'});
    runRows{i} = [id, table(run.populationSeed, run.environmentSeed, ...
        run.algorithmSeed, trace.evaluations(end), run.trackingCost, run.elapsedSeconds, ...
        'VariableNames', {'PopulationSeed', 'EnvironmentSeed', 'AlgorithmSeed', ...
        'TourEvaluations', 'TrackingCost', 'ElapsedSeconds'})];
    % last filled row per epoch (all rows unless epoch 1 is shorter)
    last = sub2ind(size(trace.cost), sum(~isnan(trace.cost), 1), 1:settings.nEpochs);
    epochRows{i} = [repmat(id, settings.nEpochs, 1), ...
        table((1:settings.nEpochs).', trace.evaluations(1, :).', trace.evaluations(last).', ...
        trace.cost(1, :).', trace.cost(last).', mean(trace.cost, 1, 'omitnan').', ...
        'VariableNames', {'Epoch', 'FirstEvaluation', 'LastEvaluation', ...
        'FirstBestCost', 'FinalBestCost', 'MeanBestCost'})];
    [batch, epoch] = ndgrid(1:size(trace.cost, 1), 1:settings.nEpochs);
    keep = ~isnan(trace.cost(:));
    trackingRows{i} = [repmat(id, nnz(keep), 1), ...
        table(epoch(keep), batch(keep), trace.evaluations(keep), trace.cost(keep), ...
        'VariableNames', {'Epoch', 'Batch', 'TourEvaluations', 'BestCost'})];
end

operatorSummary = summarizeOperators(trackingCost, operatorNames, conditions);
if numel(operatorNames) >= 2
    pairs = nchoosek(1:numel(operatorNames), 2);
else
    pairs = zeros(0, 2);                              % one operator: no pairs
end
if isempty(pairs)
    % one operator (e.g. equal-time runs, one run per operator): empty table
    pairSummary = table(zeros(0, 1), cell(0, 1), cell(0, 1), cell(0, 1), zeros(0, 1), ...
        'VariableNames', {'Block', 'Condition', 'Operator1', 'Operator2', 'Cost1MinusCost2'});
else
    [block, pair, condition] = ndgrid(1:settings.nBlocks, 1:size(pairs, 1), 1:numel(conditions));
    op1 = pairs(pair(:), 1);
    op2 = pairs(pair(:), 2);
    difference = trackingCost(sub2ind(size(trackingCost), block(:), op1, condition(:))) - ...
        trackingCost(sub2ind(size(trackingCost), block(:), op2, condition(:)));
    pairSummary = table(block(:), reshape(conditions(condition(:)), [], 1), ...
        reshape(operatorNames(op1), [], 1), reshape(operatorNames(op2), [], 1), difference, ...
        'VariableNames', {'Block', 'Condition', 'Operator1', 'Operator2', 'Cost1MinusCost2'});
end

resultsRoot = settings.resultsRoot;
[ok, message] = mkdir(resultsRoot);
assert(ok, '%s', message);
stagingDir = tempname(resultsRoot);
[ok, message] = mkdir(stagingDir);
assert(ok, '%s', message);
cleanup = onCleanup(@() removeStaging(stagingDir));
[~, suffix] = fileparts(stagingDir);
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outputDir = fullfile(resultsRoot, ['run_' stamp '_' suffix]);
matlabRelease = version('-release');
save(fullfile(stagingDir, 'pilot_results.mat'), 'settings', 'scenarios', ...
    'staticMatrices', 'runs', 'trackingCost', 'operatorNames', 'conditions', 'matlabRelease');
writeChecked(vertcat(runRows{:}), fullfile(stagingDir, 'run_summary.csv'));
writeChecked(vertcat(epochRows{:}), fullfile(stagingDir, 'epoch_summary.csv'));
writeChecked(vertcat(trackingRows{:}), fullfile(stagingDir, 'tracking.csv'));
writeChecked(operatorSummary, fullfile(stagingDir, 'operator_summary.csv'));
writeChecked(pairSummary, fullfile(stagingDir, 'paired_differences.csv'));
[ok, message] = movefile(stagingDir, outputDir);
assert(ok, '%s', message);
disp(operatorSummary);
end

function writeChecked(T, file)
% writetable, then check the file is not empty (on 7 Nov two 300 MB
% tracking.csv files came out with 0 bytes and no error); one retry.
for attempt = 1:2
    writetable(T, file);
    d = dir(file);
    if ~isempty(d) && d.bytes > 0, return, end
    warning('%s was written empty (attempt %d).', file, attempt);
    pause(5);
end
error('Could not write %s.', file);
end

function summary = summarizeOperators(trackingCost, operatorNames, conditions)
% One median cost and mean rank per condition; condition 1 must be static.
% <cond>MinusStaticRank > 0 means the operator ranked worse under that change.
ranks = zeros(size(trackingCost));
% Rank within each block and condition. Equal costs get the average rank.
for condition = 1:size(trackingCost, 3)
    for block = 1:size(trackingCost, 1)
        costs = trackingCost(block, :, condition);
        for op = 1:numel(costs)
            ranks(block, op, condition) = 1 + sum(costs < costs(op)) + ...
                (sum(costs == costs(op)) - 1) / 2;
        end
    end
end
assert(strcmp(conditions{1}, 'static'), 'The first condition must be static.');
summary = table(operatorNames(:), 'VariableNames', {'Operator'});
staticRank = mean(ranks(:, :, 1), 1).';
for c = 1:numel(conditions)
    meanRank = mean(ranks(:, :, c), 1).';
    summary.([conditions{c} 'MedianCost']) = median(trackingCost(:, :, c), 1).';
    summary.([conditions{c} 'MeanRank']) = meanRank;
    if c > 1
        summary.([conditions{c} 'MinusStaticRank']) = meanRank - staticRank;
    end
end
end

function warmUpPool(nWorkers, n, nOperators)
% Warm up every worker at once (they share no state, so this is quick).
if nWorkers == 0
    return
end
started = tic;
f = parfevalOnAll(@warmUpWorker, 0, n, nOperators);
fetchOutputs(f);                                  % rethrows any worker error
fprintf('Workers warmed up in %.1f s.\n', toc(started));
end

function warmUpWorker(n, nOperators)
% Runs every crossover and a short GA so MATLAB compiles the code (JIT) while
% the CPU is still free. Under full load the background compilation could be
% starved, leaving trials in the slow interpreter for 20-40 minutes. Trials
% set their own seeds in berlin52_ga, so the warm-up does not change results.
D = abs(randn(n));
D = round(100 * (D + D.'));
D(1:n+1:end) = 0;
pop = zeros(20, n);
for i = 1:20
    pop(i, :) = randperm(n);
end
s = struct('evalsPerEpoch', 20 * 30, 'k', 3, 'pc', 0.7, 'pm', 0.4, 'lightTrace', true);
for op = 1:nOperators
    if op == 6, continue, end           % EAX needs a cost matrix; not warmed up
    crossover = makeCrossover(op);
    for r = 1:3000
        crossover(randperm(n), randperm(n));
    end
    berlin52_ga(cat(3, D, D), pop, s, crossover, 1);
end
end

function [trace, elapsed] = runOneTrial(matrices, population, settings, op, seed)
% One GA trial on a worker (or in this session when there are no workers).
started = tic;
settings.crossoverNeedsCosts = (op == 6);   % EAX receives the current cost matrix
trace = berlin52_ga(matrices, population, settings, makeCrossover(op), seed);
elapsed = toc(started);
end

function crossover = makeCrossover(op)
% Crossover handles in operator order PMX, OX, CX, ERX, AEX, EAX. Created inside
% this file so parallel workers can always reach the functions in private/.
switch op
    case 1, crossover = @crossover_pmx_fast;
    case 2, crossover = @crossover_ox_fast;
    case 3, crossover = @(a, b) crossover_cx(a, b, numel(a));
    case 4, crossover = @crossover_erx_std;
    case 5, crossover = @crossover_aex_fast;
    case 6, crossover = @crossover_eax;     % called as crossover(a, b, D)
    otherwise, error('Unknown operator index %d.', op);
end
end

function settings = applyOverrides(settings, overrides)
names = fieldnames(overrides);
for i = 1:numel(names)
    assert(isfield(settings, names{i}), 'Unknown setting "%s".', names{i});
    settings.(names{i}) = overrides.(names{i});
end
end

function nWorkers = startPool(requested, fresh)
% Returns the number of workers to use; 0 runs the trials in this session.
% fresh = true restarts an existing pool so every batch starts with new workers.
if nargin < 2
    fresh = false;
end
if fresh && requested > 0
    delete(gcp('nocreate'));
end
nWorkers = 0;
if requested <= 0
    return
end
if isempty(ver('parallel')) || ~license('test', 'Distrib_Computing_Toolbox')
    warning('Parallel Computing Toolbox not available; running trials one at a time.');
    return
end
pool = gcp('nocreate');
if ~isempty(pool) && pool.NumWorkers ~= requested
    delete(pool);
    pool = [];
end
if isempty(pool)
    pool = parpool('Processes', requested);
end
nWorkers = pool.NumWorkers;
end

function removeStaging(path)
if isfolder(path)
    rmdir(path, 's');
end
end

function d = shardBackupDir(shardDir)
% Backup folder for shard files outside the iCloud-synced Documents folder
% (on 10 Nov a shard's save failed because the project folder was briefly
% unavailable). One subfolder per shard folder, named after its full path.
p = char(shardDir);
if ~startsWith(p, filesep), p = fullfile(pwd, p); end
d = fullfile(getenv('HOME'), 'DTSP_shard_backup', regexprep(p, '[^A-Za-z0-9]+', '_'));
end

function S = loadShardFile(dirs, name)
% The readable copy of dirs{k}/name with the most trials, or [] if none.
S = [];
for k = 1:numel(dirs)
    f = fullfile(dirs{k}, name);
    if ~isfile(f), continue, end
    try
        C = load(f);
        if isempty(S) || numel(C.mine) > numel(S.mine), S = C; end
    catch err
        fprintf(2, 'Could not read %s: %s\n', f, err.message);
    end
end
end

function saved = saveShardFile(dirs, name, S, mustSucceed)
% Saves the fields of S as variables in dirs{k}/name for every folder: a
% temporary file first, then a rename, so an interrupted save never leaves a
% broken file; up to 5 attempts 30 s apart per folder. Returns the paths
% written. One copy is enough (the merge also looks in the backup folder); if
% every folder fails and mustSucceed, the shard goes to tempdir as a last resort.
saved = {};
for k = 1:numel(dirs)
    target = fullfile(dirs{k}, name);
    tmp = fullfile(dirs{k}, ['tmp_' name]);
    for attempt = 1:5
        try
            if ~isfolder(dirs{k}), mkdir(dirs{k}); end
            save(tmp, '-struct', 'S');
            movefile(tmp, target, 'f');
            saved{end + 1} = target; %#ok<AGROW>
            break
        catch err
            fprintf(2, 'Saving %s failed (attempt %d of 5): %s\n', target, attempt, err.message);
            if attempt < 5, pause(30); end
        end
    end
end
if isempty(saved)
    if mustSucceed
        last = fullfile(tempdir, name);
        save(last, '-struct', 'S');
        saved = {last};
        fprintf(2, 'Saved %s only in %s; copy it to the shard folder before merging.\n', name, last);
    else
        fprintf(2, 'Checkpoint %s could not be saved anywhere; continuing.\n', name);
    end
end
end
