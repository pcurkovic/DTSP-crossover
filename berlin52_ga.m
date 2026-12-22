function trace = berlin52_ga(matrices, initialPopulation, settings, crossover, seed)
% Score full populations on one matrix at a time, retaining all tours at changes.
    [G, n] = size(initialPopulation);
    nEpochs = size(matrices, 3);
    budget = settings.evalsPerEpoch;
    % Optional: epoch 1 (the original map) gets its own budget, e.g. a 10n
    % warm-up while the changed epochs run 20n generations. Without the field
    % every epoch gets evalsPerEpoch, exactly as before.
    if isfield(settings, 'firstEpochEvals') && ~isempty(settings.firstEpochEvals)
        budgets = [settings.firstEpochEvals, repmat(budget, 1, nEpochs - 1)];
    else
        budgets = repmat(budget, 1, nEpochs);
    end
    assert(G >= 2 && mod(G, 2) == 0 && n >= 2, ...
        'The GA requires an even population and at least two cities.');
    assert(isscalar(budget) && all(isfinite(budgets) & budgets >= G & mod(budgets, G) == 0), ...
        'Each epoch budget must be a positive whole number of population evaluations.');
    assert(settings.k >= 1 && settings.k <= G && mod(settings.k, 1) == 0, ...
        'Tournament size must be an integer between 1 and the population size.');
    assert(size(matrices, 1) == n && size(matrices, 2) == n && nEpochs >= 1, ...
        'Each epoch matrix must have one row and column per city.');
    assert(isequal(sort(initialPopulation, 2), repmat(1:n, G, 1)), ...
        'Every initial tour must be a permutation of the city IDs.');

    previousRng = rng;
    restoreRng = onCleanup(@() rng(previousRng));
    rng(seed, 'twister');

    % settings.lightTrace = true keeps every best cost but stores the best tour
    % only at the end of each epoch (n x nEpochs) and no populations. The
    % search itself is identical; only what is stored differs.
    light = isfield(settings, 'lightTrace') && settings.lightTrace;
    epochBatches = budgets / G;
    batches = max(epochBatches);
    % rows beyond an epoch's own number of batches stay NaN (only when epoch 1
    % is shorter); with equal budgets this is the same as before
    trace.cost = nan(batches, nEpochs);
    trace.evaluations = nan(batches, nEpochs);
    done = 0;
    for e = 1:nEpochs
        trace.evaluations(1:epochBatches(e), e) = done + (G:G:budgets(e)).';
        done = done + budgets(e);
    end
    if light
        trace.bestTour = zeros(n, nEpochs);
    else
        trace.bestTour = zeros(n, batches, nEpochs);
        trace.startPopulation = zeros(G, n, nEpochs);
        trace.endPopulation = zeros(G, n, nEpochs);
    end
    pop = initialPopulation;

    for epoch = 1:nEpochs
        D = matrices(:, :, epoch);
        % Operators that need edge costs (EAX) get the current map; all others
        % are called exactly as before.
        if isfield(settings, 'crossoverNeedsCosts') && settings.crossoverNeedsCosts
            cx = @(x, y) crossover(x, y, D);
        else
            cx = crossover;
        end
        assert(all(isfinite(D(:)) & D(:) >= 0) && isequal(D, D.') && all(diag(D) == 0), ...
            'Epoch matrices must have finite, symmetric, nonnegative costs and a zero diagonal.');
        if ~light
            trace.startPopulation(:, :, epoch) = pop;
        end

        for batch = 1:epochBatches(epoch)
            successors = pop(:, [2:end, 1]);
            cost = sum(D(sub2ind([n, n], pop, successors)), 2);
            [trace.cost(batch, epoch), best] = min(cost);
            elite = pop(best, :);
            if ~light
                trace.bestTour(:, batch, epoch) = elite.';
            end

            if batch < epochBatches(epoch)
                pop = breed(pop, cost, elite, settings, cx);
            end
        end

        if light
            trace.bestTour(:, epoch) = elite.';
        else
            trace.endPopulation(:, :, epoch) = pop;
        end
    end
end

function kids = breed(pop, cost, elite, settings, crossover)
    [G, n] = size(pop);
    parents = zeros(G, n);
    for i = 1:G
        candidates = randperm(G, settings.k);
        [~, winner] = min(cost(candidates));
        parents(i, :) = pop(candidates(winner), :);
    end
    parents(1, :) = elite;

    kids = parents;
    for i = 1:2:G
        if rand <= settings.pc
            [kids(i, :), kids(i+1, :)] = crossover(parents(i, :), parents(i+1, :));
        end
    end

    for i = 1:G
        if rand <= settings.pm
            first = randi(n);
            last = randi(n);
            if first > last
                [first, last] = deal(last, first);
            end
            kids(i, first:last) = fliplr(kids(i, first:last));
        end
    end
    kids(1, :) = elite;
end
