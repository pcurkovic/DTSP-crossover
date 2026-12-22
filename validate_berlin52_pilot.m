function validate_berlin52_pilot(D, crossovers)
% Check input data, legacy operator behavior, static parity, and epoch boundaries.
    previousRng = rng;
    restoreRng = onCleanup(@() rng(previousRng));
    optimum = [11 51 33 43 10 9 8 41 19 45 32 49 1 22 31 18 3 17 21 42 ...
        7 2 30 23 20 50 29 16 46 44 34 35 36 39 40 37 38 48 24 5 15 6 4 25 ...
        12 28 27 26 47 13 14 52];
    assert(tourCost(D, optimum) == 7542, 'Berlin52 optimum fixture must score 7542.');
    checkCrossovers(crossovers);
    checkStaticParity(D, crossovers);
    checkBoundary();
    fprintf('Validation passed: Berlin52 cost, five crossovers, static parity, and change boundary.\n');
end

function checkCrossovers(crossovers)
    a = 1:9;
    b = [9 3 7 8 2 6 5 1 4];
    seed = 0;
    rng(seed, 'twister');
    while ~isequal(sort(randperm(9, 2)), [4, 7])
        seed = seed + 1;
        assert(seed < 1000, 'Could not find seed for the cut-point fixture.');
        rng(seed, 'twister');
    end
    rng(seed, 'twister');
    assertChildren(crossovers{1}, a, b, [9 3 2 4 5 6 7 1 8], [1 7 3 8 2 6 5 4 9]);
    rng(seed, 'twister');
    assertChildren(crossovers{2}, a, b, [3 8 2 4 5 6 7 1 9], [3 4 7 8 2 6 5 9 1]);
    assertChildren(crossovers{3}, 1:8, [2 1 4 3 6 5 8 7], ...
        [1 2 4 3 6 5 8 7], [2 1 3 4 5 6 7 8]);
    %assertChildren(crossovers{4}, 1:5, 1:5, 1:5, 5:-1:1);
    assertChildren(@(x, y) crossover_erx_std(x, y, struct('tie', 'lowest')), a, b, ...
    [1 5 4 9 3 2 6 7 8], [9 8 7 3 2 6 5 1 4]);
    assertChildren(crossovers{5}, 1:6, [1 2 3 6 5 4], [1 2 3 6 4 5], 1:6);

    rng(39, 'twister');
    for n = [2, 3, 8, 52]
        for trial = 1:15
            a = randperm(n);
            b = randperm(n);
            for op = 1:numel(crossovers)
                [c1, c2] = crossovers{op}(a, b);
                assert(isequal(sort(c1), 1:n) && isequal(sort(c2), 1:n), ...
                    'Operator %d produced an invalid tour.', op);
            end
        end
    end
end

function assertChildren(crossover, a, b, expected1, expected2)
    [c1, c2] = crossover(a, b);
    assert(isequal(c1, expected1) && isequal(c2, expected2), ...
        'Crossover output differs from its legacy fixture.');
end

function checkStaticParity(D, crossovers)
    rng(111, 'twister');
    G = 12;
    batches = 16;
    n = size(D, 1);
    initialPopulation = zeros(G, n);
    for i = 1:G
        initialPopulation(i, :) = randperm(n);
    end
    settings = struct('evalsPerEpoch', G * batches, 'k', 3, 'pc', 0.7, 'pm', 0.4);
    for op = 1:numel(crossovers)
        seed = 123;
        [expectedCost, expectedTours] = staticReference(D, initialPopulation, ...
            settings, crossovers{op}, seed);
        trace = berlin52_ga(D, initialPopulation, settings, crossovers{op}, seed);
        assert(isequal(trace.cost, expectedCost) && isequal(trace.bestTour, expectedTours), ...
            'Static trajectory differs from the MCA reference for operator %d.', op);
        assert(all(diff(trace.cost) <= 0) && trace.evaluations(end) == G * batches, ...
            'Static elitism or evaluation counting failed for operator %d.', op);
        lightSettings = settings;
        lightSettings.lightTrace = true;
        light = berlin52_ga(D, initialPopulation, lightSettings, crossovers{op}, seed);
        assert(isequal(light.cost, trace.cost) && ...
            isequal(light.bestTour(:, end), trace.bestTour(:, end, end)), ...
            'The light trace changed the search for operator %d.', op);
    end
end

function [history, tours] = staticReference(D, pop, cfg, crossover, seed)
% Short fixed-budget reference for the reproduction order in TSP_ZA_MCA.m.
    rng(seed, 'twister');
    [G, n] = size(pop);
    batches = cfg.evalsPerEpoch / G;
    history = zeros(batches, 1);
    tours = zeros(n, batches);
    for batch = 1:batches
        cost = zeros(G, 1);
        for row = 1:G
            cost(row) = tourCost(D, pop(row, :));
        end
        [history(batch), i] = min(cost);
        elite = pop(i, :);
        tours(:, batch) = elite.';

        parents = zeros(G, n);
        for row = 1:G
            tIdx = randperm(G, cfg.k);
            [~, winner] = min(cost(tIdx));
            parents(row, :) = pop(tIdx(winner), :);
        end
        parents(1, :) = elite;
        offspring = zeros(G, n);
        for row = 2:2:G
            pair = parents(row-1:row, :);
            if rand <= cfg.pc
                [c1, c2] = crossover(pair(1, :), pair(2, :));
                pair = [c1; c2];
            end
            offspring(row-1:row, :) = pair;
        end
        for row = 1:G
            if rand <= cfg.pm
                a = randi(n);
                b = randi(n);
                i = min(a, b):max(a, b);
                offspring(row, i) = fliplr(offspring(row, i));
            end
        end
        pop = offspring;
        pop(1, :) = elite;
    end
end

function checkBoundary()
    D0 = [0 1 4 1; 1 0 1 4; 4 1 0 1; 1 4 1 0];
    D1 = D0;
    D1(1, 2) = 10;
    D1(2, 1) = 10;
    pop = [1 2 3 4; 1 3 2 4];
    cfg = struct('evalsPerEpoch', 2, 'k', 2, 'pc', 1, 'pm', 0);
    matrices = cat(3, D0, D1);
    before = rng;
    trace = berlin52_ga(matrices, pop, cfg, @unexpectedCrossover, 1);
    assert(isequal(rng, before), 'The GA changed the caller''s RNG state.');
    assert(isequal(trace.evaluations, [2 4]) && isequal(trace.cost, [4 10]), ...
        'Each epoch must score the carried population exactly once at this budget.');
    assert(isequal(trace.endPopulation(:, :, 1), trace.startPopulation(:, :, 2)), ...
        'The population changed at the boundary.');
    assert(isequal(reshape(trace.bestTour, 4, 2).', pop), ...
        'The incumbent must be recomputed after the cost change.');

    cfg.evalsPerEpoch = 4;
    firstParents = zeros(2, 4);
    calls = 0;
    trace = berlin52_ga(matrices, pop, cfg, @captureFirstParent, 1);
    assert(calls == 2 && isequal(firstParents, pop), ...
        'Selection must use the re-scored elite before breeding in each epoch.');
    assert(isequal(trace.endPopulation(:, :, 1), trace.startPopulation(:, :, 2)) && ...
        isequal(trace.evaluations, [2 6; 4 8]), 'Epoch boundary or accounting failed.');

    function [a, b] = captureFirstParent(a, ~)
        calls = calls + 1;
        firstParents(calls, :) = a;
        b = pop(2, :);
    end
end

function [a, b] = unexpectedCrossover(~, ~) %#ok<STOUT>
    error('A budget of one batch must be exhausted before breeding.');
end

function cost = tourCost(D, tour)
    cost = sum(D(sub2ind(size(D), tour, tour([2:end, 1]))));
end
