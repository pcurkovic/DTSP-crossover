function validate_eax(D)
%VALIDATE_EAX  Checks of the EAX crossover (private/crossover_eax.m).
%   validate_eax(D)   D = Berlin52 cost matrix
%   1. children are valid tours for random parents of several sizes, both
%      E-set strategies;
%   2. identical parents give identical children;
%   3. parents that differ by one 2-opt move form exactly one AB-cycle, so the
%      child built on A must have exactly B's edges (and vice versa);
%   4. children inherit most of their edges from the parents (only the
%      subtour merges add new edges; they may also remove a common edge,
%      as in the original algorithm);
%   5. a short static GA run with EAX on Berlin52 improves the tour strongly.
    previousRng = rng;
    restoreRng = onCleanup(@() rng(previousRng));
    rng(2024, 'twister');
    inherited = [];
    for n = [4 5 8 20 52]
        P = rand(n, 2) * 100;
        Dn = round(sqrt((P(:, 1) - P(:, 1).').^2 + (P(:, 2) - P(:, 2).').^2));
        for trial = 1:40
            a = randperm(n); b = randperm(n);
            for strategy = {'rand', 'single'}
                [c1, c2] = crossover_eax(a, b, Dn, strategy{1});
                assert(isequal(sort(c1), 1:n) && isequal(sort(c2), 1:n), 'EAX: invalid tour (n = %d).', n);
                if n == 52
                    parentEdges = union(edges(a), edges(b), 'rows');
                    inherited(end+1) = mean(ismember(edges(c1), parentEdges, 'rows')); %#ok<AGROW>
                end
            end
            [c1, c2] = crossover_eax(a, a, Dn);
            assert(isequal(c1, a) && isequal(c2, a), 'EAX: identical parents must give identical children.');
        end
        % one 2-opt move apart -> one AB-cycle -> child on A equals B
        a = 1:n;
        i = 2; j = max(3, n - 1);
        b = a; b(i:j) = fliplr(b(i:j));
        [c1, c2] = crossover_eax(a, b, Dn);
        if ~isequal(sortrows(edges(a)), sortrows(edges(b)))
            assert(isequal(sortrows(edges(c1)), sortrows(edges(b))) && ...
                isequal(sortrows(edges(c2)), sortrows(edges(a))), 'EAX: single AB-cycle case failed (n = %d).', n);
        end
    end
    assert(mean(inherited) > 0.8, 'EAX: children inherit only %.0f%% of their edges.', 100 * mean(inherited));
    % short static GA on Berlin52: EAX must get close to the optimum (7542)
    n = size(D, 1);
    rng(7, 'twister');
    G = 50; pop = zeros(G, n);
    for k = 1:G, pop(k, :) = randperm(n); end
    s = struct('evalsPerEpoch', G * 150, 'k', 3, 'pc', 0.7, 'pm', 0.4, 'lightTrace', true, ...
        'crossoverNeedsCosts', true);
    trace = berlin52_ga(D, pop, s, @crossover_eax, 1);
    gap = 100 * (trace.cost(end) / 7542 - 1);
    assert(gap < 10, 'EAX: short Berlin52 run ended %.1f%% above the optimum.', gap);
    fprintf(['EAX checks passed (random parents, n = 52: %.0f%% of child edges inherited; ' ...
        'short Berlin52 run: %.2f%% above the optimum after 150 generations).\n'], 100 * mean(inherited), gap);
end

function E = edges(t)
    E = sort([t(:) reshape(t([2:end 1]), [], 1)], 2);
end
