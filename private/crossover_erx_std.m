function [c1, c2] = crossover_erx_std(p1, p2, opts)
%CROSSOVER_ERX_STD  Edge Recombination Crossover as in the literature (fast version).
%
%   [c1, c2] = crossover_erx_std(p1, p2)
%   [c1, c2] = crossover_erx_std(p1, p2, opts)
%
%   Algorithm (Whitley, Starkweather & Fuquay 1989; common-edge enhancement
%   by Starkweather et al. 1991, "Enhanced Edge Recombination"):
%     1. Build an edge map: for every city the set of DISTINCT neighbours
%        in either parent (an edge present in both parents is listed once).
%     2. Start at the first city of a parent.
%     3. Append the current city to the child and remove it from all edge lists.
%     4. If the current city's list is not empty, move to the neighbour whose
%        own list is shortest. Ties are broken at random.
%     5. If the list is empty, move to a randomly chosen unvisited city.
%     6. Repeat until the child is complete.
%   With opts.common = true (Enhanced ERX), step 4 first restricts the choice
%   to edges that both parents share, if the current city has any.
%
%   Two children: c1 starts at p1(1), c2 starts at p2(1). Both are built from
%   the same edge map, which is computed once per call.
%
%   opts (all optional):
%     tie     'random' (default, as in the literature) or 'lowest'
%             ('lowest' = lowest city index; deterministic when no dead end
%             occurs, and reproduces Paper 1's 9-city example)
%     common  false (default, original ERX) or true (Enhanced ERX)
%     start   'parent' (default: first city of each parent) or 'random'
%
%   Speed: no unique/ismember/find inside loops. The edge map is built with
%   vector operations, and "removing" a city from the lists is replaced by
%   skipping visited cities and decrementing a degree counter. This gives the
%   same children as the textbook procedure (checked on 8,400 random children
%   against the earlier implementation in a Python port, sizes 2..52).
%   Random numbers come from rand (global stream), only for ties, dead ends
%   and start='random'.
%   UNTESTED in MATLAB: run check_crossover_properties and the validation.

    tieLowest = false;
    common = false;
    startRandom = false;
    if nargin >= 3 && ~isempty(opts)
        if isfield(opts, 'tie')
            assert(any(strcmp(opts.tie, {'random', 'lowest'})), 'opts.tie must be random or lowest.');
            tieLowest = strcmp(opts.tie, 'lowest');
        end
        if isfield(opts, 'common'), common = logical(opts.common); end
        if isfield(opts, 'start')
            assert(any(strcmp(opts.start, {'parent', 'random'})), 'opts.start must be parent or random.');
            startRandom = strcmp(opts.start, 'random');
        end
    end

    if size(p1, 1) > 1, p1 = p1.'; end
    if size(p2, 1) > 1, p2 = p2.'; end
    p1 = double(p1);
    p2 = double(p2);
    n = numel(p1);

    if startRandom
        s = [p1(1), p2(1)];
        s1 = s(1 + (rand >= 0.5));
        s2 = s(1 + (rand >= 0.5));
    else
        s1 = p1(1);
        s2 = p2(1);
    end

    [N, C, deg] = edge_map(p1, p2, n);
    c1 = erx_build(N, C, deg, n, s1, tieLowest, common);
    c2 = erx_build(N, C, deg, n, s2, tieLowest, common);
end

function [N, C, deg] = edge_map(a, b, n)
    % N(k,:) = distinct neighbours of city k (0 = empty slot),
    % C(k,:) = edge (k, N(k,j)) is present in both parents.
    nxtA = zeros(1, n); prvA = zeros(1, n);
    nxtB = zeros(1, n); prvB = zeros(1, n);
    nxtA(a) = a([2:n, 1]);
    prvA(a) = a([n, 1:n-1]);
    nxtB(b) = b([2:n, 1]);
    prvB(b) = b([n, 1:n-1]);
    c1 = nxtA(:); c2 = prvA(:); c3 = nxtB(:); c4 = prvB(:);
    z2 = (c2 == c1);                                  % only when n = 2
    z3 = (c3 == c1) | (c3 == c2);                     % edge already listed from parent A
    z4 = (c4 == c3) | (c4 == c1) | (c4 == c2);
    N = [c1, c2 .* ~z2, c3 .* ~z3, c4 .* ~z4];
    C = [(c1 == c3) | (c1 == c4), ((c2 == c3) | (c2 == c4)) & ~z2, ...
         false(n, 1), false(n, 1)];
    deg = sum(N ~= 0, 2).';                           % remaining distinct neighbours
end

function child = erx_build(N, C, deg, n, cur, tieLowest, common)
    alive = true(1, n);
    child = zeros(1, n);
    pool = zeros(1, 4);
    poolC = zeros(1, 4);
    for t = 1:n
        child(t) = cur;
        alive(cur) = false;

        % cur leaves the edge lists of its neighbours: decrement their degree
        for j = 1:4
            u = N(cur, j);
            if u > 0 && alive(u)
                deg(u) = deg(u) - 1;
            end
        end
        if t == n, break; end

        % neighbours with the shortest list (all, and shared-edge ones)
        cnt = 0; best = Inf;
        cntC = 0; bestC = Inf;
        for j = 1:4
            u = N(cur, j);
            if u > 0 && alive(u)
                d = deg(u);
                if d < best
                    best = d; cnt = 1; pool(1) = u;
                elseif d == best
                    cnt = cnt + 1; pool(cnt) = u;
                end
                if common && C(cur, j)
                    if d < bestC
                        bestC = d; cntC = 1; poolC(1) = u;
                    elseif d == bestC
                        cntC = cntC + 1; poolC(cntC) = u;
                    end
                end
            end
        end

        if cnt == 0
            idx = find(alive);                       % dead end: random unvisited city
            cur = idx(floor(rand * numel(idx)) + 1);
        else
            if cntC > 0
                k = cntC; cand = poolC;
            else
                k = cnt; cand = pool;
            end
            if k == 1
                cur = cand(1);
            elseif tieLowest
                cur = min(cand(1:k));
            else
                cur = cand(floor(rand * k) + 1);
            end
        end
    end
end
