function [child1, child2] = crossover_eax(a, b, D, strategy)
%CROSSOVER_EAX  Edge Assembly Crossover (Nagata & Kobayashi) for the symmetric TSP.
%   [child1, child2] = crossover_eax(a, b, D)
%   [child1, child2] = crossover_eax(a, b, D, strategy)   'rand' (default) or 'single'
%
%   1. The edges in which the parents differ (A-only and B-only edges) are
%      decomposed into AB-cycles: closed walks that alternate between an
%      A-only and a B-only edge. Edges common to both parents are never touched.
%   2. An E-set of AB-cycles is chosen: 'rand' takes each cycle with
%      probability 0.5 (at least one), 'single' takes one random cycle.
%   3. Intermediate solution: start from parent A, remove the A-edges of the
%      E-set and add its B-edges. Every city keeps degree 2, but the result
%      can consist of several subtours.
%   4. Subtours are merged one at a time, smallest first, by the cheapest
%      2-opt-style exchange: remove an edge (u,u') of the subtour and an edge
%      (v,v') of another subtour, add (u,v),(u',v') or (u,v'),(u',v); v is
%      searched among the 10 nearest neighbours of u (all cities if none fits).
%   child1 is built on parent a, child2 on parent b (roles swapped, its own
%   random E-set). D is the cost matrix of the current environment; the
%   neighbour lists are cached per matrix. Uses MATLAB's global random stream,
%   like the other operators.
    if nargin < 4 || isempty(strategy), strategy = 'rand'; end
    n = numel(a);
    nn = neighbourLists(D, min(10, n - 1));
    adjA = tourAdjacency(a, n);
    adjB = tourAdjacency(b, n);
    cycles = abCycles(adjA, adjB, n);
    if isempty(cycles)                    % identical tours
        child1 = a; child2 = b;
        return
    end
    child1 = buildChild(adjA, cycles, 1, D, nn, n, a(1), strategy);
    child2 = buildChild(adjB, cycles, 2, D, nn, n, b(1), strategy);
end

% ------------------------------------------------------------------ helpers
function adj = tourAdjacency(t, n)
    adj = zeros(n, 2);
    adj(t, 1) = t([end, 1:end-1]);       % predecessor
    adj(t, 2) = t([2:end, 1]);           % successor
end

function cycles = abCycles(adjA, adjB, n)
    % remA(v,:), remB(v,:): A-only / B-only neighbours of v not yet used (0 = none)
    remA = adjA; remB = adjB;
    for v = 1:n
        for s = 1:2
            if any(adjB(v, :) == adjA(v, s)), remA(v, s) = 0; end
            if any(adjA(v, :) == adjB(v, s)), remB(v, s) = 0; end
        end
    end
    cycles = {};
    starts = find(any(remA > 0, 2));
    while ~isempty(starts)
        s = starts(randi(numel(starts)));
        path = s; types = zeros(1, 0);   % types(k) = 1 (A) or 2 (B) for edge k
        need = 1;
        while true
            cur = path(end);
            if need == 1, opts = remA(cur, remA(cur, :) > 0); else, opts = remB(cur, remB(cur, :) > 0); end
            w = opts(randi(numel(opts)));
            if need == 1
                remA = dropEdge(remA, cur, w);
            else
                remB = dropEdge(remB, cur, w);
            end
            path(end+1) = w; types(end+1) = need; %#ok<AGROW>
            k = numel(path) - 1;                 % position of w (path(1) is position 0)
            % closes an alternating cycle with an earlier visit of w at the same parity
            same = find(path(1:end-1) == w);
            same = same(mod((same - 1) - k, 2) == 0);
            if ~isempty(same)
                i = same(end);                   % index in path (position i-1)
                cyc = struct('u', path(i:end-1), 'v', path(i+1:end), 'type', types(i:end));
                cycles{end+1} = cyc; %#ok<AGROW>
                path = path(1:i); types = types(1:i-1);
                if numel(path) == 1
                    break
                end
                need = 3 - types(end);
            else
                need = 3 - need;
            end
        end
        starts = find(any(remA > 0, 2));
    end
end

function rem = dropEdge(rem, u, v)
    rem(u, find(rem(u, :) == v, 1)) = 0;
    rem(v, find(rem(v, :) == u, 1)) = 0;
end

function child = buildChild(adj, cycles, base, D, nn, n, startCity, strategy)
    nc = numel(cycles);
    if strcmp(strategy, 'single')
        pick = randi(nc);
    else
        pick = find(rand(1, nc) < 0.5);
        if isempty(pick), pick = randi(nc); end
    end
    % base parent's edges in the E-set leave, the other parent's edges enter
    for c = pick
        cyc = cycles{c};
        for e = 1:numel(cyc.type)
            u = cyc.u(e); v = cyc.v(e);
            if cyc.type(e) == base
                adj(u, find(adj(u, :) == v, 1)) = 0;
                adj(v, find(adj(v, :) == u, 1)) = 0;
            end
        end
    end
    for c = pick
        cyc = cycles{c};
        for e = 1:numel(cyc.type)
            u = cyc.u(e); v = cyc.v(e);
            if cyc.type(e) ~= base
                adj(u, find(adj(u, :) == 0, 1)) = v;
                adj(v, find(adj(v, :) == 0, 1)) = u;
            end
        end
    end
    adj = mergeSubtours(adj, D, nn, n);
    child = adjacencyToTour(adj, n, startCity);
end

function comp = components(adj, n)
    comp = zeros(n, 1); c = 0;
    for s = 1:n
        if comp(s), continue, end
        c = c + 1; comp(s) = c;
        prev = s; cur = adj(s, 1);
        while cur ~= s
            comp(cur) = c;
            nxt = adj(cur, 1);
            if nxt == prev, nxt = adj(cur, 2); end
            prev = cur; cur = nxt;
        end
    end
end

function adj = mergeSubtours(adj, D, nn, n)
    comp = components(adj, n);
    while max(comp) > 1
        sizes = accumarray(comp, 1);
        [~, small] = min(sizes);
        inU = comp == small;
        U = find(inU);
        best = inf; move = [];
        for pass = 1:2                         % 1: near neighbours, 2: all cities
            for u = U.'
                if pass == 1, cand = nn(u, :); else, cand = find(~inU).'; end
                cand = cand(~inU(cand));
                if isempty(cand), continue, end
                for s = 1:2
                    u2 = adj(u, s);
                    for v = cand
                        for r = 1:2
                            v2 = adj(v, r);
                            base = D(u, u2) + D(v, v2);
                            d1 = D(u, v) + D(u2, v2) - base;
                            d2 = D(u, v2) + D(u2, v) - base;
                            if d1 < best, best = d1; move = [u u2 v v2]; end
                            if d2 < best, best = d2; move = [u u2 v2 v]; end
                        end
                    end
                end
            end
            if ~isempty(move), break, end
        end
        % remove (u,u2) and (x,y); add (u,x) and (u2,y)
        u = move(1); u2 = move(2); x = move(3); y = move(4);
        adj = replaceNeighbour(adj, u, u2, x);
        adj = replaceNeighbour(adj, u2, u, y);
        adj = replaceNeighbour(adj, x, y, u);
        adj = replaceNeighbour(adj, y, x, u2);
        comp = components(adj, n);
    end
end

function adj = replaceNeighbour(adj, v, old, new)
    adj(v, find(adj(v, :) == old, 1)) = new;
end

function tour = adjacencyToTour(adj, n, startCity)
    tour = zeros(1, n);
    tour(1) = startCity; prev = 0;
    for k = 2:n
        cur = tour(k-1);
        nxt = adj(cur, 1);
        if nxt == prev, nxt = adj(cur, 2); end
        tour(k) = nxt; prev = cur;
    end
    assert(isequal(sort(tour), 1:n), 'EAX produced an invalid tour.');
end

function nn = neighbourLists(D, k)
    persistent lastD lastNN
    if isequal(D, lastD)
        nn = lastNN;
        return
    end
    n = size(D, 1);
    Dm = D; Dm(1:n+1:end) = inf;
    [~, order] = sort(Dm, 2);
    nn = order(:, 1:k);
    lastD = D; lastNN = nn;
end
