function [lb, info] = subtour_lp_bound(D)
%SUBTOUR_LP_BOUND  Held-Karp (subtour LP) lower bound of a symmetric TSP.
%   [lb, info] = subtour_lp_bound(D)
%   Degree-2 LP over undirected edges, 0 <= x_e <= 1, with subtour
%   elimination cuts sum_{e in E(S)} x_e <= |S| - 1 separated exactly: from
%   connected components when the support graph is disconnected, otherwise
%   from minimum s-t cuts (maxflow from city 1 to every other city). Stops
%   when no cut below 2 remains, so lb is the subtour-LP optimum, a valid
%   lower bound on the optimal tour (for integer costs, ceil(lb) is too).
%   info.rounds, info.cuts, info.seconds. Same model as solve_tsp_exact
%   without the integrality requirement. Requires the Optimization Toolbox.
    t = tic;
    n = size(D, 1);
    assert(isequal(D, D.') && all(diag(D) == 0), 'D must be symmetric with a zero diagonal.');
    [I, J] = find(triu(true(n), 1));
    nE = numel(I);
    c = D(sub2ind([n n], I, J));
    Aeq = sparse([I; J], [1:nE, 1:nE]', 1, n, nE);
    beq = 2 * ones(n, 1);
    A = sparse(0, nE); b = zeros(0, 1);
    opts = optimoptions('linprog', 'Algorithm', 'dual-simplex', 'Display', 'off');
    rounds = 0;
    while true
        rounds = rounds + 1;
        [x, lb, flag] = linprog(c, A, b, Aeq, beq, zeros(nE, 1), ones(nE, 1), opts);
        assert(flag == 1, 'LP failed (exitflag %d).', flag);
        s = x > 1e-9;
        G = graph(I(s), J(s), x(s), n);
        comp = conncomp(G);
        cuts = {};
        if max(comp) > 1
            for k = 1:max(comp), cuts{end + 1} = find(comp == k); end %#ok<AGROW>
        else
            for tt = 2:n
                [f, ~, cs] = maxflow(G, 1, tt);
                if f < 2 - 1e-6, cuts{end + 1} = cs(:)'; end %#ok<AGROW>
            end
        end
        if isempty(cuts), break, end
        keys = unique(cellfun(@(v) sprintf('%d,', sort(v)), cuts, 'UniformOutput', false));
        for k = 1:numel(keys)
            S = sscanf(keys{k}, '%d,');
            if numel(S) > n / 2, S = setdiff((1:n)', S); end
            inS = false(n, 1); inS(S) = true;
            A = [A; sparse(1, find(inS(I) & inS(J)), 1, 1, nE)]; %#ok<AGROW>
            b = [b; numel(S) - 1]; %#ok<AGROW>
        end
    end
    info = struct('rounds', rounds, 'cuts', numel(b), 'seconds', toc(t));
end
