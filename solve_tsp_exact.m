function [optCost, tour, info] = solve_tsp_exact(D, opts)
%SOLVE_TSP_EXACT  Exact optimum of a symmetric TSP with intlinprog.
%   [optCost, tour, info] = solve_tsp_exact(D)
%   D is a symmetric n-by-n cost matrix (zero diagonal). Uses the DFJ model
%   on undirected edges: x_e in {0,1}, every city has degree 2, and subtour
%   elimination constraints sum_{e in E(S)} x_e <= |S| - 1 are added only for
%   subtours that appear in a solution (lazy cuts), until the solution is one
%   tour. This is the formulation of MathWorks' TSP example and scales to a
%   few hundred cities; MTZ does not.
%
%   opts.maxIterations  cut rounds before giving up (default 500)
%   opts.display        true prints one line per cut round (default false)
%
%   info.iterations, info.cuts, info.seconds, info.exitflag (of the final round),
%   info.absgap, info.relgap, info.lowerbound, info.nodes (final round: the
%   certificate; with integer costs the optimum is proven when exitflag = 1
%   and absgap < 1), info.exitflagsAll (every round)
%   Requires the Optimization Toolbox.
    if nargin < 2, opts = struct(); end
    if ~isfield(opts, 'maxIterations'), opts.maxIterations = 500; end
    if ~isfield(opts, 'display'), opts.display = false; end
    started = tic;
    n = size(D, 1);
    assert(isequal(D, D.') && all(diag(D) == 0), 'D must be symmetric with a zero diagonal.');

    [I, J] = find(triu(true(n), 1));               % edge list, i < j
    nE = numel(I);
    c = D(sub2ind([n n], I, J));
    Aeq = sparse([I; J], [1:nE, 1:nE]', 1, n, nE); % degree of every city
    beq = 2 * ones(n, 1);
    A = sparse(0, nE);
    b = zeros(0, 1);
    lb = zeros(nE, 1);
    ub = ones(nE, 1);
    % Certified optimality: intlinprog's default RelativeGapTolerance (1e-4)
    % may stop with up to 0.01% slack. With integer costs a gap below 1 proves
    % optimality, so stop only when U - L < 1 (or exactly 0 otherwise).
    if all(c == round(c))
        ilpOpts = optimoptions('intlinprog', 'Display', 'off', ...
            'RelativeGapTolerance', 0, 'AbsoluteGapTolerance', 0.99);
    else
        ilpOpts = optimoptions('intlinprog', 'Display', 'off', ...
            'RelativeGapTolerance', 0, 'AbsoluteGapTolerance', 0);
    end
    if isfield(opts, 'legacyTolerance') && opts.legacyTolerance
        ilpOpts = optimoptions('intlinprog', 'Display', 'off');   % defaults, as in the first run
    end

    info.cuts = 0;
    info.exitflagsAll = zeros(1, 0);
    for it = 1:opts.maxIterations
        [x, fval, exitflag, out] = intlinprog(c, 1:nE, A, b, Aeq, beq, lb, ub, ilpOpts);
        info.exitflagsAll(end + 1) = exitflag;
        assert(exitflag > 0, 'intlinprog failed (exitflag %d).', exitflag);
        sel = x > 0.5;
        G = graph(I(sel), J(sel), [], n);
        comp = conncomp(G);
        nComp = max(comp);
        if opts.display
            fprintf('  round %d: cost %g, %d subtours\n', it, fval, nComp);
        end
        if nComp == 1
            break
        end
        % one cut per subtour: edges with both ends inside the subtour
        newA = sparse(nComp, nE);
        newb = zeros(nComp, 1);
        for k = 1:nComp
            inS = comp == k;
            newA(k, :) = (inS(I) & inS(J)).'; %#ok<SPRIX>
            newb(k) = nnz(inS) - 1;
        end
        A = [A; newA]; %#ok<AGROW>
        b = [b; newb]; %#ok<AGROW>
        info.cuts = info.cuts + nComp;
    end
    assert(nComp == 1, 'No single tour after %d cut rounds.', opts.maxIterations);

    % tour order from the selected edges
    tour = zeros(1, n);
    tour(1) = 1;
    prev = 0;
    for k = 2:n
        nb = neighbors(G, tour(k-1)).';
        nb = nb(nb ~= prev);
        prev = tour(k-1);
        tour(k) = nb(1);
    end
    optCost = sum(D(sub2ind([n n], tour, tour([2:end, 1]))));
    assert(abs(optCost - fval) < 1e-6 * max(1, abs(fval)), 'Tour cost differs from the ILP objective.');
    info.iterations = it;
    info.seconds = toc(started);
    info.exitflag = exitflag;                      % 1 = solved to the gap tolerance; 2 = stopped early
    info.absgap = out.absolutegap;
    info.relgap = out.relativegap;
    info.lowerbound = fval - out.absolutegap;
    info.nodes = out.numnodes;
end
