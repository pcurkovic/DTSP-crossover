function [Child1, Child2] = crossover_aex_fast(P1, P2, GR)
% Alternating-Edges Crossover (AEX) — O(n) per child, no find() in loop
% P1, P2 are 1×n permutations. GR optional (defaults to n).

    if nargin < 3, GR = numel(P1); end
    n = GR;

    % ----- precompute next-city maps for both parents (wrap-around) -----
    % next1(c) = city that succeeds c in P1
    pos1         = zeros(1,n,'uint32'); pos1(P1) = 1:n;
    pos2         = zeros(1,n,'uint32'); pos2(P2) = 1:n;
    next1        = zeros(1,n,'uint32');
    next2        = zeros(1,n,'uint32');
    idx          = uint32(1:n);
    idxN1        = pos1(idx) + 1;  idxN1(idxN1>n) = 1;
    idxN2        = pos2(idx) + 1;  idxN2(idxN2>n) = 1;
    next1(idx)   = uint32(P1(idxN1));
    next2(idx)   = uint32(P2(idxN2));

    % Build both children
    Child1 = build_child_aex(P1, next1, next2);
    Child2 = build_child_aex(P2, next2, next1);

    % Cast back to double if your pipeline expects it
    Child1 = double(Child1);
    Child2 = double(Child2);
end

function child = build_child_aex(startParent, nextA, nextB)
    % startParent gives the starting city
    n = numel(startParent);
    child   = zeros(1,n,'uint32');
    visited = false(1,n);

    % doubly-linked list of unvisited cities: 1–2–…–n
    nextAlive = uint32([2:n, 0]);          % 0 == null
    prevAlive = uint32([0, 1:n-1]);
    head      = uint32(1);

    % helper: remove u from the alive list in O(1)
    function take(u)
        pu = prevAlive(u); nu = nextAlive(u);
        if pu == 0, head = nu; else, nextAlive(pu) = nu; end
        if nu ~= 0, prevAlive(nu) = pu; end
        nextAlive(u) = uint32(0); prevAlive(u) = uint32(0);
        visited(u)   = true;
    end

    % start at the first city of the starting parent
    cur = uint32(startParent(1));
    child(1) = cur; take(cur);

    useA = false;  % alternate A,B,A,B,...
    for t = 2:n
        if useA, nxt = nextA(cur); else, nxt = nextB(cur); end

        if ~visited(nxt)
            cur = nxt;                 % take the intended alternating edge
        else
            % fallback: take first unvisited city (O(1) using the list head)
            cur = head;                % deterministic & fast
        end

        child(t) = cur; take(cur);
        useA = ~useA;
    end
end