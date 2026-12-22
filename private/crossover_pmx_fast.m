function [C1, C2] = crossover_pmx_fast(P1, P2, GR)
%PMX crossover (fast O(n) implementation)
% P1, P2 ... 1×n permutations (row vectors)
% GR     ... (optional) n, defaults to numel(P1)
%
% Child1 keeps the segment from P1, Child2 keeps the segment from P2.

    if nargin < 3, GR = numel(P1); end
    n = GR;

    % ensure row and cast once
    if size(P1,1)>1, P1 = P1.'; end
    if size(P2,1)>1, P2 = P2.'; end
    a = uint32(P1); b = uint32(P2);

    % random cut points
    cp = sort(randperm(n,2));
    l = cp(1); r = cp(2);

    % build both children
    C1 = pmx_one(a, b, l, r);  % child keeps segment from a, fills from b
    C2 = pmx_one(b, a, l, r);  % symmetric

    % cast back to double if the rest of your pipeline expects double
    C1 = double(C1);
    C2 = double(C2);
end

function child = pmx_one(keepParent, fillParent, l, r)
    % keepParent = A, fillParent = B in the PMX description
    n = numel(keepParent);

    child = zeros(1,n,'uint32');

    % 1) copy segment from A
    segA = keepParent(l:r);
    child(l:r) = segA;

    % 2) constant-time membership + mapping tables for conflict resolution
    %    A2B(x) = the gene in B paired with x (only for x in A's segment)
    %    membership 'inA' lets us test “is x in A’s kept segment?” in O(1)
    inA        = false(1,n);           inA(double(segA)) = true;
    segB       = fillParent(l:r);
    A2B        = zeros(1,n,'uint32');  A2B(double(segA)) = segB;

    % 3) write remaining positions in B order with mapping chase
    idx = [1:l-1, r+1:n];  % positions to fill
    for t = 1:numel(idx)
        i = idx(t);
        g = fillParent(i);            % candidate gene from B

        % while gene conflicts with A’s kept segment, follow mapping A->B
        % this is a short chain (in practice 0–2 hops)
        while inA(double(g))
            g = A2B(double(g));
        end

        child(i) = g;
    end
end