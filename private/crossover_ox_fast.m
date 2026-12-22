function [Child1, Child2] = crossover_ox_fast(P1, P2, GR)
% Order Crossover (OX) – vectorized & preallocated (fast)
% P1,P2 are 1×n permutations. GR is optional (defaults to n).

    if nargin < 3, GR = numel(P1); end

    % 1) choose cut points
    cut = sort(randperm(GR,2));
    bp1  = cut(1); 
    bp2  = cut(2);

    % 2) init + copy middle segments
    Child1 = zeros(1,GR);
    Child2 = zeros(1,GR);
    seg1   = P1(bp1:bp2);
    seg2   = P2(bp1:bp2);
    Child1(bp1:bp2) = seg1;
    Child2(bp1:bp2) = seg2;

    % 3) fast membership via boolean masks (no ismember in loops)
    used1 = false(1,GR); used1(seg1) = true;       % cities already in Child1
    used2 = false(1,GR); used2(seg2) = true;       % cities already in Child2

    % positions outside the cut (wrap-around)
    remPos = [bp2+1:GR, 1:bp1-1];

    % circular read orders that start right after the cut and wrap to bp2
    circ2 = P2([bp2+1:GR, 1:bp2]);                 % for filling Child1
    circ1 = P1([bp2+1:GR, 1:bp2]);                 % for filling Child2

    % keep only cities not already used in the copied segment
    fill1 = circ2(~used1(circ2));
    fill2 = circ1(~used2(circ1));

    % 4) write them into remaining positions
    Child1(remPos) = fill1(1:numel(remPos));
    Child2(remPos) = fill2(1:numel(remPos));
end