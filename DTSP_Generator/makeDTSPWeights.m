function [matrices, info] = makeDTSPWeights(coords, m, nEpochs, seed, opts)
%MAKEDTSPWEIGHTS  DTSP with weight changes, following the benchmark generator
%   of Mavrovouniotis et al. (ACODTSP, IEEE Comput. Intell. Mag.).
%
%   [matrices, info] = makeDTSPWeights(coords, m, nEpochs, seed)
%   [matrices, info] = makeDTSPWeights(coords, m, nEpochs, seed, opts)
%
%   coords   n-by-2 city coordinates (TSPLIB EUC_2D), see read_tsplib_coords
%   m        magnitude of change in (0, 1]; Paper 2 uses 0.1, 0.25, 0.5, 0.75
%   nEpochs  number of environments (matrices(:,:,1) ... matrices(:,:,nEpochs))
%   seed     seed of the environment stream (independent of the algorithm)
%   opts     optional struct:
%              sigmaFraction  noise sd as a fraction of the original distance
%                             (default 0.2, the generator's value)
%              firstEpochChanged  false (default): epoch 1 is the original
%                             instance, so a static run can share it;
%                             true: epoch 1 already carries one change, as in
%                             the original code (initialize_environment)
%
%   Rule of the generator, reproduced here:
%     * original integer distance e_ij = floor(sqrt(dx^2 + dy^2) + 0.5);
%     * each change picks m*n*(n-1) DIRECTED pairs (i,j); every pick resets the
%       symmetric arc to e_ij + N(0, (0.2*e_ij)^2), replacing any earlier noise
%       on that arc (noise does not accumulate); unpicked arcs keep their
%       current cost. Because both (i,j) and (j,i) can be picked, the share of
%       UNDIRECTED arcs touched per change is about 1-(1-m)^2;
%     * costs are truncated to integers; if a cost is not positive,
%       e_ij + |noise| is used instead.
%
%   Differences from the C++ code: MATLAB's generator (full resolution)
%   replaces rand()%10000, so sequences differ for the same seed, and noise
%   comes from randn instead of the polar method. The distributions match; the
%   logic was checked against an exact replica of the C++ code (identical
%   matrices at m = 0.1, 0.25, 0.5, 0.75) and the vectorised selection used
%   here reproduced its statistics. This MATLAB file itself is UNTESTED.
%
%   info.fractionTouched(t)  share of undirected arcs with noise in epoch t
%   info.opts                options used

    if nargin < 5, opts = struct(); end
    if ~isfield(opts, 'sigmaFraction'), opts.sigmaFraction = 0.2; end
    if ~isfield(opts, 'firstEpochChanged'), opts.firstEpochChanged = false; end
    n = size(coords, 1);
    assert(m > 0 && m <= 1, 'm must be in (0, 1].');
    assert(nEpochs >= 1 && n >= 3, 'Need at least 3 cities and 1 epoch.');

    dx = coords(:, 1) - coords(:, 1).';
    dy = coords(:, 2) - coords(:, 2).';
    e = floor(sqrt(dx .^ 2 + dy .^ 2) + 0.5);          % TSPLIB nint, symmetric
    F = zeros(n);                                       % current noise per arc
    rs = RandStream('twister', 'Seed', seed);
    offDiag = ~eye(n);
    nArcs = n * (n - 1) / 2;

    matrices = zeros(n, n, nEpochs);
    info.fractionTouched = zeros(1, nEpochs);
    for t = 1:nEpochs
        if t > 1 || opts.firstEpochChanged
            F = applyChange(F, e, m, opts.sigmaFraction, rs);
        end
        matrices(:, :, t) = costs(e, F, offDiag);
        info.fractionTouched(t) = nnz(triu(F ~= 0, 1)) / nArcs;
    end
    info.opts = opts;
end

function F = applyChange(F, e, m, sigmaFraction, rs)
    n = size(e, 1);
    changes = floor(abs(m * n * (n - 1)));              % directed picks per change
    % Pass over directed pairs in row-major order, each picked with prob. m,
    % until `changes` picks are reached (self pairs are picked too, no effect).
    pickMask = (rand(rs, n, n) <= m).';                 % transpose: row-major order
    picks = find(pickMask);
    [pi_, pj_] = ind2sub([n, n], picks);                % column index = i, row = j
    sel = [pj_, pi_];                                   % [i, j] in row-major order
    sel = sel(1:min(changes, size(sel, 1)), :);
    k = size(sel, 1);
    if k < changes
        % Top up with uniformly chosen pairs not picked yet (same distribution
        % as the original rejection loop).
        chosen = false(n);
        chosen(sub2ind([n, n], sel(:, 1), sel(:, 2))) = true;
        free = find(~chosen);
        extra = free(randperm(rs, numel(free), changes - k));
        [ei, ej] = ind2sub([n, n], extra);
        sel = [sel; ei(:), ej(:)];
    end
    keep = sel(:, 1) ~= sel(:, 2);                      % self pairs have sigma = 0
    i = sel(keep, 1);
    j = sel(keep, 2);
    noise = randn(rs, numel(i), 1) .* (sigmaFraction * e(sub2ind([n, n], i, j)));
    % A pair picked as (i,j) and (j,i): the later pick overwrites the earlier.
    key = min(i, j) * (n + 1) + max(i, j);
    [~, last] = unique(key, 'last');
    i = i(last); j = j(last); noise = noise(last);
    F(sub2ind([n, n], i, j)) = noise;
    F(sub2ind([n, n], j, i)) = noise;
end

function D = costs(e, F, offDiag)
    D = fix(e + F);                                      % truncation toward zero
    bad = (D <= 0) & offDiag;
    D(bad) = fix(e(bad) + abs(F(bad)));
    D(~offDiag) = 0;
end
