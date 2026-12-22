function coords = generate_netgen_clustered(n, k, seed, name)
%GENERATE_NETGEN_CLUSTERED  Clustered TSP instance following netgen's rule.
%   coords = generate_netgen_clustered(100, 10, 2026, 'netgenC100')
%
%   Reimplements generateClusteredNetwork of the R package netgen (J. Bossek,
%   https://github.com/jakobbossek/netgen) with its defaults:
%     * k cluster centres from a maximin Latin hypercube design, stretched to
%       [lower, upper]^2 = [0, 100]^2;
%     * points split equally over the clusters (floor(n/k) each), the
%       remainder added to one randomly chosen cluster;
%     * points of cluster i ~ Normal(centre_i, d_i * I), where d_i is the
%       Euclidean distance from centre i to the nearest other centre (so the
%       standard deviation is sqrt(d_i), as in netgen);
%     * points outside the bounds are mirrored back ('mirror' handling).
%   MATLAB's random generator and lhsdesign replace R's, so the instance is
%   not bit-identical to an R call with the same seed; the instance file
%   itself is the fixed benchmark.
%   For TSPLIB EUC_2D (integer distances) the coordinates are scaled by 1000
%   and rounded, which keeps the cluster geometry. Writes data/<name>.tsp.
    lower = 0; upper = 100; scale = 1000;
    rng(seed, 'twister');
    centres = lower + (upper - lower) * lhsdesign(k, 2, 'criterion', 'maximin', 'iterations', 1000);
    Dc = sqrt((centres(:, 1) - centres(:, 1).').^2 + (centres(:, 2) - centres(:, 2).').^2);
    Dc(1:k+1:end) = inf;
    dnn = min(Dc, [], 2);
    m = floor(n / k);
    counts = m * ones(k, 1);
    j = randi(k);
    counts(j) = counts(j) + (n - m * k);
    coords = zeros(0, 2);
    for i = 1:k
        pts = centres(i, :) + sqrt(dnn(i)) * randn(counts(i), 2);
        coords = [coords; pts]; %#ok<AGROW>
    end
    low = coords < lower; coords(low) = lower + abs(coords(low) - lower);
    high = coords > upper; coords(high) = upper - abs(coords(high) - upper);
    coords = round(scale * coords);
    assert(size(unique(coords, 'rows'), 1) == n, 'Two cities coincide after rounding; use another seed.');
    root = fileparts(mfilename('fullpath'));
    fid = fopen(fullfile(root, 'data', [name '.tsp']), 'w');
    fprintf(fid, 'NAME : %s\n', name);
    fprintf(fid, ['COMMENT : clustered, netgen rule (Bossek): %d maximin-LHS centres in [0,100]^2, ' ...
        'normal clusters with variance = distance to nearest centre, mirror bounds; seed %d; coordinates x%d, rounded\n'], ...
        k, seed, scale);
    fprintf(fid, 'TYPE : TSP\nDIMENSION : %d\nEDGE_WEIGHT_TYPE : EUC_2D\nNODE_COORD_SECTION\n', n);
    for i = 1:n
        fprintf(fid, '%d %d %d\n', i, coords(i, 1), coords(i, 2));
    end
    fprintf(fid, 'EOF\n');
    fclose(fid);
    fprintf('%s: %d cities, %d clusters (sizes %s), nearest-centre distances %.1f-%.1f\n', ...
        name, n, k, mat2str(counts.'), min(dnn), max(dnn));
end
