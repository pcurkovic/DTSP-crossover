function check_dtsp_weights(tspFile)
%CHECK_DTSP_WEIGHTS  Sanity checks for makeDTSPWeights on one instance.
%   check_dtsp_weights('data/berlin52.tsp')
%   Hard checks error out; the printed table should be close to these values,
%   which come from the exact replica of the C++ generator (kroA200):
%     m      undirected arcs touched after 1st change   noise sd / original
%     0.10   0.19                                       0.20
%     0.25   0.44                                       0.20
%     0.50   0.75                                       0.20
%     0.75   0.94                                       0.20
%   UNTESTED in MATLAB.
    coords = read_tsplib_coords(tspFile);
    n = size(coords, 1);
    fprintf('Instance %s, n = %d\n', tspFile, n);
    fprintf('%-6s %-22s %-18s %-18s\n', 'm', 'arcs touched (epoch 2)', 'noise sd/original', 'mean cost change');
    for m = [0.1 0.25 0.5 0.75]
        [M, info] = makeDTSPWeights(coords, m, 6, 11);
        for t = 1:size(M, 3)
            D = M(:, :, t);
            assert(isequal(D, D.') && all(diag(D) == 0) && all(D(:) >= 0) && ...
                all(D(:) == round(D(:))), 'Epoch %d matrix is not symmetric/integer/nonnegative.', t);
        end
        dx = coords(:, 1) - coords(:, 1).';
        dy = coords(:, 2) - coords(:, 2).';
        e = floor(sqrt(dx .^ 2 + dy .^ 2) + 0.5);
        assert(isequal(M(:, :, 1), e), 'Epoch 1 must equal the original instance.');
        iu = triu(true(n), 1);
        rel = (M(:, :, 2) - e) ./ max(e, 1);
        sdRel = std(rel(iu & M(:, :, 2) ~= e));
        last = M(:, :, 6);
        drift = mean(last(iu)) / mean(e(iu)) - 1;
        fprintf('%-6.2f %-22.2f %-18.3f %-+18.2f%%\n', m, info.fractionTouched(2), sdRel, 100 * drift);
        assert(abs(info.fractionTouched(2) - (1 - (1 - m)^2)) < 0.05, ...
            'Share of touched arcs is far from 1-(1-m)^2 for m = %.2f.', m);
        % same seed, same environment; different seed, different environment
        M2 = makeDTSPWeights(coords, m, 6, 11);
        M3 = makeDTSPWeights(coords, m, 6, 12);
        assert(isequal(M, M2) && ~isequal(M, M3), 'Seed control failed.');
    end
    fprintf('DTSP weight-change checks passed.\n');
end
