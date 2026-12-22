function certify_flagged(instances)
%CERTIFY_FLAGGED  Second certificate for maps whose first certificate is incomplete.
%   certify_flagged({'kroA100', ...})
%
%   Reads results/<instance>/optima/certificates.csv (certify_epoch_optima) and
%   takes every map that is not certified there: exit flag other than 1, final
%   absolute gap of at least 1, or an optimum that differs from the stored one.
%   Such a gap can be a reporting artefact: intlinprog's default HiGHS algorithm
%   can report "optimal at the root node" with exit flag 1, a relative gap of 0
%   and yet an absolute gap above 1. For each such map the cutting loop of
%   solve_tsp_exact is repeated to obtain its final model (degree constraints
%   plus all subtour cuts, a relaxation of the TSP), and then
%     (1) the final model is re-solved with intlinprog's legacy algorithm, an
%         independent branch and bound, with gap tolerance 0, and
%     (2) the constraint cost <= optimum - 1 is added and the model must be
%         infeasible (exit flag -2) with both algorithms.
%   Since every tour satisfies the final model and costs are integers, (2)
%   proves that no tour is cheaper than the optimum. A map is certified when
%   (1) returns the optimum with exit flag 1 and a gap below 1 and (2) holds
%   for both algorithms. Writes results/<instance>/optima/certificates_extra.csv.
    root = fileparts(mfilename('fullpath'));
    addpath(fullfile(root, 'DTSP_Generator'));
    mags = containers.Map({'m10', 'm25', 'm50', 'm75'}, {0.10, 0.25, 0.50, 0.75});
    genOpts = struct('sigmaFraction', 0.2, 'firstEpochChanged', false);
    for k = 1:numel(instances)
        inst = instances{k};
        outDir = fullfile(root, 'results', inst, 'optima');
        T = readtable(fullfile(outDir, 'certificates.csv'), 'TextType', 'string', 'Delimiter', ',');
        flagged = T(T.ExitFlag ~= 1 | T.AbsGap >= 1 | T.Optimum ~= T.StoredOptimum, :);
        coords = read_tsplib_coords(fullfile(root, 'data', [inst '.tsp']));
        D0 = floor(sqrt((coords(:,1) - coords(:,1).').^2 + (coords(:,2) - coords(:,2).').^2) + 0.5);
        rows = cell(height(flagged), 11);
        for r = 1:height(flagged)
            f = flagged(r, :);
            if f.Block == 0
                D = D0;
            else
                M = makeDTSPWeights(coords, mags(char(f.Condition)), 11, 2000 + f.Block, genOpts);
                D = M(:, :, f.Epoch);
            end
            [opt, c, A, b, Aeq, beq, lb, ub, nE] = finalModel(D);
            assert(opt == f.StoredOptimum, '%s: re-solved optimum differs from the stored one.', inst);
            oL = optimoptions('intlinprog', 'Display', 'off', 'Algorithm', 'legacy', 'RelativeGapTolerance', 0, 'AbsoluteGapTolerance', 0);
            [~, fL, efL, outL] = intlinprog(c, 1:nE, A, b, Aeq, beq, lb, ub, oL);
            efBelow = zeros(1, 2);
            for a = 1:2
                alg = ["highs", "legacy"]; alg = alg(a);
                o = optimoptions('intlinprog', 'Display', 'off', 'Algorithm', alg, 'RelativeGapTolerance', 0, 'AbsoluteGapTolerance', 0);
                [~, ~, efBelow(a)] = intlinprog(c, 1:nE, [A; c.'], [b; opt - 1], Aeq, beq, lb, ub, o);
            end
            ok = abs(fL - opt) < 1e-6 && efL == 1 && outL.absolutegap < 1 && all(efBelow == -2);
            rows(r, :) = {f.Block, f.Condition, f.Epoch, opt, f.AbsGap, round(fL), efL, outL.absolutegap, ...
                efBelow(1), efBelow(2), ok};
            fprintf('[%s] block %d %s epoch %d: optimum %d, legacy %d (exit %d, gap %g), cheaper tour infeasible: highs %d, legacy %d -> %s\n', ...
                inst, f.Block, f.Condition, f.Epoch, opt, round(fL), efL, outL.absolutegap, efBelow(1), efBelow(2), string(ok));
        end
        X = cell2table(rows, 'VariableNames', {'Block', 'Condition', 'Epoch', 'Optimum', 'HighsAbsGap', 'LegacyOptimum', ...
            'LegacyExitFlag', 'LegacyAbsGap', 'BelowOptimumExitHighs', 'BelowOptimumExitLegacy', 'Certified'});
        writetable(X, fullfile(outDir, 'certificates_extra.csv'));
        firstOK = height(T) - height(flagged);
        fprintf('%s: %d maps; first certificate %d, second certificate %d of %d flagged; certified %d of %d.\n', ...
            inst, height(T), firstOK, nnz(X.Certified), height(flagged), firstOK + nnz(X.Certified), height(T));
    end
end

function [opt, c, A, b, Aeq, beq, lb, ub, nE] = finalModel(D)
% the cutting loop of solve_tsp_exact (same model, options and cuts); returns the final model
    n = size(D, 1);
    [I, J] = find(triu(true(n), 1)); nE = numel(I);
    c = D(sub2ind([n n], I, J));
    Aeq = sparse([I; J], [1:nE, 1:nE]', 1, n, nE); beq = 2 * ones(n, 1);
    A = sparse(0, nE); b = zeros(0, 1); lb = zeros(nE, 1); ub = ones(nE, 1);
    o = optimoptions('intlinprog', 'Display', 'off', 'RelativeGapTolerance', 0, 'AbsoluteGapTolerance', 0.99);
    for it = 1:500
        [x, fval] = intlinprog(c, 1:nE, A, b, Aeq, beq, lb, ub, o);
        sel = x > 0.5; comp = conncomp(graph(I(sel), J(sel), [], n)); k = max(comp);
        if k == 1, break, end
        for q = 1:k
            inS = comp == q; A(end + 1, :) = (inS(I) & inS(J)).'; b(end + 1, 1) = nnz(inS) - 1; %#ok<AGROW>
        end
    end
    assert(k == 1, 'No single tour after 500 cut rounds.');
    opt = round(fval);
end
