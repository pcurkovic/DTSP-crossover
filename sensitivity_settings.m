function S = sensitivity_settings()
%SENSITIVITY_SETTINGS  Parameter grid for the pc x pm robustness check.
%   pc in {0.5, 0.7, 0.9} x pm in {0.1, 0.2, 0.4, 0.6, 0.8}, all five
%   operators (PMX, OX, CX, ERX, EAX); an EAX-native setting (pc = 1.0,
%   pm = 0: crossover on every pair, no mutation, the regime of Nagata and
%   Kobayashi's GA) with all five; and a no-crossover control (pc = 0, pm = 0.4). Without
%   crossover all operators are the same GA; the control runs OX and ERX,
%   whose results must then be identical (a built-in sanity check). Conditions: static and m = 0.50. pc 0.7 / pm 0.4 reproduces the
%   main study for the same blocks (same seeds), as a built-in check.
    pcs = [0.5 0.7 0.9];
    pms = [0.1 0.2 0.4 0.6 0.8];
    ops = {'PMX', 'OX', 'CX', 'ERX', 'EAX'};
    S = struct('pc', {}, 'pm', {}, 'ops', {}, 'name', {});
    for pc = pcs
        for pm = pms
            S(end+1) = struct('pc', pc, 'pm', pm, 'ops', {ops}, ...
                'name', sprintf('pc%02d_pm%02d', round(100 * pc), round(100 * pm))); %#ok<AGROW>
        end
    end
    S(end+1) = struct('pc', 1.0, 'pm', 0, 'ops', {ops}, 'name', 'eaxnative_pc100_pm00');
    S(end+1) = struct('pc', 0, 'pm', 0.4, 'ops', {{'OX', 'ERX'}}, 'name', 'control_pc00_pm40');
end
