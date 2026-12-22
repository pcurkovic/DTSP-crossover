# Crossover operators for the dynamic TSP: code and data

Code and data for the article

> P. Ćurković and T. Stipančić, *Crossover Operators for the Dynamic Traveling Salesman Problem: A Controlled Comparison under Evaluation and Time Budgets* (submitted).

The repository contains:
- the MATLAB code of the genetic algorithm, the five crossover operators and the dynamic environment generator;
- the eleven benchmark instances;
- the reference solutions;
- the per-epoch results of every run reported in the article.

The experiments were run in MATLAB R2024a on an Apple M1 under macOS 15.7. They need the Optimization Toolbox and the Statistics and Machine Learning Toolbox; the Parallel Computing Toolbox is optional.

## Code

| File | Purpose |
| --- | --- |
| `run_berlin52_pilot.m` | Experiment driver for every instance (the name is historical). The GA settings are in the `settings` struct near the top of the file. `run_berlin52_pilot('validate')` runs the built-in checks. |
| `berlin52_ga.m` | The genetic algorithm. |
| `private/` | The crossover operators: `crossover_pmx_fast.m` (PMX), `crossover_ox_fast.m` (OX), `crossover_cx.m` (CX), `crossover_erx_std.m` (ERX) and `crossover_eax.m` (EAX). `crossover_aex_fast.m` (AEX) is not used in the article; it is included because the built-in checks test it. `read_berlin52_matrix.m` reads an instance into a cost matrix. |
| `DTSP_Generator/` | `makeDTSPWeights.m`, the generator of the edge-cost changes, with `read_tsplib_coords.m` and the check `check_dtsp_weights.m`. |
| `validate_berlin52_pilot.m`, `validate_eax.m` | Built-in checks called by the driver. |
| `run_equaltime_shard.m` | Equal-time experiment. |
| `sensitivity_settings.m`, `run_sensitivity_shard.m`, `run_sensitivity_merge.m` | Parameter grid. |
| `analyze_pilot_results.m` | Gaps, ranks and statistical tests of one run folder (reads the run's `tracking.csv`). |
| `solve_tsp_exact.m`, `compute_epoch_optima.m`, `solve_epoch_tours.m`, `certify_epoch_optima.m`, `certify_flagged.m` | Exact optimum, optimal tour and optimality certificate of every environment of the eight core instances. |
| `subtour_lp_bound.m`, `compute_lp_bounds.m` | Held–Karp (subtour LP) lower bounds for the three larger instances. |
| `tier2_analyze.m` | Best-known values and lower-bound reference files of the three larger instances. |
| `generate_netgen_clustered.m` | Generator of the clustered instances netgenC100, netgenC100k5 and netgenC100k2. |

## Instances (`data/`)

| Instances | Source |
| --- | --- |
| berlin52, kroA100, pr124, kroA200, lin318, pcb442 | TSPLIB (Reinelt 1991). |
| Croatia100 | The Croatia-TSPLIB-compliant-Maps dataset (https://doi.org/10.5281/zenodo.17587540). |
| random150 | 150 points sampled uniformly in a square. |
| netgenC100, netgenC100k5, netgenC100k2 | Generated with `generate_netgen_clustered.m` (seed 2026; 10, 5 and 2 clusters). |

`generate_netgen_clustered.m` reimplements the clustered-instance rule of the R package netgen (J. Bossek). The R package gives different coordinates for the same seed.

## Reference solutions

| Path | Contents |
| --- | --- |
| `results/<instance>/optima/` (8 core instances) | `optimum_file.csv`: the optimum of every environment, keyed by `Block`, `Condition` and `Epoch`.<br>`optimal_tours.csv`: an optimal tour of each of the 1,201 distinct environments per instance (9,608 in all).<br>`certificates.csv`: the solver certificate of each environment.<br>`certificates_extra.csv`: a second certificate for the four environments whose first certificate was incomplete. |
| `results/<instance>/bounds/` and `bestknown/` (kroA200, lin318, pcb442) | `bounds_file.csv`: the Held–Karp lower bound of every environment, with LP rounds and time.<br>`lowerbound_reference.csv`: the same bounds in the format of `optimum_file.csv`, used as the gap reference.<br>`bestknown_file.csv`: the best-known value, which is the lowest `FinalBestCost` of the five operators in the main experiment. |

## Results

| Path | Experiment |
| --- | --- |
| `results/<instance>/ops5/run_*/` | Main experiment: 30 blocks × 5 operators × 5 conditions (`static`, `m10`, `m25`, `m50`, `m75`). |
| `results/<instance>/equaltime/<operator>/run_*/` | Equal-time experiment (`static` and `m50`). |
| `results/<instance>/interval20n/run_*/` | Change interval of 20n generations (kroA100, Croatia100, random150). |
| `results/sensitivity/<instance>/<setting>/run_*/` | Parameter grid (blocks 1–10). |

Each run folder contains two files:
- `run_summary.csv`: one row per trial (block, condition and operator), with its three seeds, the number of tour evaluations and the running time in seconds.
- `epoch_summary.csv`: one row per trial and epoch. It gives the cost of the best tour in the population at the start of the epoch (`FirstBestCost`) and at its end (`FinalBestCost`), and its average over the epoch's generations (`MeanBestCost`).

`results/` also contains three files:
- `equaltime_budgets.csv`: the median running time of each operator in the main experiment, and the generation limit derived from it.
- `recovery_times.mat` (six of the core instances) and `recovery_times_clustered.mat` (netgenC100k5 and netgenC100k2). For every dynamic condition, block, operator and changed epoch, they give the first generation whose best tour is within 5% or 10% of the epoch's optimum. `Inf` means the threshold was not reached within the epoch. The values are in the field `R.<instance>.first(block, m, operator, epoch, threshold)`.

### Gaps

Each environment has a reference value r: the optimum, or the lower bound for the three larger instances. The gap of a cost is 100 (cost − r) / r. For each trial:
- **MeanGap** is the mean over epochs 2–11 of the gap of `MeanBestCost`;
- **FinalGap** is the mean over epochs 2–11 of the gap of `FinalBestCost`.

These two scores reproduce the article's values exactly, and every rank and test in the article is computed from them.

## Seeds

Block b uses three seeds:
- 1000 + b for the initial population;
- 2000 + b for the environment changes;
- 3000 + b for the GA.

All operators share the seeds of their block. The results therefore do not depend on the order of the runs or on the number of parallel sessions.

## Reproducing

Run the calls below from the repository root.
- Functions with an `[i K]` argument split the work over K MATLAB sessions; we used K = 3. Run i = 1, …, K, then the `'merge'` call.
- The driver uses three parallel workers by default. Setting `nWorkers` to 0 runs the trials one at a time, without the Parallel Computing Toolbox.

```matlab
run_berlin52_pilot('validate')                          % built-in checks

% Main experiment (each instance)
ops = {'PMX','OX','CX','ERX','EAX'};
run_berlin52_pilot('pilot', struct('instance','kroA100','nBlocks',30, ...
    'operators',{ops},'resultsRoot','results/kroA100/ops5'))

% Exact optima, optimal tours and certificates (core instances)
compute_epoch_optima('kroA100', 30, [i K])              % then compute_epoch_optima('kroA100', 30, 'merge')
solve_epoch_tours('kroA100', 30, [i K])                 % then solve_epoch_tours('kroA100', 30, 'merge')
certify_epoch_optima('kroA100', 30, [i K])              % then certify_epoch_optima('kroA100', 30, 'merge')
certify_flagged({'berlin52','kroA100','Croatia100','netgenC100','netgenC100k5','netgenC100k2','pr124','random150'})

% Lower bounds and best-known values (kroA200, lin318, pcb442; after the main experiment)
compute_lp_bounds('pcb442', 30, [i K])                  % then compute_lp_bounds('pcb442', 30, 'merge')
tier2_analyze('pcb442')

% Equal time (after the main experiment)
run_equaltime_shard('kroA100', [i K])                   % then run_equaltime_shard('kroA100', 'merge')

% Change interval of 20n generations
run_berlin52_pilot('pilot', struct('instance','kroA100','nBlocks',30,'operators',{ops}, ...
    'changeMagnitudes',0.5,'epochFactor',20,'firstEpochFactor',10, ...
    'resultsRoot','results/kroA100/interval20n'))

% Parameter grid (berlin52, kroA100, Croatia100, netgenC100, pr124, random150; 10 blocks)
run_sensitivity_shard('kroA100', [i K])                 % then run_sensitivity_merge('kroA100')
```

Each run also writes two large files:
- `tracking.csv`: the best cost at every generation;
- `pilot_results.mat`: all traces.

Together they take about 16 GB for the runs above, so they are not in the repository, and `.gitignore` keeps them out.

Some main runs were made in two steps, the four classical operators first and then EAX, and merged afterwards. Every trial has fixed seeds, so the single call above gives the same trials.

## Licence

| Part | Licence |
| --- | --- |
| Code (the `.m` files) | MIT License; see `LICENSE`. |
| Data: `results/` and the instances random150, netgenC100, netgenC100k5 and netgenC100k2 | CC BY 4.0; see `LICENSE-DATA`. |
| The six TSPLIB instances | Included for convenience; not covered by these licences. |
| Croatia100 | Comes from its own dataset, which is released under the MIT License. |

## How to cite

If you use this code or data, please cite the article:

> Ćurković, P., Stipančić, T.: Crossover Operators for the Dynamic Traveling Salesman Problem: A Controlled Comparison under Evaluation and Time Budgets. Submitted.

```bibtex
@unpublished{curkovic_stipancic_dtsp_crossover,
  author = {{\'C}urkovi{\'c}, Petar and Stipan{\v{c}}i{\'c}, Tomislav},
  title  = {Crossover Operators for the Dynamic Traveling Salesman Problem: A Controlled Comparison under Evaluation and Time Budgets},
  note   = {Submitted}
}
```

If you use the instances, please also cite their sources:
- for berlin52, kroA100, pr124, kroA200, lin318 and pcb442: G. Reinelt, TSPLIB—A traveling salesman problem library, *ORSA Journal on Computing* 3(4):376–384, 1991;
- for Croatia100: the Croatia-TSPLIB-compliant-Maps dataset, https://doi.org/10.5281/zenodo.17587540.

GitHub's "Cite this repository" button gives the same reference for the article; it reads it from `CITATION.cff`.
