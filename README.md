# Idle Space: Reproducibility Package

![Patent pending and copyright notice for the Idle Space framework](https://anonymous.4open.science/api/repo/R8F2C7A4D6B91/file/assets/patent-notice.jpg)

This MATLAB package reproduces Fig. 4 and the numerical results reported in
**"Idle Space: Symbiotic Throughput in AoI-Optimal Status Update Systems."**
Run `reproduce_idle_space.m` to regenerate the figure and data files.

## Run

From MATLAB in this directory:

```matlab
run('reproduce_idle_space.m')
```

From a terminal:

```bash
matlab -batch "run('reproduce_idle_space.m')"
```

The full run uses random seed `20260723`, 20 independent replications, and
100,000 renewal cycles at each checkpoint. For a quick check:

```matlab
setenv('IDLESPACE_FAST', '1');
run('reproduce_idle_space.m');
```

## Reference Values

| Update service | Minimum AoI | Symbiotic capacity | Zero-wait AoI | Equal-AoI payload rate |
| --- | ---: | ---: | ---: | ---: |
| Exponential | 1.9814 ms | 1.4309 Mbps | 2.0000 ms | 2.5698 Mbps |
| Balanced HE2 | 2.3398 ms | 3.2308 Mbps | 2.5000 ms | 5.7365 Mbps |

Across the simulated checkpoints, the largest relative difference between the
theoretical and simulated AoI is below 0.4%.

## Outputs

- `figures/`: Fig. 4 in FIG, PDF, and PNG formats.
- `data/key_results.csv`: values in the table above.
- `data/frontier_theory.csv`: theoretical frontier data.
- `data/simulation_summary.csv`: simulation means and 95% confidence intervals.
- `data/simulation_replications.csv`: results from individual replications.
- `data/fixed_count_controls.csv`: fixed-count baselines.
- `data/main_results.mat`: MATLAB output.
- `data/validation_report.txt`: run settings and validation checks.

## Requirements

MATLAB R2020b or later; no add-on toolboxes are required. See `LICENSE`.
