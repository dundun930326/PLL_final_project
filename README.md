# PLL Final Project

This project references Zhao et al.'s 20-GHz low-jitter PLL paper and implements a MATLAB phase-domain noise simulation flow for a PLL. The scripts project reference, buffer, DSPD/Gm, VCO, divider, prescaler, and control-voltage noise sources to output phase noise, then summarize RMS jitter and generate report-ready plots.

## Contents

- `run_pll_noise_calc.m`: minimal reproducible PLL phase-noise and jitter calculation.
- `run_combined_output_noise_plot.m`: final output phase-noise contribution plot flow.
- `run_divider_retimer_output_comparison.m`: divider retimer comparison flow.
- `run_rbuf_frequency_comparison.m`: reference-buffer frequency comparison flow.
- `run_vco_free_running_noise_plot.m`: VCO free-running phase-noise plot flow.
- `run_plot_subblock_noise_and_tf.m`: sub-block noise and transfer-function plots.
- `run_loop_filter_*.m` and `run_find_10MHz_3db_loop_design*.m`: loop-bandwidth and phase-margin design checks.
- `src/`: MATLAB helper functions for phase-noise conversion, transfer functions, CSV parsing, plotting, and jitter integration.
- `data/`: input phase-noise traces used by the simulation scripts.
- `results/`: generated numerical results, summaries, and plots.
- `latex_report/`: final report source, report figures, and compiled PDF.
- `tests/`: MATLAB unit tests for helper functions and core flows.

## Reproduce

Run the main reproducible calculator from MATLAB:

```matlab
run_pll_noise_calc
```

Expected main outputs:

- `results/pll_noise_summary.txt`
- `results/pll_noise_result.csv`
- `results/pll_output_phase_noise.png`

The final report PDF is available at:

- `latex_report/build/main.pdf`

## Notes

The model is a continuous-time phase-domain PLL noise model. It is intended for phase-noise and jitter analysis, not a Simulink transient model.
