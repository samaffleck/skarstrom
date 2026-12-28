### Added — full runs to CSS with a lower step-growth threshold
- `bench_css_sweep` (`core/bench/`): runs one deck to cyclic steady state with
  one solver variant and writes the counters, the KPIs of each cycle and the end
  state. `css_sweep_report.py` compares the runs of two variants.
- `docs/numerics.md`, "Step-growth threshold: full runs to CSS": thresholds of
  1.2, 1.35 and 1.5 on all example decks and the paper tests. They take 18-24 %
  fewer steps and about 10 % less time. If the default changes, 1.5 is the value
  to use. No default changes.
