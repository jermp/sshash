Plot generation
---------------

`plot_results.py` reads a results directory produced by
`script/run_experiments.sh` (structure and naming as in
`benchmarks/results-09-12-26`) and generates the paper plots,
in the style of the SSHash v2 paper (grouped bars per collection,
one panel per k):

    python3 plot_results.py ../results-09-12-26

- `queries.pdf`: positive lookups, negative lookups, and streaming
  queries (ns per query), one-at-a-time vs. batched, for k=31 and k=63.
  Lookups are averaged over the runs in `bench.json`; streaming numbers
  come from `streaming-queries.{serial,batched}.json`.
- `speedups.pdf`: the same panels, but relative — the speedup of the
  batched engine over one-at-a-time. With `--compare <results_dir_2>`
  (and optional `--labels <l1> <l2>`), a second results directory is
  shown side by side, e.g. the same benchmark on another machine:

      python3 plot_results.py ../results-09-12-26 \
          --compare ../results-m4-10-12-26 --labels "Intel Xeon" "Apple M4"
- `space-and-build.pdf`: index space in bits/k-mer (parsed from the
  `total: ... [bits/kmer]` lines of `build.log`) and construction peak
  RAM in GB (parsed from the GNU `time -v` blocks of `build.time.log`).
  This figure is generated only when those build logs are present in the
  results directory — i.e., when the run included the index-construction
  stage (`build.py`) on Linux.

Plots are written to `<results_dir>/plots/` by default; override with
`-o <output_dir>`. Requires Python 3 and matplotlib.
