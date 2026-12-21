# Additional experiments for asymmetric-Huber coherence

[Download AHC_Revision_Experiments.zip](https://github.com/tianbochen1/AHC/raw/refs/heads/main/experiments/AHC_Revision_Experiments.zip)

SHA-256 `57855c31a76a8c0fe3b4a55bfff8411774fb733968d0043608ef05a8ed240d54`

This archive accompanies *Asymmetric-Huber Cross-Periodogram and Coherence for Multivariate Time Series Clustering* by Tianbo Chen, Ruidi Zhang, Xinyuan Song and Hanbing Zhu.

| Directory | Analysis | Manuscript |
| --- | --- | --- |
| `appendix_B` | Mean coherence on a common frequency grid, the 49-level surface, Monte Carlo uncertainty and pointwise inference | Section 5.1, Figures 2, 3, B.1 and B.2, Table B.1 |
| `appendix_C` | Adjusted Rand indices for clustering under shared and independent states, by level grid and clipping threshold | Section 5.2.3 and Tables C.1 and C.2 |
| `appendix_D` | Matched contamination experiments, errors by level and re-estimation of scale | Section 5.3, Figures 6 and 7, Tables 2, D.1 and D.2 |
| `sector_profiles` | Dependence between stock returns and changes in log volume by sector | Section 6.2 and Figure 9 |

The archive covers the additional analyses and the recalculated contamination study. The original clustering tasks in Table 1 and the firm partitions in Tables 3 and 4 are outside its scope.

## Check the supplied results

Use Python 3.12 and run these commands from the extracted directory. The checker verifies the file hashes in `reference.sha256`, then checks the saved curves, calibration results, adjusted Rand indices, paired contrasts, contamination summaries and sector statistics. It reads only the supplied reference files. After installation this step needs no compiler, R or network access. To check new computations against the tables, use the commands in the individual directories.

```sh
python -m pip install -r requirements.txt
python check_results.py
```

## Reproduce the analyses

Each directory has a README with commands for that analysis. Run the commands from the directory indicated there. A C++17 compiler such as g++ is required to fit the regressions. The Python interface compiles the numerical routines when first used. Base R is used to draw Figures 2, B.1, B.2 and 9. Ghostscript is optional for font embedding. Keep the extracted directory structure intact. New numerical output goes to a separate `replication/` directory for each analysis. The checks compare this output with the supplied files without changing them.

For the sector analysis, obtain [S&P 500 stock data by Cam Nugent](https://www.kaggle.com/datasets/camnugent/sandp500) and pass the downloaded ZIP or the file `all_stocks_5yr.csv` to the program. The archive contains the ticker list, fixed retrospective sector labels and summary curves. The figure can be drawn from these summaries without downloading the daily observations.

## Numerical checks

We tested the regression routines on x86-64 Linux with Python 3.12.16, g++ 14.2.0 and the package versions in `requirements.txt`. To compare two builds and check selected fits against a separate linear program, run the following command from the package root.

```sh
python check_numerics.py
```

At a quarter cycle per observation, the trigonometric regression has only four distinct design rows. Several coefficient vectors can give the same minimum quantile loss. A change in floating-point summation order can then affect which fit the solver returns. For QC in Appendices C and D, the solver fixes the order of the partial sums and uses explicit fused multiply-add operations in the pivot calculations. The file `qc_grid.csv` gives only the double-precision design values cos(2πk/n) and sin(2πk/n) for k from 0 to n−1 at n = 200 and 1000. The loader verifies them against these formulas.

The default build uses `-march=native`. Set the environment variable `AHC_BUILD=portable` before running the simulation commands to omit that flag. Each build has its own compiled library. The numerical check compares coefficients at selected frequencies in a common-state record and a contaminated record. It also compares each fitted loss with the optimum of the dual linear program. Agreement in these tests does not imply uniqueness of the fit or identical coefficients on every system.

For squared coherence, a zero marginal spectral estimate gives zero for that pair, level and frequency, as in Section 5.2.1. Negative marginal estimates and nonfinite spectral values raise an error.
