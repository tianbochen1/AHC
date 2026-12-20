# Additional experiments for asymmetric-Huber coherence

[Download AHC_Revision_Experiments.zip](https://github.com/tianbochen1/AHC/raw/refs/heads/main/experiments/AHC_Revision_Experiments.zip)

SHA-256 `55cbfae6858087e7d52c458a67fd5260b6ad176a7cfc34438323bfb288a4724f`

This archive accompanies *Asymmetric-Huber Cross-Periodogram and Coherence for Multivariate Time Series Clustering* by Tianbo Chen, Ruidi Zhang, Xinyuan Song and Hanbing Zhu.

| Directory | Analysis | Manuscript |
| --- | --- | --- |
| `appendix_B` | Mean coherence on a common frequency grid, the 49-level surface, Monte Carlo uncertainty and pointwise inference | Section 5.1, Figures 2, 3, B.1 and B.2, Table B.1 |
| `appendix_C` | Clustering with a shared or independent latent state, sensitivity to the level grid and clipping threshold | Section 5.2.3 and Tables C.1 and C.2 |
| `appendix_D` | Matched contamination experiments, errors by level and re-estimation of scale | Section 5.3, Figures 6 and 7, Tables 2, D.1 and D.2 |
| `sector_profiles` | Dependence between stock returns and changes in log volume by sector | Section 6.2 and Figure 9 |

The archive covers the additional analyses and the recalculated contamination study. The original clustering tasks in Table 1 and the firm partitions in Tables 3 and 4 are outside its scope.

## Check the supplied results

Use Python 3.12 and run these commands from the extracted directory. The checker verifies the saved curves, calibration results, adjusted Rand indices, paired contrasts, contamination summaries and sector statistics. It uses the supplied numerical files and does not require a compiler, R or an internet connection once the dependencies are installed.

```sh
python -m pip install -r requirements.txt
python check_results.py
```

## Reproduce the analyses

Each directory has a README with commands for that analysis. Run the commands from the directory indicated there. A C++17 compiler such as g++ is required to fit the regressions. The Python interface compiles the numerical routines when first used. Base R is used to draw Figures 2, B.1, B.2 and 9. Ghostscript is optional for font embedding. Run the simulations in a working copy if you wish to keep the supplied results unchanged.

For the sector analysis, obtain [S&P 500 stock data by Cam Nugent](https://www.kaggle.com/datasets/camnugent/sandp500) and pass the downloaded ZIP or the file `all_stocks_5yr.csv` to the program. The archive contains the ticker list, sector labels and summary curves. The figure can be drawn from these summaries without downloading the daily observations.
