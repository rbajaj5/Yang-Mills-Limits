# SU(2) chain summaries

Each of the 12 tab-separated files contains one row per independent chain, with no header. The runs cover 468 chains in total. The filenames give the grid width and reciprocal time step.

Columns 1–3 give the acceptance fraction, the mean normalized trace and the mean squared one-step increment divided by twice the step. The remaining columns give the centered autocovariance at lags from zero through 1.5, inclusive. The two files with suffixes fine and refine sample at 1/128. All others sample at 1/64.

Rows alternate between identity and independent Haar initial links, beginning with identity. Only post-warm-up observations enter the summaries. The data contain chain averages, so individual trajectories cannot be reconstructed from these files.
