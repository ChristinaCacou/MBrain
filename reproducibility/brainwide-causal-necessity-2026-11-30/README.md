# Brain-wide representations and the limits of predicting causal necessity

Public source-code snapshot for the 30 November 2026 summary-level analysis. This folder contains the four analysis and figure-generation scripts from the review archive and pinned dependencies. It is not a deposit of the manuscript, raw neural recordings or historical perturbation outcome dictionaries.

## Reproduce

Use Python 3.13.5 (tested on x86-64 Linux). In this folder:

    python -m pip install -r requirements.txt
    python fetch_source.py
    python reproduce_ibl.py region_info.csv
    python sensitivity.py
    python within_division.py
    python make_figures.py

The upstream IBL table is fetched from commit 118fc36cb3602934466ad2c6087c2b3b441f9f1f; its Git blob SHA is cfe0bde94843a03bccf4e3a4bc31903fa62c75a1. The download script rejects bytes that do not match that blob. Source: https://github.com/int-brain-lab/paper-brain-wide-map/blob/118fc36cb3602934466ad2c6087c2b3b441f9f1f/brainwidemap/meta/region_info.csv . Please cite International Brain Laboratory (2025), *A brain-wide map of neural activity during complex behaviour* (PMID 40903598), and respect upstream terms. The optional bundled-extract path in reproduce_ibl.py is retained for compatibility with the review archive; the public deposit instead uses the pinned upstream table.

Expected checks: 201 regions; significant decoding counts 40, 172, 198, 163; PC1/PC2 variance approximately 59.9%/21.3%; equal-division weighted PCA approximately 64.9%/20.0%. Outputs include CSV and JSON tables, exact four-label permutation sensitivity, within-division decomposition, rank-based PCA and seven PNG figures. The qualitative four-label comparison is exploratory, not independent animal-level validation. The unreconstructed historical 13-observation and 12-region comparisons are excluded from the reproducible primary analysis. No raw neural preprocessing, raw perturbation rerun, or new biological replication is claimed.

Public source access is not a DOI deposit. No new license is granted here for third-party material; reuse permissions for the authors' code should be confirmed by the rights holders.
