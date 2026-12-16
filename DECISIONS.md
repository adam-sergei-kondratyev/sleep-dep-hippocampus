# Decisions (one line each)

- Library sizes are written to results/library_sizes.csv instead of a fifth figure, to keep figures/ to the four plots discussed in the README.
- Figures are PNG only.
- PCA uses the authors' 22,582-gene tested universe, top 500 by variance of log2(CPM+1), sklearn PCA (gene-wise centering, no scaling).
- No notebooks: the scripts in src/ are the single source of logic, so there is one tested path from data to results.
- README.md is generated from README.template.md with numbers from results/summary.json, so no number in the README is typed by hand.
- Only the four files the analysis reads are downloaded; the authors' gene_annotation.csv is not needed because the edgeR table already carries gene names.
- The Homer1 note in the README is backed by code: compare.py finds the most significant microarray probe and counts the Homer1 probes, and a test checks the README's description of it.
- NaN padj is treated as not significant and rows are never dropped before comparison; summary.json splits NaN padj into independent filtering (pvalue present) and outliers (pvalue missing).
- The significant-gene count differs by a few genes between machines (1,521 in the committed results, 1,519 on another machine with the same pinned versions), because about 200 genes have padj within 0.01 of the cutoff and floating-point results depend on the CPU; summary.json reports that count as n_padj_near_fdr.
- Tests check the significant-gene count within 1,520 +/- 5% and Spearman rho within 0.974 +/- 0.02 for the same reason.
- Large per-gene results CSV is gitignored (derived from unlicensed data); small summaries and figures are committed.
- environment.yml delegates to requirements.txt so versions are pinned in one place.
- CI does not diff README.md or figures, because of the cross-machine drift above; the test tolerances are checked instead.
- Requires Python 3.12+: the pinned versions (e.g. anndata 0.13.4) have no Python 3.11 builds.
- Makefile uses file targets with dependencies, so an unchanged step is never rerun.
- Tests read the pipeline's results/pydeseq2_results.csv when present instead of refitting the model; they fit the model themselves only when that file is absent.
- 95% intervals use the exact normal quantile 1.959963984540054 instead of 1.96 (differences below 1e-5).
- download.py retries a failed download three times and records file sizes and SHA-256 hashes in data/raw/manifest.json; that file is also the Make stamp for the download step.
