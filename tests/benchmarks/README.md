# Phase 0 baseline

The legacy reference is CellSnake 0.2.0.12 at commit `7adf99d` and scrna-workflow `5d9279c08dd58756bc0cce7edfa134d487a79caa`. Keep each checkout, environment and project separate. The synthetic tests cover correctness and reuse. They are too small for speed claims.

Use `tests/fixtures/two_samples` with `--qc fixed --min-features 2 --max-mito 30`. Each sample has four cell-called barcodes and four genes, ordered MT-A, RPS3, HBA1, GENE. Barcodes recur across captures. S1 retains A and B. S2 retains A, B and D. C has a single feature in each. S1 D has 90% mitochondrial reads. For a future descriptive marker test, linear normalized values [4,0] against [0,0] give delta_pct 0.5 and log2_fc log2(3).

For timing, first confirm identical input selection, cell sets and filter definitions on both systems. Record unsupported comparisons explicitly. On approved compute resources use matched sample subsets (3k, 10k, 50k, 100k). Run at least three replicates per scenario with fixed resources. Measure cold import and QC, an unchanged rerun, one threshold edit and adding a sample. Use separate clean projects for cold replicates. Include hashing and report time. Record scheduler wait separately. Use scheduler accounting for peak memory, job logs for rule counts and disk usage measurements for cache and products. Report median and range. Leave later analytical stages out of QC-only comparisons.

```csv
revision,workflow_revision,environment,input_digest,samples,cells,features,nnz,hardware,storage,threads,scenario,replicate,elapsed_s,queue_s,peak_rss_mb,cache_bytes,result_bytes,import_jobs,metric_jobs,decision_jobs,retained
```
