# European UK Biobank LD spectra

Source: Zheng et al., Nature Genetics (2024), doi:10.1038/s41588-024-01704-y. GCTB SBayesRC v2.0, UKB EUR imputed panel. https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0/LD/Imputed/ukbEUR_Imputed.zip

The public reference uses 20,000 unrelated European-ancestry individuals, 7,356,518 imputed SNPs (MAF at least 1%) and 591 blocks. The authors merged short blocks to a minimum width of 4 cM. Counts apply to their block-diagonal LD model, which sets all between-block correlations to zero. They do not measure the spectrum of a single sample GRM or establish a population effective size.

## How to reproduce

Use Python 3.10 or later and NumPy. Run from this directory with assertions enabled. The included parts directory supports offline replication. To repeat the partial retrieval from GCTB, first run the optional command below with curl installed.

    python download.py

Run the calculation and independent check:

    python analyze.py
    python verify.py

The range reader fetches the ZIP64 central directory, the ldm.info block map (parts/0), and the beginning of each DEFLATE stream. For block j, parts/j contains only the little-endian header (two 32-bit integers m and q, two 32-bit floats for reported total and threshold) and q descending 32-bit eigenvalues. No eigenvectors or participant genotypes are required. Full ZIP member CRCs cannot be computed for partial reads. Checks include block IDs, SNP counts, file dimensions, eigenvalue order, retained fractions and SHA-256 checksums for the extracted prefixes. The download checks against checksums.csv before replacing a block. The analysis generates checksums.csv on each run.

## How to read the outputs

- summary.csv contains genome-wide counts and sensitivity analyses. blocks.csv gives all 591 blocks. Local counts enforce the threshold separately in each block. Pooled contributions count the block's members in the global leading set.
- For a standardized SNP correlation block R, trace(R) = m. Pool raw eigenvalues in descending order, then take the smallest count whose sum reaches p times 7,356,518. All accumulation is float64. The retained sum is only about 99.5% of the trace and must not serve as the denominator.
- pooled_header_trace repeats the count using the sum of the single-precision total fields instead of the exact unit-diagonal trace. The totals differ slightly. The integer differences measure sensitivity to that convention.
- last_included is the eigenvalue at the pooled cutoff. max_omitted_bound is the largest across blocks of their last retained eigenvalue. A cutoff above this bound excludes every omitted eigenvalue, so incomplete tails cannot change the leading count for the stored spectrum. verify.py checks the pooled counts with an independent merge.
- equal_block_min and equal_block_max instead divide each block's eigenvalues by its own m, giving each block unit trace. The lower count concentrates each missing tail at the largest value it could contain, with the remainder in one value. The upper count ignores all missing eigenvalues while keeping the full denominator. If both counts agree, the result is determined.
- verify.py bounds the participation ratio for this same block-diagonal spectrum. The unobserved sum of squares is bounded above by the missing trace times max_omitted_bound.
