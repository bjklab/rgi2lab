# Paths to the example data installed with rgi2lab

rgi2lab ships the `rgi bwt` results of 18 SRA runs from BioProject
[PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220) (skin,
stool and perirectal swabs from 7 subjects, five of them sampled 2 to 6
times), made with `sra2lab::rgi_runs()` (KMA aligner, CARD 4.0.2): for
each run, its `gene_mapping_data.txt` and `overall_mapping_stats.txt`.
It also ships the run table for all 67 runs of the BioProject, as made
by `sra2lab::get_bioproject_runs()`. They are the same runs as the
example data of the sylph2lab and funprofiler2lab packages.

## Usage

``` r
rgi_example(which = c("results", "runs"))
```

## Arguments

- which:

  `"results"` for the directory of `rgi bwt` results, or `"runs"` for
  the run table (CSV).

## Value

A file path.

## Examples

``` r
rgi_example("results")
#> [1] "/home/runner/work/_temp/Library/rgi2lab/extdata/rgi"
list.files(rgi_example("results"))
#>  [1] "SRR41520862_kma.gene_mapping_data.txt"    
#>  [2] "SRR41520862_kma.overall_mapping_stats.txt"
#>  [3] "SRR41520863_kma.gene_mapping_data.txt"    
#>  [4] "SRR41520863_kma.overall_mapping_stats.txt"
#>  [5] "SRR41520865_kma.gene_mapping_data.txt"    
#>  [6] "SRR41520865_kma.overall_mapping_stats.txt"
#>  [7] "SRR41520867_kma.gene_mapping_data.txt"    
#>  [8] "SRR41520867_kma.overall_mapping_stats.txt"
#>  [9] "SRR41520868_kma.gene_mapping_data.txt"    
#> [10] "SRR41520868_kma.overall_mapping_stats.txt"
#> [11] "SRR41520869_kma.gene_mapping_data.txt"    
#> [12] "SRR41520869_kma.overall_mapping_stats.txt"
#> [13] "SRR41520870_kma.gene_mapping_data.txt"    
#> [14] "SRR41520870_kma.overall_mapping_stats.txt"
#> [15] "SRR41520873_kma.gene_mapping_data.txt"    
#> [16] "SRR41520873_kma.overall_mapping_stats.txt"
#> [17] "SRR41520874_kma.gene_mapping_data.txt"    
#> [18] "SRR41520874_kma.overall_mapping_stats.txt"
#> [19] "SRR41520876_kma.gene_mapping_data.txt"    
#> [20] "SRR41520876_kma.overall_mapping_stats.txt"
#> [21] "SRR41520878_kma.gene_mapping_data.txt"    
#> [22] "SRR41520878_kma.overall_mapping_stats.txt"
#> [23] "SRR41520879_kma.gene_mapping_data.txt"    
#> [24] "SRR41520879_kma.overall_mapping_stats.txt"
#> [25] "SRR41520882_kma.gene_mapping_data.txt"    
#> [26] "SRR41520882_kma.overall_mapping_stats.txt"
#> [27] "SRR41520884_kma.gene_mapping_data.txt"    
#> [28] "SRR41520884_kma.overall_mapping_stats.txt"
#> [29] "SRR41520894_kma.gene_mapping_data.txt"    
#> [30] "SRR41520894_kma.overall_mapping_stats.txt"
#> [31] "SRR41520897_kma.gene_mapping_data.txt"    
#> [32] "SRR41520897_kma.overall_mapping_stats.txt"
#> [33] "SRR41520902_kma.gene_mapping_data.txt"    
#> [34] "SRR41520902_kma.overall_mapping_stats.txt"
#> [35] "SRR41520919_kma.gene_mapping_data.txt"    
#> [36] "SRR41520919_kma.overall_mapping_stats.txt"
rgi_example("runs")
#> [1] "/home/runner/work/_temp/Library/rgi2lab/extdata/PRJNA1556220_runs.csv"
```
