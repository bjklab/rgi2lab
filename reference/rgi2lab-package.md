# rgi2lab: aggregate and visualize RGI antimicrobial resistance gene results

rgi2lab picks up where the RGI functions of
[sra2lab](https://github.com/bjklab/sra2lab) (`rgi_runs()`,
`rgi_local()`) leave off. Its four core functions are:

- [`rgi_aggregate()`](https://bjklab.github.io/rgi2lab/reference/rgi_aggregate.md):

  read and combine the per-sample `gene_mapping_data.txt` files of
  `rgi bwt`, filter them by gene coverage, normalise read counts to
  RPKM, and join sample metadata (such as the run table from
  `sra2lab::get_bioproject_runs()`).

- [`rgi_timeline()`](https://bjklab.github.io/rgi2lab/reference/rgi_timeline.md):

  plot the cohort's sampling timeline: one row per subject, one point
  per sample.

- [`rgi_heatmap()`](https://bjklab.github.io/rgi2lab/reference/rgi_heatmap.md):

  plot a samples x resistance genes heatmap, of genes or of CARD's AMR
  gene families, drug classes or resistance mechanisms.

- [`rgi_feature_plot()`](https://bjklab.github.io/rgi2lab/reference/rgi_feature_plot.md):

  plot the abundance of one gene, gene family or drug class across
  samples, subjects and groups, optionally CLR-transformed. The values
  behind it come from
  [`rgi_feature_abundance()`](https://bjklab.github.io/rgi2lab/reference/rgi_feature_abundance.md).

## Details

[`rgi_mapping_stats()`](https://bjklab.github.io/rgi2lab/reference/rgi_mapping_stats.md)
reads each sample's mapping statistics (reads sequenced and mapped to
CARD).

Example `rgi bwt` results from 18 SRA runs of BioProject PRJNA1556220
and the BioProject's run table are installed with the package; see
[`rgi_example()`](https://bjklab.github.io/rgi2lab/reference/rgi_example.md).

## See also

Useful links:

- <https://bjklab.github.io/rgi2lab/>

- <https://github.com/bjklab/rgi2lab>

- Report bugs at <https://github.com/bjklab/rgi2lab/issues>

## Author

**Maintainer**: Brendan J. Kelly <brendank@upenn.edu>

Authors:

- Brendan J. Kelly <brendank@upenn.edu>
