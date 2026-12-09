# q2-annotate
![CI](https://github.com/bokulich-lab/q2-annotate/actions/workflows/ci.yaml/badge.svg)
[![codecov](https://codecov.io/gh/bokulich-lab/q2-annotate/graph/badge.svg?token=PSCAYJUP01)](https://codecov.io/gh/bokulich-lab/q2-annotate)
[![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)

QIIME 2 plugin for functional annotation and taxonomic classification of shotgun metagenomes.

## Installation
_q2-annotate_ is available as part of the QIIME 2 moshpit distribution. For installation and usage instructions please consult the official [QIIME 2 documentation](https://docs.qiime2.org).

## Functionality
This QIIME 2 plugin contains actions used to annotate and classify (meta)genomes:

| Action                    | Description                                                                            | Underlying tool       |
|---------------------------|----------------------------------------------------------------------------------------|-----------------------|
| build-custom-diamond-db   | Create a DIAMOND reference database from a FASTA input file.                           | [Diamond](https://github.com/bbuchfink/diamond) |
| build-eggnog-diamond-db   | Create a DIAMOND reference database for the specified taxon.                           | [Diamond](https://github.com/bbuchfink/diamond) |
| build-kraken-db           | Fetch an existing or build a custom Kraken 2 database.                                 | [Kraken 2](https://ccb.jhu.edu/software/kraken2/)      |
| classify-kaiju            | Classify reads using Kaiju.                                                            | [Kaiju](https://bioinformatics-centre.github.io/kaiju/) |
| classify-kraken2          | Classify reads/MAGs using Kraken 2.                                                    | [Kraken 2](https://ccb.jhu.edu/software/kraken2/)      |
| construct-pangenome-index | Construct the human pangenome Bowtie 2 index.                                          | [Bowtie 2](https://bowtie-bio.sourceforge.net/bowtie2/index.shtml) |
| estimate-bracken          | Perform read abundance re-estimation using Bracken.                                    | [Kraken 2](https://ccb.jhu.edu/software/bracken/) |
| estimate-tfa              | Estimate sample-resolved TFA, its gene taxonomy mapping, and an interactive explorer. | - |
| extract-annotations       | Extract annotation frequencies from all annotations.                                   | - |
| fetch-diamond-db          | Fetch the complete Diamond database necessary to run the eggnog-diamond-search action. | [EggNOG mapper](https://github.com/eggnogdb/eggnog-mapper) |
| fetch-eggnog-db           | Fetch the databases necessary to run the eggnog-annotate action.                       | [EggNOG mapper](https://github.com/eggnogdb/eggnog-mapper) |
| fetch-eggnog-hmmer-db     | Fetch the taxon specific database necessary to run the eggnog-hmmer-search action.     | [EggNOG mapper](https://github.com/eggnogdb/eggnog-mapper) |
| fetch-eggnog-proteins     | Fetch the databases necessary to run the build-eggnog-diamond-db action.               | [EggNOG mapper](https://github.com/eggnogdb/eggnog-mapper) |
| fetch-kaiju-db            | Fetch Kaiju database.                                                                  | [Kaiju](https://bioinformatics-centre.github.io/kaiju/) |
| fetch-ncbi-taxonomy       | Fetch NCBI reference taxonomy.                                                         | [EggNOG mapper](https://github.com/eggnogdb/eggnog-mapper) |
| filter-kraken2-reads      | Filter Kraken 2-classified reads by taxonomy (for example, retain only bacterial reads). | - |
| filter-kraken2-results    | Filter Kraken 2 reports and outputs by metadata and/or abundance                       | - |
| filter-reads-pangenome    | Remove contaminating human reads.                                                      | [Bowtie 2](https://bowtie-bio.sourceforge.net/bowtie2/index.shtml) |
| inspect-kraken2-db        | Inspect a Kraken 2 database.                                                           | - |
| kraken2-to-features       | Select downstream features from Kraken 2.                                              | - |
| kraken2-to-mag-features   | Select downstream MAG features from Kraken 2.                                          | - |
| map-eggnog                | Annotate orthologs against eggNOG database.                                            | [EggNOG mapper](https://github.com/eggnogdb/eggnog-mapper) |
| multiply-tables           | Multiply two feature tables.                                                           | - |
| predict-genes-prodigal    | Predict gene sequences from MAGs using Prodigal.                                       | [Prodigal](https://github.com/hyattpd/Prodigal) |
| search-orthologs-diamond  | Run eggNOG search using Diamond aligner.                                               | [EggNOG mapper](https://github.com/eggnogdb/eggnog-mapper) |
| search-orthologs-hmmer    | Run eggNOG search using HMMER aligner.                                                 | [EggNOG mapper](https://github.com/eggnogdb/eggnog-mapper) |
| tfa-by-function           | Extract sparse taxon-by-sample tables for selected functions.                          | - |
| tfa-by-taxon              | Extract sparse function-by-sample tables for selected taxa.                            | - |
| tfa-collapse-samples      | Collapse TFA samples into a sparse taxon-by-function table.                            | - |

## Taxonomic functional attribution (TFA)

`estimate-tfa` links functional annotations to taxa in each sample. It returns
three outputs:

- `tfa`: a sparse `FeatureTable[Frequency % Properties("tfa")]` with one row
  per taxon and functional feature pair, and the original sample IDs as columns.
- `gene_taxonomy`: a `FeatureData[Taxonomy % Properties("tfa")]` that links
  each row to its `Taxon`, `Taxon ID`, and `Gene ID`.
- `visualization`: an interactive explorer. Optional sample metadata can be
  supplied to group samples in it.

Row IDs join the two parts, as in `T1|bla_TEM`. Both parts are URL-escaped to
preserve spaces, separator characters, and literal percent signs.

The value for taxon *t*, function *f*, and sample *s* is the sum, over contigs
assigned to *t*, of the contig's abundance in *s* multiplied by its count of
*f*. Only pairs with nonzero loads in at least one sample are stored as rows;
zero sample values remain sparse.

### Follow-up actions

Three methods take the `tfa` output (as `feature_load`) together with
`gene_taxonomy`. They can be run at any time after `estimate-tfa`.

- `tfa-by-taxon` takes a list of taxon IDs and returns a collection with one
  function-by-sample table per selected taxon.
- `tfa-by-function` takes a list of functional feature IDs and returns a
  collection with one taxon-by-sample table per selected function.
- `tfa-collapse-samples` returns one taxon-by-function table. The
  `aggregation` parameter accepts `sum` (the default), `mean`, or `median`.
  All samples count toward the mean and median, including those with zero
  load. Functions without a pair in `tfa` do not appear as columns.

Every output is a sparse `FeatureTable[Frequency]` that keeps the
abundance-weighted loads. `tfa-by-taxon` and `tfa-by-function` create tables
only for the requested IDs and report unknown IDs as errors.

Collection keys use the original ID when it is a safe filename. Other IDs use
URL-safe base64 with an `id_` prefix; very long IDs use a `hash_` prefix. The
original IDs remain in the table axes and in `gene_taxonomy`.

The figure follows the small example from the action tests through each
action. Shaded headers show which identifiers belong to each axis.

![Example input tables, TFA output, and selected tables with rows, columns, and values](tfa-data-flow.svg)
