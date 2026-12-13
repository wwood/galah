# Changelog

## [Unreleased]

### Fixed
- `--small-genomes` no longer misses comparisons between short genomes. It passed skani's `--small-genomes`, which also turns on `--faster-small`; that stops skani comparing genomes with < 20 marker k-mers (< ~4 kb) against every other genome, so near-identical short genomes were often left in separate clusters. galah now passes `-c 30 -m 200` without `--faster-small`
- `cluster --cluster-contigs` no longer takes quadratic time checking for duplicate contig names, which made it unusable with large numbers of contigs

## [0.8.0] - 2026-12-02

### Removed
- `--quality-method` from `analyse` and `process`, since CheckM2 was its only option. (Library API) `DEFAULT_QUALITY_METHOD` and `QUALITY_METHODS` constants and the `quality_method_argument` field of `GalahAnalyserCommandDefinition` are removed

### Changed
- Barrnap and tRNAscan-SE now fall back to galah's bundled pixi manifest when not found on `PATH`, as CheckM2, isiteuk and EukCC already do. The `galah-installation` cargo test no longer installs them explicitly. skani and FastANI must still be on `PATH`
- High quality for eukaryotes now requires all four eukaryotic rRNAs (18S, 28S, 5.8S and 5S) to be present, rather than any one of them. Eukaryotic genomes previously called High quality on a single rRNA hit may now be called Medium

### Fixed
- Truncated rRNA hits from Barrnap are no longer counted when assessing MIMAG quality, since High quality requires complete rRNA genes. Barrnap >= 1.0 no longer labels partial hits (its `--lencutoff` is ignored), so a hit now counts only if it spans at least 80% of its Rfam model length (read from the `Dbxref=Rfam:` attribute); hits labelled `(partial)` by older Barrnap are also skipped. Genomes with only fragmentary rRNA genes may now be called Medium rather than High quality. This also applies to pre-computed `--barrnap-gff-list` files; GFF records without a `Dbxref` are not length-filtered

### Added
- `--quality-formula Parks2020_reduced_hqpreferred` (`process` only), which ranks genomes by MIMAG tier (High, then Medium, then Low) before `Parks2020_reduced`, so e.g. a Medium quality genome is never chosen as representative over a High quality one. It is not offered by `cluster` (or tools embedding galah's clustering arguments, e.g. CoverM), and is rejected by `process` with reference genomes, since it needs MIMAG quality from the analyse step
- `process` now warns when a cluster's representative has a lower MIMAG tier than another genome in the cluster (e.g. a Medium quality representative of a cluster containing a High quality genome), and records this in the MIMAG summary `notes` column for both the representative and the higher quality genome(s)
- (Library API) `InjectedQualityReport::GenomeInfoWithMimag` variant, carrying each genome's MIMAG quality tier, and `QUALITY_FORMULAS` constant listing the formulas accepted by the shared clustering arguments

## [0.7.0] - 2026-11-19

### Added
- `GalahClustererCommandDefinition::galah()`, `::with_prefix(prefix)` and `Default`, for embedding galah's arguments in another tool's CLI (e.g. `--dereplication-ani` in CoverM)
- `add_dereplication_clustering_clap_args` and `add_dereplication_output_clap_args`, building the clap arguments (including requires/conflicts rules) from a definition, so embedding tools no longer need to copy them. `cluster` and `process` now use the former

### Changed
- (Library API) `add_dereplication_filtering_parameters_to_section` now takes a `&GalahClustererCommandDefinition`
- Help text and the `--cluster-contigs` error message now refer to other arguments by their names in the supplied definition rather than galah's own, so they are correct when arguments are prefixed. Output for `galah` itself is unchanged

## [0.6.4] - 2026-11-10

### Added
- `--both-min-aligned-fraction` flag (`cluster` and `process`) requiring `--min-aligned-fraction` to be met by both genomes (skani `--both-min-af`) rather than either, e.g. to avoid clustering a small plasmid with a larger one that contains it

### Changed
- Clarified `--min-aligned-fraction` help/docs to state it accepts either a percentage (1-100) or a fraction (0-1) ([#13](https://github.com/wwood/galah/issues/13))
- Clarified `--output-cluster-definition` help/docs to state that genomes which do not cluster with any other genome are listed as their own representative ([#17](https://github.com/wwood/galah/issues/17))

## [0.6.3] - 2026-11-02

### Fixed
- `process` no longer runs CheckM2 when `--genome-info` is provided. Previously `--genome-info` was only honoured during clustering (representative selection); the analyse stage (used for the MIMAG quality summary) ignored it and ran CheckM2 regardless, which could fail if no CheckM2 database was configured ([#89](https://github.com/wwood/galah/issues/89))
- EukCC 2.1.2 exiting non-zero with "No marker gene set could be found with these settings" (distinct from the already-handled "No placement marker genes found" case) no longer crashes `analyse`/`process`; the genome is now treated as completeness/contamination (0.0, 0.0) like the existing no-marker-genes case ([#90](https://github.com/wwood/galah/issues/90))
- `--small-genomes` no longer panics when combined with `--low-memory` or `--reference-genomes`/`--reference-genomes-list`. skani's sketch/search pipeline used in those modes has no `--small-genomes` flag, but applying its underlying `-c`/`-m` sketch parameters when sketching reproduces equivalent results

## [0.6.2] - 2026-10-23

### Changed
- Updated isiteuk dependency to v0.0.3
- Sped up `cluster`/`process` with `--reference-genomes`/`--reference-genomes-list` against large reference sets: skani's output is now matched back to genome indices via hash-map lookups instead of linear scans, and the precluster distance cache is borrowed rather than cloned when preclustering and clustering with the same method (e.g. skani+skani)
- Further sped up clustering against large reference sets by removing three steps that scaled quadratically with the number of reference genomes: filtering reference genomes against those passing quality thresholds, separating reference from non-reference genomes before skani search, and single-linkage preclustering (which now only visits genome pairs with a stored ANI, rather than every possible pair)

## [0.6.1] - 2026-10-13

### Changed
- Updated skani dependency to v0.4.0

## [0.6.0] - 2026-10-09

### Added
- Multi-domain genome quality assessment: `galah analyse` and `galah process` now non-exclusively classify each genome by domain (Bacteria, Archaea, or Eukaryota) before choosing the appropriate quality tool and RNA criteria
- `--domain-choice isiteuk` (default): runs [isiteuk](https://github.com/wwood/isiteuk) to classify genomes by domain; genomes with no confident domain assignment are assessed under all three domains
- EukCC support for eukaryotic genome quality (completeness/contamination); run automatically for genomes classified as Eukaryota
- Eukaryotic rRNA and tRNA criteria: 18S/28S/5.8S/5S rRNA and ≥18 tRNAs required for high-quality eukaryotic MAGs
- `--isiteuk-bacteria-cutoff`, `--isiteuk-archaea-cutoff`, `--isiteuk-eukaryota-cutoff` arguments to tune the minimum isiteuk marker count for domain assignment (defaults: 10, 10, 20)
- `--isiteuk-output` to supply a pre-computed isiteuk TSV and skip running isiteuk
- `--isiteuk-metapackage` / `ISITEUK_METAPACKAGE_PATH` environment variable support
- `--eukcc-db-path` / `EUKCC2_DB` environment variable support
- `--eukcc-quality-report` to supply a pre-computed EukCC TSV and skip running EukCC
- Bundled pixi environments for CheckM2, isiteuk, and EukCC: tools are installed automatically on first use if not found on `PATH`
- `--skip-input-dereplication` (for `cluster`/`process`): when used with `--reference-genomes`/`--reference-genomes-list`, restores the behaviour prior to this release by comparing every input genome directly against the reference set instead of dereplicating input genomes amongst themselves first
- `--skip-sanitise-headers` (for `cluster`/`process`): skip checking/rewriting FASTA headers containing tabs before running skani, passing genome paths straight through unchanged. Mainly intended for benchmarking against tools which do not perform this sanitizing step; if any input genome actually has a tab in a header line, skani's TSV output will be silently corrupted, so this should only be used on genome sets already known not to have tabs in their headers

### Changed
- Domain output column in MIMAG summary now reflects the assigned domain(s); multi-domain genomes show comma-separated values (e.g. `Bacteria,Archaea`)
- Barrnap and tRNAscan-SE are now run in the mode matching each genome's assigned domain
- `--reference-genomes`/`--reference-genomes-list` no longer require input genomes to be pre-dereplicated amongst themselves before being clustered against the reference set: input genomes are now dereplicated amongst themselves first automatically, and only the resulting representative(s) are then matched against the reference genomes (which must still already be dereplicated, since reference-vs-reference comparisons are never made)
- Significantly sped up `cluster`/`process` on large genome sets by parallelizing FASTA header sanitizing (previously ran single-threaded regardless of `--threads`, dominating runtime for tens of thousands of genomes), buffering the sanitized-copy writes, and skipping the sanitizing step entirely for genomes whose headers contain no tab characters (the common case) so they are passed straight to skani without being copied at all

### Fixed
- `.gz` genome inputs built from multiple concatenated gzip streams (e.g. `cat a.fna.gz b.fna.gz > combined.fna.gz`) were silently truncated to just the first stream before being passed to isiteuk, CheckM2, EukCC or tRNAscan-SE, since decompression used `GzDecoder` (single-member) instead of `MultiGzDecoder` (multi-member, per RFC 1952)
- Clustering no longer panics when no genomes pass the quality thresholds, instead warning and generating empty output ([#75](https://github.com/wwood/galah/issues/75), reported by [@erikrikarddaniel](https://github.com/erikrikarddaniel))
- fastANI is no longer required to be installed when clustering with skani, and skani's presence is now verified when it is used

## [0.5.2] - 2026-07-07

### Changed
- Release procedure

## [0.5.1] - 2026-06-26

### Fixed
- Re-release for packaging

## [0.5.0] - 2026-06-26

### Added
- `galah analyse` subcommand for determining MIMAG quality scores
- `galah process` subcommand combining analyse and cluster functions
- `--reference-genomes` argument for clustering against existing reference genomes, reducing ANI comparisons
- `--low-memory` flag substantially decreasing memory requirements during clustering

### Fixed
- Rare contig-clustering bug when transitive property is not satisfied

### Removed
- Dashing preclusterer

### Changed
- Whitespace is now stripped from genome paths and contig names

## [0.4.2] - 2024-09-03

### Changed
- Documentation updates (thanks [@solc42](https://github.com/solc42))

## [0.4.1] - 2024-09-02

### Changed
- Documentation updates (thanks [@solc42](https://github.com/solc42))
- Added DOI to citation

## [0.4.0] - 2024-01-18

### Added
- `--checkm2-quality-file` option for cluster subcommand

### Changed
- Updated to clap v4 command line parser
- skani is now the default genome comparison tool instead of fastANI

## [0.3.1] - 2021-11-26

### Fixed
- Improved symlinking procedure for Windows (thanks [@apcamargo](https://github.com/apcamargo))
- Updated coverm-rs to allow absolute paths in CheckM file (reported by [@rhysnewell](https://github.com/rhysnewell))

## [0.3.0] - 2020-12-11

### Fixed
- Fixed argument parsing for `--precluster-ani` (thanks [@apcamargo](https://github.com/apcamargo))

### Changed
- Added troubleshooting guidance for dashing installation (thanks Rafael Laso Pérez)
- Updated to bird_tool_utils v0.3.0

## [0.2.0] - 2020-08-26

### Added
- `--quality-formula` parameter with `Parks2020_reduced` as default
- `--output-representative-fasta-directory-copy` and `--output-representative-list` output options

### Fixed
- Aligned fraction calculation now computed from fragment counts rather than relying on FastANI's thresholds

### Changed
- Updated FastANI dependency to v1.31
- Renamed `--prethreshold-ani` argument to `--precluster-ani`
- Overall full help text for `cluster` mode

## [0.1.0] - 2020-02-20

### Added
- Initial release
