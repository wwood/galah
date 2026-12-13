extern crate assert_cli;

#[cfg(test)]
mod tests {
    use assert_cli::Assert;
    use std::env;
    use std::fs;
    use std::path::Path;
    use tempfile::tempdir;

    #[test]
    fn test_completeness_4contamination_quality_score() {
        // 73.20120800_S1D.21	p__Euryarchaeota (UID49)	95	228	153	10	218	0	0	0	0	95.21	0.00	0.00
        // 73.20110800_S2M.16	p__Euryarchaeota (UID49)	95	228	153	8	219	1	0	0	0	95.92	0.65	0.00
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--quality-formula",
                "completeness-4contamination",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1D.21.fna",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm-tab-table",
                "tests/data/abisko4/abisko4.csv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20120800_S1D.21.fna	tests/data/abisko4/73.20120800_S1D.21.fna\n\
                tests/data/abisko4/73.20120800_S1D.21.fna	tests/data/abisko4/73.20110800_S2M.16.fna\n")
                .unwrap();
    }

    #[test]
    fn test_parks2020_reduced_quality_score() {
        // 73.20120800_S1D.21	p__Euryarchaeota (UID49)	95	228	153	10	218	0	0	0	0	95.21	0.00	0.00
        // 73.20110800_S2M.16	p__Euryarchaeota (UID49)	95	228	153	8	219	1	0	0	0	95.92	0.65	0.00
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--quality-formula",
                "Parks2020_reduced",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1D.21.fna",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm-tab-table",
                "tests/data/abisko4/abisko4.csv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20110800_S2M.16.fna\n\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20120800_S1D.21.fna\n")
                .unwrap();
    }

    #[test]
    fn test_output_symlink_directory_dir_exists() {
        let td = tempfile::TempDir::new().unwrap();
        let tdp = td.path();
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--quality-formula",
                "Parks2020_reduced",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-representative-fasta-directory",
                tdp.to_str().unwrap(),
            ])
            .succeeds()
            .stdout()
            .is("")
            .unwrap();
        let out = tdp.join("500kb.fna");
        assert!(out.exists());
        assert!(std::fs::symlink_metadata(out)
            .unwrap()
            .file_type()
            .is_symlink());
        assert!(!tdp.join("1mbp.fna").exists());
    }

    #[test]
    fn test_output_symlink_directory_dir_doesnt_exist() {
        let td = tempfile::TempDir::new().unwrap();
        let tdp = td.path();
        let extra = &format!("{}_and", tdp.to_str().unwrap());
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--quality-formula",
                "Parks2020_reduced",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-representative-fasta-directory",
                extra,
            ])
            .succeeds()
            .stdout()
            .is("")
            .unwrap();
        let extra_path = std::path::Path::new(extra);
        let out = extra_path.join("500kb.fna");
        assert!(extra_path.exists());
        assert!(std::fs::symlink_metadata(out)
            .unwrap()
            .file_type()
            .is_symlink());
        assert!(!extra_path.join("1mbp.fna").exists());
    }

    #[test]
    fn test_output_symlink_directory_names_clash() {
        let td = tempfile::TempDir::new().unwrap();
        let tdp = td.path();
        let extra = &format!("{}_and", tdp.to_str().unwrap());
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--quality-formula",
                "Parks2020_reduced",
                "--genome-fasta-files",
                "tests/data/set1_name_clash/500kb.fna",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-representative-fasta-directory",
                extra,
            ])
            .succeeds()
            .stdout()
            .is("")
            .stderr()
            .contains("One or more sequence files have the same file name")
            .unwrap();
        let extra_path = std::path::Path::new(extra);
        let out = extra_path.join("500kb.fna");
        assert!(extra_path.exists());
        assert!(std::fs::symlink_metadata(out)
            .unwrap()
            .file_type()
            .is_symlink());
        assert!(extra_path.join("500kb.fna.1.fna").exists());
        assert!(!extra_path.join("1mbp.fna").exists());
    }

    #[test]
    fn test_output_representative_list() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1_name_clash/500kb.fna",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-representative-list",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("
                    tests/data/set1/500kb.fna\n\
                    tests/data/set1_name_clash/500kb.fna\n")
            .unwrap();
    }

    #[test]
    fn test_output_symlink_directory_names_clash_copy() {
        let td = tempfile::TempDir::new().unwrap();
        let tdp = td.path();
        let extra = &format!("{}_and", tdp.to_str().unwrap());
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--quality-formula",
                "Parks2020_reduced",
                "--genome-fasta-files",
                "tests/data/set1_name_clash/500kb.fna",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-representative-fasta-directory-copy",
                extra,
            ])
            .succeeds()
            .stdout()
            .is("")
            .stderr()
            .contains("One or more sequence files have the same file name")
            .unwrap();
        let extra_path = std::path::Path::new(extra);
        let out = extra_path.join("500kb.fna");
        assert!(extra_path.exists());
        assert!(!std::fs::symlink_metadata(out)
            .unwrap()
            .file_type()
            .is_symlink());
        assert!(extra_path.join("500kb.fna.1.fna").exists());
        assert!(!extra_path.join("1mbp.fna").exists());
    }

    #[test]
    fn test_headers_with_tab_characters() {
        // 73.20120800_S1D.21	p__Euryarchaeota (UID49)	95	228	153	10	218	0	0	0	0	95.21	0.00	0.00
        // 73.20110800_S2M.16	p__Euryarchaeota (UID49)	95	228	153	8	219	1	0	0	0	95.92	0.65	0.00
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko_tabs/73.20120800_S1D.21.fna",
                "tests/data/abisko_tabs/73.20110800_S2M.16.fna",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm-tab-table",
                "tests/data/abisko_tabs/abisko4.csv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko_tabs/73.20110800_S2M.16.fna	tests/data/abisko_tabs/73.20110800_S2M.16.fna\n\
                tests/data/abisko_tabs/73.20110800_S2M.16.fna	tests/data/abisko_tabs/73.20120800_S1D.21.fna\n")
                .unwrap();
    }

    #[test]
    fn test_genome_input_file_with_tab_characters() {
        // 73.20120800_S1D.21	p__Euryarchaeota (UID49)	95	228	153	10	218	0	0	0	0	95.21	0.00	0.00
        // 73.20110800_S2M.16	p__Euryarchaeota (UID49)	95	228	153	8	219	1	0	0	0	95.92	0.65	0.00
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-list",
                "tests/data/abisko4/genome_list_with_tabs.tsv",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm-tab-table",
                "tests/data/abisko_tabs/abisko4.csv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20110800_S2M.16.fna\n\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20120800_S1D.21.fna\n")
                .unwrap();
    }

    #[test]
    fn test_both_min_aligned_fraction() {
        // 500kb.fna is contained within 1mbp.fna, so aligned fraction is ~100% one way
        // but ~50% the other. Without the flag they cluster; with it they do not.
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "--min-aligned-fraction",
                "0.8",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("tests/data/set1/1mbp.fna\ttests/data/set1/1mbp.fna\n\
                 tests/data/set1/1mbp.fna\ttests/data/set1/500kb.fna\n")
            .unwrap();

        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "--min-aligned-fraction",
                "0.8",
                "--both-min-aligned-fraction",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("tests/data/set1/1mbp.fna\ttests/data/set1/1mbp.fna\n\
                 tests/data/set1/500kb.fna\ttests/data/set1/500kb.fna\n")
            .unwrap();
    }

    #[test]
    fn test_both_min_aligned_fraction_requires_skani_clusterer() {
        for (pre, clu) in [("skani", "fastani"), ("finch", "fastani")] {
            Assert::main_binary()
                .with_args(&[
                    "cluster",
                    "--genome-fasta-files",
                    "tests/data/set1/1mbp.fna",
                    "tests/data/set1/500kb.fna",
                    "--precluster-method",
                    pre,
                    "--cluster-method",
                    clu,
                    "--both-min-aligned-fraction",
                    "--output-cluster-definition",
                    "/dev/stdout",
                ])
                .fails()
                .stderr()
                .contains("--both-min-aligned-fraction is only supported when the cluster method is skani")
                .unwrap();
        }
    }

    #[test]
    fn test_both_min_aligned_fraction_finch_precluster_skani_cluster() {
        // finch ignores aligned fraction; skani then applies it at the clustering step
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "--precluster-method",
                "finch",
                "--cluster-method",
                "skani",
                "--min-aligned-fraction",
                "0.8",
                "--both-min-aligned-fraction",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("tests/data/set1/1mbp.fna\ttests/data/set1/1mbp.fna\n\
                 tests/data/set1/500kb.fna\ttests/data/set1/500kb.fna\n")
            .unwrap();
    }

    #[test]
    fn test_min_aligned_fraction() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set2/1mbp.fna",
                "tests/data/set2/1mbp.half_aligned.fna",
                "--min-aligned-fraction",
                "0.2",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-representative-list",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("
                    tests/data/set2/1mbp.fna\n")
            .unwrap();

        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set2/1mbp.fna",
                "tests/data/set2/1mbp.half_aligned.fna",
                "--min-aligned-fraction",
                "0.6",
                "--precluster-method", // only needed temporarily
                "finch",
                "--output-representative-list",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("
                    tests/data/set2/1mbp.fna\n\
                    tests/data/set2/1mbp.half_aligned.fna\n")
            .unwrap();
    }

    #[test]
    fn test_skani_clusterer() {
        // 73.20120800_S1D.21	p__Euryarchaeota (UID49)	95	228	153	10	218	0	0	0	0	95.21	0.00	0.00
        // 73.20110800_S2M.16	p__Euryarchaeota (UID49)	95	228	153	8	219	1	0	0	0	95.92	0.65	0.00
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1D.21.fna",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--cluster-method",
                "skani",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm-tab-table",
                "tests/data/abisko4/abisko4.csv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20110800_S2M.16.fna\n\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20120800_S1D.21.fna\n")
                .unwrap();
    }

    #[test]
    fn test_skani_checkm2() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1D.21.fna",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--cluster-method",
                "skani",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm2-quality-report",
                "tests/data/abisko4/abisko4_quality_report.tsv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20110800_S2M.16.fna\n\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20120800_S1D.21.fna\n")
                .unwrap();
    }

    #[test]
    fn test_no_genomes_pass_quality_thresholds() {
        // https://github.com/wwood/galah/issues/75 - previously panicked with an
        // index out of bounds error rather than returning no clusters.
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1D.21.fna",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--min-completeness",
                "99",
                "--max-contamination",
                "10",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm2-quality-report",
                "tests/data/abisko4/abisko4_quality_report.tsv",
            ])
            .succeeds()
            .stdout()
            .is("")
            .unwrap();
    }

    #[test]
    fn test_fastani_not_required_when_clustering_with_skani() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1D.21.fna",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--output-cluster-definition",
                "/dev/null",
            ])
            .succeeds()
            .stderr()
            .contains("Found skani version")
            .stderr()
            .doesnt_contain("fastANI")
            .unwrap();
    }

    #[test]
    fn test_fastani_required_when_clustering_with_fastani() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1D.21.fna",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "fastani",
                "--output-cluster-definition",
                "/dev/null",
            ])
            .succeeds()
            .stderr()
            .contains("Found fastANI version")
            .unwrap();
    }

    #[test]
    fn test_skani_skani_clusterer() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "99",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm-tab-table",
                "tests/data/abisko4/abisko4.csv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120800_S1X.13.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20110800_S2D.13.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120600_S2D.19.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120700_S3X.12.fna\n")
                .unwrap();
    }

    #[test]
    fn test_skani_skani_clusterer_skip_sanitize_headers() {
        // Same genomes/thresholds as test_skani_skani_clusterer, but with
        // header sanitizing skipped entirely (--skip-sanitise-headers). None
        // of these genomes have tabs in their headers, so the result should
        // be identical.
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "99",
                "--ani",
                "95",
                "--skip-sanitise-headers",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm-tab-table",
                "tests/data/abisko4/abisko4.csv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120800_S1X.13.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20110800_S2D.13.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120600_S2D.19.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120700_S3X.12.fna\n")
                .unwrap();
    }

    #[test]
    fn test_skani_with_low_ani() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "80",
                "--ani",
                "80",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm-tab-table",
                "tests/data/abisko4/abisko4.csv",
            ])
            .fails()
            .stderr()
            .contains(
                "Error: skani produces inaccurate results with ANI less than 85%. Provided: 80",
            )
            .unwrap();
    }

    #[test]
    fn test_github7() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/antonio_mags/BE_RX_R2_MAG52.fna",
                "tests/data/antonio_mags/BE_RX_R3_MAG189.fna",
                "--precluster-method", // only needed temporarily
                "finch",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--min-aligned-fraction",
                "60",
                "--output-representative-list",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("tests/data/antonio_mags/BE_RX_R2_MAG52.fna\n")
            .unwrap();
    }

    #[test]
    fn test_genome_cluster_with_small_genomes() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "--small-genomes",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .contains("tests/data/abisko4/73.20120800_S1X.13.fna")
            .unwrap();
    }

    #[test]
    fn test_small_genomes_clusters_short_near_identical_genomes() {
        // 1,485 bp genomes at 99.6% ANI: missed when skani's --faster-small is used.
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/short_genomes/MG738082.1.fna",
                "tests/data/short_genomes/MG738103.1.fna",
                "--small-genomes",
                "--ani",
                "95",
                "--min-aligned-fraction",
                "85",
                "--precluster-ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("\
                tests/data/short_genomes/MG738082.1.fna\ttests/data/short_genomes/MG738082.1.fna\n\
                tests/data/short_genomes/MG738082.1.fna\ttests/data/short_genomes/MG738103.1.fna\n")
            .unwrap();
    }

    #[test]
    fn test_contig_cluster() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs.fna",
                "--cluster-contigs",
                "--large-contigs",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("\
                73.20110600_S2D.10_contig_13024	73.20110600_S2D.10_contig_13024\n\
                73.20110600_S2D.10_contig_13024	73.20110600_S2D.10_contig_13024_2\n\
                73.20110600_S2D.10_contig_50844	73.20110600_S2D.10_contig_50844\n\
                73.20110600_S2D.10_contig_37820	73.20110600_S2D.10_contig_37820\n")
            .unwrap();
    }

    #[test]
    fn test_contig_cluster_specific() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs_specific.fna",
                "--cluster-contigs",
                "--small-contigs",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("\
                73.20110600_S2D.10_contig_13024	73.20110600_S2D.10_contig_13024\n\
                73.20110600_S2D.10_contig_13024	100ANI_100AF\n\
                73.20110600_S2D.10_contig_13024	100ANI_100refAF_90queryAF\n\
                73.20110600_S2D.10_contig_13024	100ANI_90refAF_90queryAF\n\
                73.20110600_S2D.10_contig_13024	100ANI_80refAF_80queryAF\n\
                73.20110600_S2D.10_contig_13024	96ANI_80refAF_80queryAF\n\
                94ANI_80refAF_80queryAF	94ANI_80refAF_80queryAF\n\
                73.20110600_S2D.10_contig_50844	73.20110600_S2D.10_contig_50844\n\
                73.20110600_S2D.10_contig_37820	73.20110600_S2D.10_contig_37820\n")
            .unwrap();
    }

    #[test]
    fn test_contig_cluster_without_size_flag_should_error() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs.fna",
                "--cluster-contigs",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .fails()
            .stderr()
            .contains("Error: When --cluster-contigs is used, either --small-contigs or --large-contigs must be specified.")
            .unwrap();
    }

    #[test]
    fn test_contig_cluster_with_both_flags_should_error() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs.fna",
                "--cluster-contigs",
                "--small-contigs",
                "--large-contigs",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .fails()
            .stderr()
            .contains("error: the argument '--small-contigs' cannot be used with '--large-contigs'")
            .unwrap();
    }

    #[test]
    fn test_contig_cluster_multiple_files() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs.fna",
                "tests/data/contigs/contigs_extra.fna",
                "--cluster-contigs",
                "--small-contigs",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("\
                73.20110600_S2D.10_contig_13024	73.20110600_S2D.10_contig_13024\n\
                73.20110600_S2D.10_contig_13024	73.20110600_S2D.10_contig_13024_2\n\
                73.20110600_S2D.10_contig_13024	73.20110600_S2D.10_contig_13024_3\n\
                73.20110600_S2D.10_contig_50844	73.20110600_S2D.10_contig_50844\n\
                73.20110600_S2D.10_contig_37820	73.20110600_S2D.10_contig_37820\n")
            .unwrap();
    }

    #[test]
    fn test_contig_cluster_duplicate_contig_names_should_error() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs.fna",
                "tests/data/contigs/contigs.fna",
                "--cluster-contigs",
                "--small-contigs",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .fails()
            .stderr()
            .contains("Duplicate contig name found in file 'tests/data/contigs/contigs.fna'")
            .unwrap();
    }

    #[test]
    fn test_contig_cluster_rep_bug_large() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs_rep_bug.fna",
                "--cluster-contigs",
                "--large-contigs",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("\
                k141_313035 flag=1 multi=13.9893 len=27966	k141_313035 flag=1 multi=13.9893 len=27966\n\
                k141_313035 flag=1 multi=13.9893 len=27966	k141_401621 flag=1 multi=12.7497 len=42088\n\
                k141_313035 flag=1 multi=13.9893 len=27966	NODE_1070_length_34582_cov_11.872969\n")
            .unwrap();
    }

    #[test]
    fn test_contig_cluster_rep_bug_small() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs_rep_bug.fna",
                "--cluster-contigs",
                "--small-contigs",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("\
                k141_313035 flag=1 multi=13.9893 len=27966	k141_313035 flag=1 multi=13.9893 len=27966\n\
                k141_313035 flag=1 multi=13.9893 len=27966	k141_401621 flag=1 multi=12.7497 len=42088\n\
                NODE_1070_length_34582_cov_11.872969	NODE_1070_length_34582_cov_11.872969\n")
            .unwrap();
    }

    #[test]
    fn test_github53() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1D.21.fna.gz",
                "tests/data/abisko4/73.20110800_S2M.16.fna.gz",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm2-quality-report",
                "tests/data/abisko4/abisko4_quality_report.tsv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20110800_S2M.16.fna.gz	tests/data/abisko4/73.20110800_S2M.16.fna.gz\n\
                tests/data/abisko4/73.20110800_S2M.16.fna.gz	tests/data/abisko4/73.20120800_S1D.21.fna.gz\n")
                .unwrap();
    }

    // #[test]
    // fn test_fraglen() {
    //     Assert::main_binary()
    //         .with_args(&[
    //             "cluster",
    //             "--genome-fasta-files",
    //             "tests/data/fraglen_test/sequence2.fna",
    //             "tests/data/fraglen_test/sequence1.fna",
    //             "--min-aligned-fraction",
    //             "0.8",
    //             "--precluster-method", // only needed temporarily
    //             "finch",
    //             "--output-representative-list",
    //             "/dev/stdout",
    //         ])
    //         .succeeds()
    //         .stdout()
    //         .is("
    //             tests/data/fraglen_test/sequence2.fna\n\
    //             tests/data/fraglen_test/sequence1.fna\n")
    //         .unwrap();

    //     Assert::main_binary()
    //         .with_args(&[
    //             "cluster",
    //             "--genome-fasta-files",
    //             "tests/data/fraglen_test/sequence2.fna",
    //             "tests/data/fraglen_test/sequence1.fna",
    //             "--min-aligned-fraction",
    //             "0.8",
    //             "--fragment-length",
    //             "1000",
    //             "--precluster-method", // only needed temporarily
    //             "finch",
    //             "--output-representative-list",
    //             "/dev/stdout",
    //         ])
    //         .succeeds()
    //         .stdout()
    //         .is("
    //             tests/data/fraglen_test/sequence2.fna")
    //         .unwrap();
    // }

    #[test]
    fn test_clustering_low_memory() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "--low-memory",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/set1/1mbp.fna	tests/data/set1/1mbp.fna\n\
                tests/data/set1/1mbp.fna	tests/data/set1/500kb.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120600_S2D.19.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120800_S1X.13.fna\n")
                .unwrap();
    }

    #[test]
    fn test_clustering_low_memory_with_small_genomes() {
        // skani's sketch/search pipeline used for low-memory preclustering has no
        // --small-genomes flag, but applying its underlying -c/-m parameters at sketch
        // time reproduces the same behaviour, so this combination should not panic.
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "--low-memory",
                "--small-genomes",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/set1/1mbp.fna	tests/data/set1/1mbp.fna\n\
                tests/data/set1/1mbp.fna	tests/data/set1/500kb.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120600_S2D.19.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120800_S1X.13.fna\n")
                .unwrap();
    }

    #[test]
    fn test_clustering_low_memory_tab_characters() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko_tabs/73.20120800_S1D.21.fna",
                "tests/data/abisko_tabs/73.20110800_S2M.16.fna",
                "--low-memory",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko_tabs/73.20120800_S1D.21.fna	tests/data/abisko_tabs/73.20120800_S1D.21.fna\n\
                tests/data/abisko_tabs/73.20120800_S1D.21.fna	tests/data/abisko_tabs/73.20110800_S2M.16.fna\n")
                .unwrap();
    }

    #[test]
    fn test_reference_genomes_argument() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes",
                "tests/data/set2/1mbp.fna",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_list_argument() {
        let td = tempfile::TempDir::new().unwrap();
        let ref_list_path = td.path().join("ref_list.txt");
        std::fs::write(&ref_list_path, "tests/data/set2/1mbp.fna\n").unwrap();

        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes-list",
                ref_list_path.to_str().unwrap(),
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_mutual_exclusion() {
        let td = tempfile::TempDir::new().unwrap();
        let ref_list_path = td.path().join("ref_list.txt");
        std::fs::write(&ref_list_path, "tests/data/set2/1mbp.fna\n").unwrap();

        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "--reference-genomes",
                "tests/data/set2/1mbp.fna",
                "--reference-genomes-list",
                ref_list_path.to_str().unwrap(),
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .fails()
            .stderr()
            .contains("error: the argument '--reference-genomes <reference-genomes>...' cannot be used with '--reference-genomes-list <reference-genomes-list>'")
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_with_multiple_references() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes",
                "tests/data/set2/1mbp.fna",
                "tests/data/set2/1mbp.half_aligned.fna",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_list_with_multiple_references() {
        let td = tempfile::TempDir::new().unwrap();
        let ref_list_path = td.path().join("ref_list.txt");
        std::fs::write(
            &ref_list_path,
            "tests/data/set2/1mbp.fna\ntests/data/set2/1mbp.half_aligned.fna\n",
        )
        .unwrap();

        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes-list",
                ref_list_path.to_str().unwrap(),
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_list_file_not_found() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "--reference-genomes-list",
                "/nonexistent/file.txt",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .fails()
            .stderr()
            .contains("Failed to read reference genomes list file: /nonexistent/file.txt")
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_list_empty_lines_ignored() {
        let td = tempfile::TempDir::new().unwrap();
        let ref_list_path = td.path().join("ref_list.txt");
        std::fs::write(
            &ref_list_path,
            "tests/data/set2/1mbp.fna\n\n\ntests/data/set2/1mbp.half_aligned.fna\n\n",
        )
        .unwrap();

        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes-list",
                ref_list_path.to_str().unwrap(),
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_with_contig_clustering_not_supported() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/contigs/contigs.fna",
                "--cluster-contigs",
                "--small-contigs",
                "--reference-genomes",
                "tests/data/set2/1mbp.fna",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .fails()
            .stderr()
            .contains(
                "Reference genome clustering is not currently supported with --cluster-contigs",
            )
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_with_different_precluster_methods() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes",
                "tests/data/set2/1mbp.fna",
                "--precluster-method",
                "skani",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .unwrap();

        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes",
                "tests/data/set2/1mbp.fna",
                "--precluster-method",
                "finch",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .fails()
            .stderr()
            .contains(
                "Reference genome clustering currently only supported with skani preclusterer",
            )
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_with_different_cluster_methods() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes",
                "tests/data/set2/1mbp.fna",
                "--cluster-method",
                "skani",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .unwrap();

        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--reference-genomes",
                "tests/data/set2/1mbp.fna",
                "--cluster-method",
                "fastani",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_reference_genomes_clustering_output() {
        // Test that reference genome clustering produces expected cluster outputs
        // Ensure that genome fasta files and reference genomes are preclustered
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/set1/500kb.fna",
                "--reference-genomes",
                "tests/data/set1/1mbp.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/set1/1mbp.fna	tests/data/set1/1mbp.fna\n\
                tests/data/set1/1mbp.fna	tests/data/set1/500kb.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120600_S2D.19.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120800_S1X.13.fna\n")
                .unwrap();
    }

    #[test]
    fn test_reference_genomes_with_small_genomes() {
        // skani's sketch/search pipeline used for reference-genome preclustering has no
        // --small-genomes flag, but applying its underlying -c/-m parameters at sketch
        // time reproduces the same behaviour, so this combination should not panic.
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/set1/500kb.fna",
                "--reference-genomes",
                "tests/data/set1/1mbp.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "--small-genomes",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/set1/1mbp.fna	tests/data/set1/1mbp.fna\n\
                tests/data/set1/1mbp.fna	tests/data/set1/500kb.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120600_S2D.19.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120800_S1X.13.fna\n")
                .unwrap();
    }

    #[test]
    fn test_reference_genomes_dereplicates_input_genomes_first() {
        // Two near-identical input (non-reference) genomes that match no reference genome
        // should collapse into a single cluster before being matched against references,
        // rather than each independently failing to match the reference and becoming its own
        // singleton cluster.
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "--reference-genomes",
                "tests/data/set1/1mbp.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/set1/1mbp.fna	tests/data/set1/1mbp.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120800_S1X.13.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120600_S2D.19.fna\n")
                .unwrap();
    }

    #[test]
    fn test_reference_genomes_skip_input_dereplication_restores_old_behaviour() {
        // Same scenario as test_reference_genomes_dereplicates_input_genomes_first, but with
        // --skip-input-dereplication: each near-identical input genome is compared directly
        // against the reference set and neither matches it, so each becomes its own singleton
        // cluster instead of collapsing into one - restoring the pre-existing behaviour.
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "--reference-genomes",
                "tests/data/set1/1mbp.fna",
                "--skip-input-dereplication",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/set1/1mbp.fna	tests/data/set1/1mbp.fna\n\
                tests/data/abisko4/73.20120800_S1X.13.fna	tests/data/abisko4/73.20120800_S1X.13.fna\n\
                tests/data/abisko4/73.20120600_S2D.19.fna	tests/data/abisko4/73.20120600_S2D.19.fna\n")
                .unwrap();
    }

    #[test]
    fn test_reference_genomes_with_checkm2_quality() {
        // Test that when using reference genomes with CheckM2 quality reports,
        // the highest quality genome becomes the representative within each cluster
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--reference-genomes",
                "tests/data/abisko4/73.20110600_S2D.10.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm2-quality-report",
                "tests/data/abisko4/abisko4_quality_report.tsv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20110800_S2M.16.fna\n\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20110600_S2D.10.fna\n")
                .unwrap();
    }

    #[test]
    fn test_reference_genomes_with_checkm2_quality_hq_reference() {
        // Test that when using reference genomes with CheckM2 quality reports,
        // the highest quality genome becomes the representative within each cluster
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20110600_S2D.10.fna",
                "--reference-genomes",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--precluster-method",
                "skani",
                "--cluster-method",
                "skani",
                "--precluster-ani",
                "90",
                "--ani",
                "95",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm2-quality-report",
                "tests/data/abisko4/abisko4_quality_report.tsv"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20110800_S2M.16.fna\n\
                tests/data/abisko4/73.20110800_S2M.16.fna	tests/data/abisko4/73.20110600_S2D.10.fna\n")
                .unwrap();
    }

    #[test]
    fn test_reference_genome_high_contamination_excluded() {
        // Test that reference genomes with contamination above default threshold (10%) are excluded
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--genome-fasta-files",
                "tests/data/abisko4/73.20110600_S2D.10.fna",
                "--reference-genomes",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm2-quality-report",
                "tests/data/abisko4/abisko4_quality_report_high_contam.tsv",
                "--max-contamination",
                "10"])
                .succeeds()
                .stdout()
                .is("\
                tests/data/abisko4/73.20110600_S2D.10.fna	tests/data/abisko4/73.20110600_S2D.10.fna\n")
                .unwrap();
    }

    #[test]
    #[ignore]
    fn test_cluster_real_checkm2() {
        let checkm2_db_path = std::env::var("CHECKM2DB")
            .expect("CHECKM2DB environment variable must be set to run this test");
        println!("Using CheckM2 database at {}", checkm2_db_path);
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--quality-formula",
                "completeness-4contamination",
                "--run-checkm2",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "tests/data/abisko4/73.20120800_S1D.21.fna",
                "tests/data/abisko4/73.20110800_S2M.16.fna",
                "--precluster-method",
                "finch",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .succeeds()
            .stdout()
            .is("\
            tests/data/abisko4/73.20110800_S2M.16.fna\ttests/data/abisko4/73.20110800_S2M.16.fna\n\
            tests/data/abisko4/73.20110800_S2M.16.fna\ttests/data/abisko4/73.20120800_S1D.21.fna\n\
            tests/data/set1/500kb.fna\ttests/data/set1/500kb.fna\n\
            tests/data/set1/500kb.fna\ttests/data/set1/1mbp.fna\n")
            .unwrap();
    }

    fn setup_mock_bin(dir: &Path, genomes: &[(String, f64, f64)]) {
        // CheckM2 writes to quality_report.tsv within the directory specified by -o
        let mut checkm2_script = String::from("#!/bin/bash\n");
        checkm2_script.push_str("out=\"\"\n");
        checkm2_script.push_str("while [[ $# -gt 0 ]]; do\n");
        checkm2_script.push_str("  case $1 in\n");
        checkm2_script.push_str("    -o) out=$2; shift 2;;\n");
        checkm2_script.push_str("    *) shift;;\n");
        checkm2_script.push_str("  esac\n");
        checkm2_script.push_str("done\n");
        checkm2_script.push_str("mkdir -p \"$out\"\n");
        checkm2_script.push_str("echo -e 'Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes' > \"$out/quality_report.tsv\"\n");
        for (genome, completeness, contamination) in genomes {
            checkm2_script.push_str(&format!(
                "echo -e '{genome}\t{completeness}\t{contamination}\tGradient Boost (General Model)\t11\t0.885\t5745\t235.3609865470852\t355151\t0.33\t446\t75\t24150\tNone' >> \"$out/quality_report.tsv\"\n"
            ));
        }
        let checkm2 = dir.join("checkm2");
        fs::write(&checkm2, checkm2_script).unwrap();
        let _ = std::process::Command::new("chmod")
            .arg("+x")
            .arg(&checkm2)
            .status();
    }

    #[test]
    fn test_cluster_mock_checkm2() {
        let tmpdir = tempdir().unwrap();
        setup_mock_bin(
            tmpdir.path(),
            &[
                (String::from("500kb"), 90.0, 5.0),
                (String::from("1mbp"), 95.0, 2.0),
            ],
        );
        let path = env::var("PATH").unwrap();
        let new_path = format!("{}:{}", tmpdir.path().display(), path);

        // Provide genomes in reverse order to their quality
        Assert::main_binary()
            .with_env(&[("PATH", new_path)])
            .with_args(&[
                "cluster",
                "--quality-formula",
                "completeness-4contamination",
                "--run-checkm2",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--output-cluster-definition",
                "/dev/stdout",
                "--checkm2-db-path",
                "/tmp/mockdb",
            ])
            .succeeds()
            .stdout()
            .is("\
            tests/data/set1/1mbp.fna\ttests/data/set1/1mbp.fna\n\
            tests/data/set1/1mbp.fna\ttests/data/set1/500kb.fna\n")
            .unwrap();
    }

    #[test]
    fn test_cluster_hqpreferred_is_rejected() {
        Assert::main_binary()
            .with_args(&[
                "cluster",
                "--quality-formula",
                "Parks2020_reduced_hqpreferred",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "--output-cluster-definition",
                "/dev/stdout",
            ])
            .fails()
            .stderr()
            .contains("invalid value 'Parks2020_reduced_hqpreferred'")
            .unwrap();
    }
}
