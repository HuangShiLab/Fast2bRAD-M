use anyhow::{bail, Context, Result};
use clap::Parser;
use meta2bmap::cmdline::{ExtractArgs, ProfileArgs};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

/// Add Meta2bMap nearest-reference/ANI confidence to Fast2bRAD-M output.
#[derive(Parser, Debug)]
pub struct ConfidenceArgs {
    /// Reference genome list (TSV: genome_id<TAB>fasta_path, or one path per line)
    #[arg(long = "genome-list", short = 'g')]
    pub genome_list: PathBuf,

    /// Sample list (TSV: sample_id<TAB>reads1[<TAB>reads2], or one reads path per line)
    #[arg(long = "samples", alias = "sample-list", short = 'l')]
    pub samples: PathBuf,

    /// Output directory
    #[arg(long = "outdir", alias = "od", short = 'o')]
    pub outdir: PathBuf,

    /// Restriction enzyme used by Meta2bMap
    #[arg(long = "enzyme", short = 'e', default_value = "BcgI")]
    pub enzyme: String,

    /// Number of threads for Meta2bMap extraction/profiling
    #[arg(short = 'j', long = "threads", default_value_t = 1)]
    pub threads: usize,

    /// Minimum adjusted ANI for a Meta2bMap call
    #[arg(long = "minimum-ani", default_value_t = 90.0)]
    pub minimum_ani: f64,

    /// ANI at or above which a call is marked high confidence
    #[arg(long = "warning-ani", default_value_t = 98.0)]
    pub warning_ani: f64,

    /// Maximum Hamming mismatches (0 or 1)
    #[arg(long = "mismatch", default_value_t = 0)]
    pub mismatch: usize,

    /// Minimum shared tags required for a reported genome
    #[arg(long = "min-shared-tags", default_value_t = 100)]
    pub min_shared_tags: usize,

    /// Minimum matched tags required for a reported genome
    #[arg(long = "min-tags-genome", default_value_t = 50)]
    pub min_tags_genome: usize,

    /// Meta2bMap G-score threshold
    #[arg(long = "gscore", default_value_t = 10.0)]
    pub gscore: f64,

    /// Minimum fraction of expected reference tag sites for a breadth-pass call
    #[arg(long = "presence-breadth", default_value_t = 0.5)]
    pub presence_breadth: f64,

    /// Minimum effective per-tag coverage for a depth-pass call
    #[arg(long = "presence-depth", default_value_t = 1.0)]
    pub presence_depth: f64,

    /// Minimum shared tags for a tag-support-pass call
    #[arg(long = "presence-tags", default_value_t = 50)]
    pub presence_tags: usize,

    /// Rerun even if output/.done exists
    #[arg(long = "overwrite")]
    pub overwrite: bool,

    /// Internal execution stage; do not use directly.
    #[arg(long = "stage", hide = true)]
    pub stage: Option<String>,
}

const PROFILE_FIELDS: usize = 11;

#[derive(Debug, Clone)]
struct ConfidenceCall {
    sample_id: String,
    genome_id: String,
    estimated_ani: f64,
    taxonomic_abundance: f64,
    sequence_abundance: f64,
    common_tags: usize,
    total_tags: usize,
    effective_coverage: f64,
    breadth: f64,
    gap_cv: String,
    max_gap_pct: f64,
}

impl ConfidenceCall {
    /// Evidence-aware confidence label. ANI remains the identity axis, while
    /// breadth, depth, and tag support prevent a local match from being labeled
    /// as a full-genome presence call.
    fn confidence_class(
        &self,
        warning_ani: f64,
        reduced_floor: f64,
        presence_breadth: f64,
        presence_depth: f64,
        presence_tags: usize,
    ) -> &'static str {
        if self.estimated_ani >= warning_ani {
            if self.breadth < presence_breadth {
                "low_breadth"
            } else if self.effective_coverage < presence_depth {
                "low_depth"
            } else if self.common_tags < presence_tags {
                "low_tag_support"
            } else {
                "pass"
            }
        } else if self.estimated_ani >= reduced_floor {
            "reduced_ani"
        } else {
            "low_ani"
        }
    }
}

fn read_nonempty_lines(path: &Path) -> Result<Vec<String>> {
    let file = File::open(path)
        .with_context(|| format!("Failed to open input list {}", path.display()))?;
    let mut lines = Vec::new();
    for line in BufReader::new(file).lines() {
        let line = line.with_context(|| format!("Failed to read {}", path.display()))?;
        let line = line.trim();
        if !line.is_empty() && !line.starts_with('#') {
            lines.push(line.to_string());
        }
    }
    if lines.is_empty() {
        bail!("Input list {} is empty", path.display());
    }
    Ok(lines)
}

fn absolute(path: &str, base: &Path) -> Result<PathBuf> {
    let path = Path::new(path);
    if path.is_absolute() {
        Ok(path.to_path_buf())
    } else {
        // Fast2bRAD-M list entries are usually relative to the command working directory.
        // Also accept paths relative to the list file to make standalone use convenient.
        let from_cwd = std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path);
        let from_list = base.join(path);
        if from_list.exists() && !from_cwd.exists() {
            Ok(from_list)
        } else {
            Ok(from_cwd)
        }
    }
}

#[derive(Default)]
struct NormalizedLists {
    sample_list: Option<PathBuf>,
    first_pair_list: Option<PathBuf>,
    second_pair_list: Option<PathBuf>,
    sample_count: usize,
}

fn normalize_sample_list(input: &Path, work_dir: &Path) -> Result<NormalizedLists> {
    let lines = read_nonempty_lines(input)?;
    let mut lists = NormalizedLists::default();
    let mut single_end = Vec::new();
    let mut first = Vec::new();
    let mut second = Vec::new();
    let mut seen_stems = std::collections::BTreeSet::new();
    let base = input
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));

    for (line_no, line) in lines.iter().enumerate() {
        let fields: Vec<&str> = line.split_whitespace().collect();
        if fields.is_empty() {
            continue;
        }
        if line_no == 0
            && fields.len() >= 2
            && fields[0].eq_ignore_ascii_case("sample_id")
            && fields[1].eq_ignore_ascii_case("reads")
        {
            continue;
        }
        // Fast2bRAD-M uses sample<TAB>reads1[<TAB>reads2]. A bare path is also accepted.
        let read_fields = if fields.len() >= 2 {
            &fields[1..]
        } else {
            &fields[..]
        };
        if read_fields.is_empty() {
            bail!(
                "{}:{}: expected sample_id<TAB>reads1[<TAB>reads2]",
                input.display(),
                line_no + 1
            );
        }
        if read_fields.len() > 2 {
            tracing::warn!(
                "{}:{}: ignoring {} extra column(s) after reads2",
                input.display(),
                line_no + 1,
                read_fields.len() - 2
            );
        }
        let first_path = absolute(read_fields[0], base)?;
        let stem = first_path
            .file_stem()
            .and_then(|s| s.to_str())
            .context("Sample path has no valid file stem")?
            .to_string();
        if !seen_stems.insert(stem.clone()) {
            bail!(
                "Duplicate Meta2bMap sample source stem '{}' produced by {}",
                stem,
                first_path.display()
            );
        }
        // Fast sample tables sometimes append extra metadata columns. Treat a second
        // column as a mate only when it exists as a readable path; if it looks like
        // a read path but does not exist, that is a typo — fail loudly instead of
        // silently downgrading a paired-end sample to single-end.
        let mate_field = read_fields.get(1);
        let has_mate = match mate_field {
            Some(field) => {
                let candidate = absolute(field, base)?;
                if candidate.exists() {
                    first.push(first_path.to_string_lossy().into_owned());
                    second.push(candidate.to_string_lossy().into_owned());
                    true
                } else if f2brad_core::io_utils::looks_like_path(field) {
                    bail!(
                        "{}:{}: mate read file does not exist: {}",
                        input.display(),
                        line_no + 1,
                        candidate.display()
                    );
                } else {
                    false
                }
            }
            None => false,
        };
        if !has_mate {
            single_end.push(first_path.to_string_lossy().into_owned());
        }
        lists.sample_count += 1;
    }

    if !single_end.is_empty() && !first.is_empty() {
        bail!("Mixed single-end and paired-end samples are not supported by the confidence layer");
    }
    if single_end.len() == lists.sample_count {
        let path = work_dir.join("sample_paths.tsv");
        write_lines(&path, &single_end)?;
        lists.sample_list = Some(path);
    } else if first.len() == lists.sample_count {
        let p1 = work_dir.join("first_pairs.tsv");
        let p2 = work_dir.join("second_pairs.tsv");
        write_lines(&p1, &first)?;
        write_lines(&p2, &second)?;
        lists.first_pair_list = Some(p1);
        lists.second_pair_list = Some(p2);
    }
    Ok(lists)
}

fn write_lines(path: &Path, lines: &[String]) -> Result<()> {
    let mut writer = BufWriter::new(
        File::create(path).with_context(|| format!("Failed to create {}", path.display()))?,
    );
    for line in lines {
        writeln!(writer, "{line}")?;
    }
    Ok(())
}

fn normalize_genome_list(input: &Path, work_dir: &Path) -> Result<PathBuf> {
    let lines = read_nonempty_lines(input)?;
    let base = input
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut paths = Vec::new();
    for (line_no, line) in lines.iter().enumerate() {
        let fields: Vec<&str> = line.split_whitespace().collect();
        // Meta2bMap v0.2.0's genome-list loader treats each record as a path. Convert
        // Fast's common genome_id<TAB>fasta form into that narrow contract here.
        // Pick the last column that looks like a sequence-file path so that lists
        // with taxonomy columns in the middle (or trailing metadata) still work.
        let path_field = match fields.len() {
            0 => continue,
            1 => fields[0],
            _ => fields
                .iter()
                .rev()
                .find(|f| f2brad_core::io_utils::looks_like_path(f))
                .copied()
                .unwrap_or(fields[fields.len() - 1]),
        };
        let path = absolute(path_field, base)?;
        if !path.exists() {
            bail!(
                "{}:{}: genome does not exist: {}",
                input.display(),
                line_no + 1,
                path.display()
            );
        }
        paths.push(path.to_string_lossy().into_owned());
    }
    if paths.is_empty() {
        bail!("Genome list {} contains no paths", input.display());
    }
    let path = work_dir.join("genome_paths.tsv");
    write_lines(&path, &paths)?;
    Ok(path)
}

fn parse_profile_report(path: &Path) -> Result<Vec<ConfidenceCall>> {
    let file = File::open(path)
        .with_context(|| format!("Failed to open Meta2bMap profile {}", path.display()))?;
    let mut calls = Vec::new();
    let mut in_table = false;
    for (line_no, line) in BufReader::new(file).lines().enumerate() {
        let line = line.with_context(|| format!("Failed to read {}", path.display()))?;
        if line.starts_with("Genome composition:") {
            in_table = true;
            continue;
        }
        if !in_table || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split_whitespace().collect();
        if fields.len() != PROFILE_FIELDS || fields[0] == "Genome_ID" {
            continue;
        }
        if line.starts_with('-') {
            continue;
        }
        let parse = |label: &str| {
            fields
                .get(label_index(label))
                .and_then(|v| v.parse::<f64>().ok())
                .with_context(|| format!("{}:{}: invalid {}", path.display(), line_no + 1, label))
        };
        calls.push(ConfidenceCall {
            sample_id: fields[1].to_string(),
            genome_id: clean_reference_id(fields[0]),
            estimated_ani: parse("ANI")?,
            taxonomic_abundance: parse("taxonomic abundance")?,
            sequence_abundance: parse("sequence abundance")?,
            common_tags: fields[5].parse().with_context(|| {
                format!("{}:{}: invalid common tags", path.display(), line_no + 1)
            })?,
            total_tags: fields[6].parse().with_context(|| {
                format!("{}:{}: invalid total tags", path.display(), line_no + 1)
            })?,
            effective_coverage: parse("effective coverage")?,
            breadth: parse("breadth")?,
            gap_cv: fields[9].to_string(),
            max_gap_pct: parse("maximum gap percentage")?,
        });
    }
    Ok(calls)
}

fn label_index(label: &str) -> usize {
    match label {
        "ANI" => 2,
        "taxonomic abundance" => 3,
        "sequence abundance" => 4,
        "effective coverage" => 7,
        "breadth" => 8,
        "maximum gap percentage" => 10,
        _ => unreachable!("unknown profile field {label}"),
    }
}

fn clean_reference_id(value: &str) -> String {
    // Strip only known sequence-file extensions. Do NOT use Path::file_stem here:
    // it treats any '.' suffix as an extension and would turn the accession
    // "GCF_000005845.2" into "GCF_000005845", breaking joins with taxonomy tables.
    let name = value.rsplit('/').next().unwrap_or(value);
    let mut id = name;
    // Strip repeatedly to handle compound suffixes like ".fna.gz".
    loop {
        let lower = id.to_ascii_lowercase();
        let stripped = [".gz", ".fasta", ".fastq", ".fna", ".faa", ".fa", ".fq"]
            .iter()
            .find_map(|ext| lower.strip_suffix(ext).map(|_| &id[..id.len() - ext.len()]));
        match stripped {
            Some(s) => id = s,
            None => break,
        }
    }
    id.to_string()
}

fn write_canonical_output(
    path: &Path,
    calls: &[ConfidenceCall],
    warning_ani: f64,
    reduced_floor: f64,
    presence_breadth: f64,
    presence_depth: f64,
    presence_tags: usize,
) -> Result<usize> {
    let mut writer = BufWriter::new(
        File::create(path).with_context(|| format!("Failed to create {}", path.display()))?,
    );
    writeln!(
        writer,
        "sample_id\treference_id\testimated_ani\ttaxonomic_abundance\tsequence_abundance\tcommon_tags\ttotal_tags\teffective_coverage\tbreadth\tgap_cv\tmax_gap_pct\tconfidence_class"
    )?;
    let mut sorted = calls.to_vec();
    sorted.sort_by(|a, b| {
        a.sample_id
            .cmp(&b.sample_id)
            .then_with(|| a.genome_id.cmp(&b.genome_id))
    });
    for call in &sorted {
        writeln!(
            writer,
            "{}\t{}\t{:.2}\t{:.4}\t{:.4}\t{}\t{}\t{:.3}\t{:.3}\t{}\t{:.3}\t{}",
            call.sample_id,
            call.genome_id,
            call.estimated_ani,
            call.taxonomic_abundance,
            call.sequence_abundance,
            call.common_tags,
            call.total_tags,
            call.effective_coverage,
            call.breadth,
            call.gap_cv,
            call.max_gap_pct,
            call.confidence_class(
                warning_ani,
                reduced_floor,
                presence_breadth,
                presence_depth,
                presence_tags,
            )
        )?;
    }
    writer.flush()?;
    Ok(sorted.len())
}

fn invoke_stage(args: &ConfidenceArgs, stage: &str) -> Result<()> {
    let exe = std::env::current_exe().context("Failed to locate current executable")?;
    let mut cmd = Command::new(exe);
    cmd.arg("confidence")
        .arg("--genome-list")
        .arg(&args.genome_list)
        .arg("--samples")
        .arg(&args.samples)
        .arg("--outdir")
        .arg(&args.outdir)
        .arg("--enzyme")
        .arg(&args.enzyme)
        .arg("--threads")
        .arg(args.threads.to_string())
        .arg("--minimum-ani")
        .arg(args.minimum_ani.to_string())
        .arg("--warning-ani")
        .arg(args.warning_ani.to_string())
        .arg("--mismatch")
        .arg(args.mismatch.to_string())
        .arg("--min-shared-tags")
        .arg(args.min_shared_tags.to_string())
        .arg("--min-tags-genome")
        .arg(args.min_tags_genome.to_string())
        .arg("--gscore")
        .arg(args.gscore.to_string())
        .arg("--presence-breadth")
        .arg(args.presence_breadth.to_string())
        .arg("--presence-depth")
        .arg(args.presence_depth.to_string())
        .arg("--presence-tags")
        .arg(args.presence_tags.to_string())
        .arg("--stage")
        .arg(stage);
    // Propagate --overwrite only when the user asked for it; otherwise the
    // per-stage .extract.done marker can legitimately skip a finished stage.
    if args.overwrite {
        cmd.arg("--overwrite");
    }
    let status = cmd.status().context("Failed to launch confidence stage")?;
    if !status.success() {
        bail!("Confidence {stage} stage failed with {status}");
    }
    Ok(())
}

fn prepare_and_extract(args: &ConfidenceArgs) -> Result<()> {
    let work = args.outdir.join("meta2bmap");
    let inputs = work.join("inputs");
    let db_dir = work.join("db");
    let sample_dir = work.join("samples");
    let result_dir = work.join("profile");
    for dir in [
        &args.outdir,
        &work,
        &inputs,
        &db_dir,
        &sample_dir,
        &result_dir,
    ] {
        fs::create_dir_all(dir).with_context(|| format!("Failed to create {}", dir.display()))?;
    }
    let lists = normalize_sample_list(&args.samples, &inputs)?;
    let genome_list = normalize_genome_list(&args.genome_list, &inputs)?;
    let output_stem = "fast2brad";
    let extract_args = ExtractArgs {
        genomes: None,
        genome_list: Some(genome_list.to_string_lossy().into_owned()),
        reads: None,
        sample_list: lists
            .sample_list
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned()),
        output_dir: db_dir.to_string_lossy().into_owned(),
        enzyme: args.enzyme.clone(),
        threads: args.threads,
        format: "fa".to_string(),
        debug: false,
        first_pair: Vec::new(),
        second_pair: Vec::new(),
        sample_output_dir: db_dir.to_string_lossy().into_owned(),
        out_name: Some(output_stem.to_string()),
        first_pair_list: lists
            .first_pair_list
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned()),
        second_pair_list: lists
            .second_pair_list
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned()),
        list_sequence: None,
        max_ram: None,
        no_tag_seqs: false,
    };
    meta2bmap::extract::extract(extract_args).context("Meta2bMap extraction failed")?;
    let db_file = db_dir.join(format!("{output_stem}.syldb"));
    let sample_file = db_dir.join(format!("{output_stem}.sylsp"));
    if !db_file.exists() || !sample_file.exists() {
        bail!(
            "Meta2bMap extraction did not produce expected files {} and {}",
            db_file.display(),
            sample_file.display()
        );
    }
    Ok(())
}

fn finish_profile(args: &ConfidenceArgs) -> Result<()> {
    let db_dir = args.outdir.join("meta2bmap/db");
    let result_dir = args.outdir.join("meta2bmap/profile");
    fs::create_dir_all(&result_dir)?;
    let db_file = db_dir.join("fast2brad.syldb");
    let sample_file = db_dir.join("fast2brad.sylsp");
    if !db_file.exists() || !sample_file.exists() {
        bail!("Extraction outputs are missing; run confidence extraction first");
    }
    let profile_report = result_dir.join("profile.tsv");
    let profile_args = ProfileArgs {
        sample_file: sample_file.to_string_lossy().into_owned(),
        db_file: db_file.to_string_lossy().into_owned(),
        minimum_ani: Some(args.minimum_ani),
        threads: args.threads,
        mismatch: args.mismatch,
        sketch_mode: false,
        read_error_rate: None,
        no_error_correction: false,
        allow_enzyme_mismatch: false,
        out_file_name: Some(profile_report.to_string_lossy().into_owned()),
        // Meta2bMap writes the abundance matrix to log_path (falling back to the
        // process working directory) — pin it to the profile dir so no stray
        // abundance_matrix.tsv appears in the caller's cwd.
        log_path: Some(result_dir.to_string_lossy().into_owned()),
        tsv_name: "abundance_matrix.tsv".to_string(),
        taxonomy_file: None,
        gscore_threshold: args.gscore,
        min_eff_coverage: 0.0,
        min_shared_tags: args.min_shared_tags,
        min_tags_genome: args.min_tags_genome,
        reassign_protection: false,
    };
    meta2bmap::contain::profile(profile_args).context("Meta2bMap confidence profiling failed")?;
    let calls = parse_profile_report(&profile_report)?;
    let output = args.outdir.join("confidence.tsv");
    let count = write_canonical_output(
        &output,
        &calls,
        args.warning_ani,
        args.minimum_ani,
        args.presence_breadth,
        args.presence_depth,
        args.presence_tags,
    )?;
    tracing::info!(
        "Confidence layer complete: {} calls -> {}",
        count,
        output.display()
    );
    Ok(())
}

pub fn run(args: ConfidenceArgs) -> Result<()> {
    if args.threads == 0 {
        bail!("--threads must be greater than 0");
    }
    if !(0.0..=100.0).contains(&args.minimum_ani) {
        bail!("--minimum-ani must be between 0 and 100");
    }
    if args.mismatch > 1 {
        bail!("--mismatch must be 0 or 1");
    }
    let done_marker = args.outdir.join(".done");
    if done_marker.exists() && !args.overwrite {
        tracing::info!("Confidence output already exists; use --overwrite to rerun");
        return Ok(());
    }
    match args.stage.as_deref() {
        Some("extract") => {
            let extraction_marker = args.outdir.join(".extract.done");
            if extraction_marker.exists() && !args.overwrite {
                return Ok(());
            }
            prepare_and_extract(&args)?;
            fs::write(&extraction_marker, b"ok")?;
            return Ok(());
        }
        Some("profile") => {
            finish_profile(&args)?;
            fs::write(&done_marker, b"ok")?;
            return Ok(());
        }
        Some(other) => bail!("Unknown internal confidence stage '{other}'"),
        None => {}
    }
    invoke_stage(&args, "extract")?;
    invoke_stage(&args, "profile")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn report() -> String {
        [
            "Meta2bMap noise",
            "Genome composition:",
            "Genome_ID Sample_ID ANI(%) Tax_Abund(%) Seq_Abund(%) Common_Tags Total_Tags Eff_cov Breadth GapCV MaxGap%",
            "----------------------------------------",
            "",
            "sp1_parent.fasta A_r1 99.87 23.01 22.78 87 154 0.889 0.997 0.643 4.667",
            "",
            "sp2_parent.fasta A_r1 100.00 27.67 27.75 100 156 1.069 0.984 0.586 3.333",
        ]
        .join("\n")
    }

    #[test]
    fn parses_meta2bmap_genome_profile_table() {
        let dir = std::env::temp_dir().join("fast2brad_confidence_test");
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join("profile.tsv");
        let mut f = File::create(&path).unwrap();
        f.write_all(report().as_bytes()).unwrap();
        let calls = parse_profile_report(&path).unwrap();
        assert_eq!(calls.len(), 2);
        assert_eq!(calls[0].sample_id, "A_r1");
        assert_eq!(calls[0].genome_id, "sp1_parent");
        assert_eq!(calls[0].common_tags, 87);
        assert_eq!(calls[0].confidence_class(98.0, 95.0, 0.5, 0.5, 50), "pass");
    }

    #[test]
    fn classifies_reduced_and_low_ani() {
        let call = ConfidenceCall {
            sample_id: "s".into(),
            genome_id: "g".into(),
            estimated_ani: 96.0,
            taxonomic_abundance: 1.0,
            sequence_abundance: 1.0,
            common_tags: 1,
            total_tags: 1,
            effective_coverage: 1.0,
            breadth: 1.0,
            gap_cv: "NA".into(),
            max_gap_pct: 0.0,
        };
        assert_eq!(
            call.confidence_class(98.0, 95.0, 0.5, 1.0, 50),
            "reduced_ani"
        );
        let mut low = call.clone();
        low.estimated_ani = 94.0;
        assert_eq!(low.confidence_class(98.0, 95.0, 0.5, 1.0, 50), "low_ani");
        // The reduced/low boundary follows --minimum-ani, not a hardcoded 95.
        assert_eq!(
            low.confidence_class(98.0, 90.0, 0.5, 1.0, 50),
            "reduced_ani"
        );
    }

    #[test]
    fn classifies_breadth_depth_and_tag_support() {
        let mut call = ConfidenceCall {
            sample_id: "s".into(),
            genome_id: "g".into(),
            estimated_ani: 99.0,
            taxonomic_abundance: 1.0,
            sequence_abundance: 1.0,
            common_tags: 100,
            total_tags: 100,
            effective_coverage: 3.0,
            breadth: 0.9,
            gap_cv: "NA".into(),
            max_gap_pct: 0.0,
        };
        assert_eq!(call.confidence_class(98.0, 95.0, 0.5, 1.0, 50), "pass");

        call.breadth = 0.2;
        assert_eq!(
            call.confidence_class(98.0, 95.0, 0.5, 1.0, 50),
            "low_breadth"
        );
        call.breadth = 0.9;
        call.effective_coverage = 0.2;
        assert_eq!(call.confidence_class(98.0, 95.0, 0.5, 1.0, 50), "low_depth");
        call.effective_coverage = 3.0;
        call.common_tags = 10;
        assert_eq!(
            call.confidence_class(98.0, 95.0, 0.5, 1.0, 50),
            "low_tag_support"
        );
    }

    #[test]
    fn clean_reference_id_keeps_accession_versions() {
        // file_stem() would wrongly strip the ".2" version from accessions.
        assert_eq!(clean_reference_id("GCF_000005845.2"), "GCF_000005845.2");
        assert_eq!(clean_reference_id("GCF_000005845.2.fna"), "GCF_000005845.2");
        assert_eq!(
            clean_reference_id("GCF_000005845.2.fna.gz"),
            "GCF_000005845.2"
        );
        assert_eq!(clean_reference_id("sp1_parent.fasta"), "sp1_parent");
        assert_eq!(
            clean_reference_id("/db/refs/sp1_parent.fasta"),
            "sp1_parent"
        );
    }

    #[test]
    fn missing_mate_with_path_name_fails_loudly() {
        let dir = std::env::temp_dir().join("fast2brad_mate_typo_test");
        fs::create_dir_all(&dir).unwrap();
        let r1 = dir.join("a_r1.fastq");
        fs::write(&r1, "@r\nACGT\n+\nIIII\n").unwrap();
        // Second column looks like a read path but does not exist -> hard error,
        // not a silent downgrade to single-end.
        let input = dir.join("samples.tsv");
        fs::write(&input, format!("A\t{}\ta_r2.fastq\n", r1.display())).unwrap();
        assert!(normalize_sample_list(&input, &dir).is_err());
    }

    #[test]
    fn normalizes_named_single_end_samples() {
        let dir = std::env::temp_dir().join("fast2brad_normalize_test");
        fs::create_dir_all(&dir).unwrap();
        let input = dir.join("samples.tsv");
        fs::write(&input, "A\t/tmp/a.fastq\nB\t/tmp/b.fastq\n").unwrap();
        let lists = normalize_sample_list(&input, &dir).unwrap();
        assert_eq!(lists.sample_count, 2);
        assert!(lists.sample_list.unwrap().exists());
    }

    #[test]
    fn skips_fast_sample_list_header() {
        let dir = std::env::temp_dir().join("fast2brad_header_test");
        fs::create_dir_all(&dir).unwrap();
        let input = dir.join("samples.tsv");
        fs::write(&input, "sample_id\treads\tpanel\nA\t/tmp/a.fastq\tpanel\n").unwrap();
        let lists = normalize_sample_list(&input, &dir).unwrap();
        assert_eq!(lists.sample_count, 1);
        assert!(lists.sample_list.is_some());
        assert!(lists.first_pair_list.is_none());
    }
}
