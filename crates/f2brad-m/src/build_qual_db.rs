use std::fs::File;
use std::hash::Hasher;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::thread;

use anyhow::{bail, Context, Result};
use clap::Args;
// Remove flate2 imports
// use flate2::write::GzEncoder;
// use flate2::Compression;
use fxhash::{FxHashMap, FxHashSet, FxHasher};
use indicatif::ProgressBar;
use needletail::parse_fastx_file;
use rayon::prelude::*;
use tracing;

use f2brad_core::enzymes::{enzyme_by_id, enzyme_by_name, Enzyme};
use f2brad_core::io_utils;

pub type Hash = u64;

struct WriteTask {
    hash: Hash,
    id: String,
}

/// Compute hash of the canonical (lexicographically smaller of forward/RC) sequence.
/// Uses a fixed stack buffer — zero heap allocation. tag_length must be ≤ 40.
#[inline]
fn canonical_hash(seq: &[u8]) -> Hash {
    let mut rc_buf = [0u8; 40];
    let len = seq.len();
    for i in 0..len {
        rc_buf[i] = match seq[len - 1 - i] {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'N' | b'n' => b'N',
            x => x,
        };
    }
    let rc = &rc_buf[..len];
    let canonical = if seq <= rc { seq } else { rc };
    let mut hasher = FxHasher::default();
    hasher.write(canonical);
    hasher.finish()
}

#[derive(Args, Debug)]
pub struct BuildQualDbArgs {
    // ── Required ──
    /// Genome list with taxonomy (TSV: GCF_id<TAB>taxonomy...<TAB>fasta_path)
    #[arg(short = 'l', long = "list", help_heading = "Required")]
    pub genome_list: PathBuf,
    /// Enzyme name (e.g. BcgI) or numeric ID (1–16)
    #[arg(short = 's', long = "site", help_heading = "Required")]
    pub enzyme_site: String,
    /// Taxonomy level(s): kingdom|phylum|class|order|family|genus|species|strain, comma-separated or "all"
    #[arg(short = 't', long = "type", help_heading = "Required")]
    pub taxonomy_levels: String,
    /// Output directory
    #[arg(short = 'o', long = "output", help_heading = "Required")]
    pub output_dir: PathBuf,

    // ── Tag Source (mutually exclusive, both optional) ──
    /// Pre-built enzyme intermediate file. If provided, skip genome digestion. Mutually exclusive with --pre-digested-dir
    #[arg(
        short = 'e',
        long = "enzyme-file",
        conflicts_with = "pre_digested_dir",
        help_heading = "Tag Source (choose at most one)"
    )]
    pub enzyme_file: Option<PathBuf>,
    /// Directory containing per-genome pre-digested .iibdb files. Mutually exclusive with -e
    #[arg(
        long = "pre-digested-dir",
        conflicts_with = "enzyme_file",
        help_heading = "Tag Source (choose at most one)"
    )]
    pub pre_digested_dir: Option<PathBuf>,

    // ── Options ──
    /// Remove redundant (shared) tags across taxa (yes/no)
    #[arg(
        short = 'r',
        long = "remove-redundant",
        default_value = "yes",
        help_heading = "Options"
    )]
    pub remove_redundant: String,

    // ── Performance ──
    /// Number of parallel threads
    #[arg(
        short = 'j',
        long = "threads",
        default_value = "4",
        help_heading = "Performance"
    )]
    pub threads: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TaxonomyLevel {
    Kingdom = 1,
    Phylum = 2,
    Class = 3,
    Order = 4,
    Family = 5,
    Genus = 6,
    Species = 7,
    Strain = 8,
}

impl TaxonomyLevel {
    pub fn from_str(s: &str) -> Option<Self> {
        match s.to_lowercase().as_str() {
            "kingdom" => Some(TaxonomyLevel::Kingdom),
            "phylum" => Some(TaxonomyLevel::Phylum),
            "class" => Some(TaxonomyLevel::Class),
            "order" => Some(TaxonomyLevel::Order),
            "family" => Some(TaxonomyLevel::Family),
            "genus" => Some(TaxonomyLevel::Genus),
            "species" => Some(TaxonomyLevel::Species),
            "strain" => Some(TaxonomyLevel::Strain),
            _ => None,
        }
    }
    pub fn name(&self) -> &'static str {
        match self {
            TaxonomyLevel::Kingdom => "kingdom",
            TaxonomyLevel::Phylum => "phylum",
            TaxonomyLevel::Class => "class",
            TaxonomyLevel::Order => "order",
            TaxonomyLevel::Family => "family",
            TaxonomyLevel::Genus => "genus",
            TaxonomyLevel::Species => "species",
            TaxonomyLevel::Strain => "strain",
        }
    }
    pub fn all_levels() -> Vec<Self> {
        vec![
            TaxonomyLevel::Kingdom,
            TaxonomyLevel::Phylum,
            TaxonomyLevel::Class,
            TaxonomyLevel::Order,
            TaxonomyLevel::Family,
            TaxonomyLevel::Genus,
            TaxonomyLevel::Species,
            TaxonomyLevel::Strain,
        ]
    }
}

#[derive(Debug, Clone)]
pub struct GenomeRecord {
    pub gcf_id: String,
    pub taxonomy: Vec<String>,
    pub genome_path: Option<PathBuf>,
}

pub fn run(args: BuildQualDbArgs) -> Result<()> {
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global();
    let enzyme = parse_enzyme(&args.enzyme_site)?;
    let levels = parse_taxonomy_levels(&args.taxonomy_levels)?;
    let remove_redundant = args.remove_redundant.eq_ignore_ascii_case("yes");

    io_utils::ensure_directory(&args.output_dir)?;
    tracing::info!("Reading genome taxonomy list ...");
    let genomes = read_genome_list(&args.genome_list)?;
    tracing::info!("Total {} genomes", genomes.len());

    io_utils::write_classify_file(
        &args.output_dir,
        genomes
            .iter()
            .map(|g| (g.gcf_id.as_str(), g.taxonomy.as_slice())),
    )?;
    tracing::info!("Wrote taxonomy mapping: abfh_classify_with_speciename.txt.gz");

    let enzyme_file = if let Some(ref file) = args.enzyme_file {
        tracing::info!("Using pre-digested file: {}", file.display());
        file.clone()
    } else if let Some(ref dir) = args.pre_digested_dir {
        tracing::info!(
            "Merging pre-digested files from directory in parallel: {}",
            dir.display()
        );
        let output_file = args
            .output_dir
            .join(format!("{}.enzyme.iibdb", enzyme.name));
        merge_pre_digested_files(&genomes, enzyme, dir, &output_file)?;
        output_file
    } else {
        tracing::info!("Digesting genomes and generating hashes (Parallel Binary) ...");
        let output_file = args
            .output_dir
            .join(format!("{}.enzyme.iibdb", enzyme.name));
        digest_genomes(&genomes, enzyme, &output_file)?;
        output_file
    };

    for level in &levels {
        tracing::info!(
            "\n========== Building {}-level database (Hash mode) ==========",
            level.name()
        );
        build_database_for_level(
            &enzyme_file,
            enzyme,
            &args.output_dir,
            *level,
            &genomes,
            remove_redundant,
        )?;
    }
    tracing::info!("\nAll done!");
    Ok(())
}

fn parse_enzyme(site: &str) -> Result<&'static Enzyme> {
    if let Some(enzyme) = enzyme_by_name(site) {
        return Ok(enzyme);
    }
    if let Ok(id) = site.parse::<u8>() {
        if let Some(enzyme) = enzyme_by_id(id) {
            return Ok(enzyme);
        }
    }
    bail!("Unknown enzyme: {}", site)
}

fn parse_taxonomy_levels(levels_str: &str) -> Result<Vec<TaxonomyLevel>> {
    if levels_str.eq_ignore_ascii_case("all") {
        return Ok(TaxonomyLevel::all_levels());
    }
    let mut levels = Vec::new();
    for part in levels_str.split(',') {
        let level = TaxonomyLevel::from_str(part.trim())
            .ok_or_else(|| anyhow::anyhow!("Invalid taxonomy level: {}", part))?;
        levels.push(level);
    }
    if levels.is_empty() {
        bail!("At least one taxonomy level must be specified");
    }
    Ok(levels)
}

fn read_genome_list(path: &Path) -> Result<Vec<GenomeRecord>> {
    let file = File::open(path)?;
    let reader = std::io::BufReader::new(file);
    let mut genomes = Vec::new();
    for line in std::io::BufRead::lines(reader) {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        // Skip a header row.
        if parts[0] == "accession" || parts[0] == "GCF_ID" {
            continue;
        }
        let gcf_id = extract_gcf_id(parts[0].trim());

        // Taxonomy is either a single semicolon-delimited GTDB column
        // (`d__..;p__..;s__..`) or one rank per column (bare or already
        // prefixed). An optional trailing column may hold the genome path.
        let (raw_levels, genome_path): (Vec<&str>, Option<PathBuf>) =
            if parts.len() >= 2 && parts[1].contains(';') {
                let path = if parts.len() > 2 {
                    Some(PathBuf::from(parts[2]))
                } else {
                    None
                };
                (parts[1].split(';').collect(), path)
            } else {
                let mut cols: Vec<&str> = parts[1..].to_vec();
                let path = if cols.last().map_or(false, |s| io_utils::looks_like_path(s)) {
                    cols.pop().map(PathBuf::from)
                } else {
                    None
                };
                (cols, path)
            };
        if raw_levels.is_empty() {
            continue;
        }
        let taxonomy = io_utils::normalize_taxonomy(&raw_levels, &gcf_id);
        genomes.push(GenomeRecord {
            gcf_id,
            taxonomy,
            genome_path,
        });
    }
    Ok(genomes)
}

fn extract_gcf_id(filename: &str) -> String {
    let name = filename.split('/').last().unwrap_or(filename);
    let name_clean = if let Some(pos) = name.find("_genomic") {
        &name[..pos]
    } else {
        name
    };
    if name_clean.starts_with("GCF_") || name_clean.starts_with("GCA_") {
        let parts: Vec<&str> = name_clean.split('_').collect();
        if parts.len() >= 2 {
            return format!("{}_{}", parts[0], parts[1]);
        }
    }
    name_clean.to_string()
}

fn merge_pre_digested_files(
    genomes: &[GenomeRecord],
    enzyme: &'static Enzyme,
    pre_digested_dir: &Path,
    output_file: &Path,
) -> Result<()> {
    let (sender, receiver) = mpsc::channel::<Vec<WriteTask>>();
    let output_file_buf = output_file.to_path_buf();

    let writer_thread = thread::spawn(move || -> Result<()> {
        let file = File::create(&output_file_buf)?;
        let buf_writer = BufWriter::with_capacity(io_utils::IO_BUFFER_SIZE, file);
        let mut writer = zstd::Encoder::new(buf_writer, 3)?;
        while let Ok(tasks) = receiver.recv() {
            for task in tasks {
                io_utils::write_binary_record(&mut writer, task.hash, &task.id)?;
            }
        }
        writer.finish()?;
        Ok(())
    });

    // Track genomes with no usable pre-digested file instead of silently
    // dropping them: a missing file may be legitimate (no enzyme sites), so it
    // is reported in missing_genomes.txt; a corrupt file is a hard error.
    let missing: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());
    let failed: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

    let pb = ProgressBar::new(genomes.len() as u64);
    genomes.par_iter().for_each_with(sender, |s, genome| {
        let genome_id = genome
            .gcf_id
            .split('.')
            .take(2)
            .collect::<Vec<_>>()
            .join(".");
        // Retain compatibility: check for .iibdb first
        let patterns = [
            format!("{}.{}.iibdb", genome_id, enzyme.name),
            format!("{}.{}.iibdb", genome.gcf_id, enzyme.name),
            format!("{}.{}.iibsp", genome_id, enzyme.name),
        ];
        let mut found = false;
        for pattern in &patterns {
            let test_path = pre_digested_dir.join(pattern);
            if test_path.exists() {
                found = true;
                match read_binary_content(&test_path, &genome.gcf_id) {
                    Ok(tasks) => s.send(tasks).expect("Failed to send tasks"),
                    Err(e) => failed.lock().expect("failed-poisoned").push(format!(
                        "{} ({}): {}",
                        genome.gcf_id,
                        test_path.display(),
                        e
                    )),
                }
                break;
            }
        }
        if !found {
            missing
                .lock()
                .expect("missing-poisoned")
                .push(genome.gcf_id.clone());
        }
        pb.inc(1);
    });
    pb.finish();
    writer_thread.join().unwrap()?;

    report_missing_genomes(
        &missing.into_inner().expect("missing-poisoned"),
        output_file,
    )?;
    let failed = failed.into_inner().expect("failed-poisoned");
    if !failed.is_empty() {
        bail!(
            "{} pre-digested file(s) failed to parse:\n  {}",
            failed.len(),
            failed.join("\n  ")
        );
    }
    Ok(())
}

/// Write the list of genomes that had no usable tag source next to the output
/// file, so a dropped genome is always auditable instead of silent.
fn report_missing_genomes(missing: &[String], output_file: &Path) -> Result<()> {
    if missing.is_empty() {
        return Ok(());
    }
    let dir = output_file.parent().unwrap_or_else(|| Path::new("."));
    let list_path = dir.join("missing_genomes.txt");
    let mut writer = BufWriter::new(
        File::create(&list_path)
            .with_context(|| format!("Failed to create {}", list_path.display()))?,
    );
    for gcf in missing {
        writeln!(writer, "{}", gcf)?;
    }
    tracing::error!(
        "{} genome(s) had no usable tag source and contribute 0 tags; list written to {}",
        missing.len(),
        list_path.display()
    );
    Ok(())
}

fn read_binary_content(file_path: &Path, gcf_id: &str) -> Result<Vec<WriteTask>> {
    let mut tasks = Vec::new();
    let mut reader = io_utils::open_binary_reader(file_path)?;
    let mut id_buffer = String::with_capacity(128);
    while let Some(hash) = reader.next_record_reuse(&mut id_buffer)? {
        let (scaffold, pos) = if let Some((s, p)) = id_buffer.rsplit_once(':') {
            (s, p)
        } else {
            (id_buffer.as_str(), "0")
        };
        let new_id = format!("{}|0|{}|{}|0|-", gcf_id, scaffold, pos);
        tasks.push(WriteTask { hash, id: new_id });
    }
    Ok(tasks)
}

fn digest_genomes(
    genomes: &[GenomeRecord],
    enzyme: &'static Enzyme,
    output_file: &Path,
) -> Result<()> {
    let (sender, receiver) = mpsc::channel::<Vec<WriteTask>>();
    let output_file_buf = output_file.to_path_buf();

    let writer_thread = thread::spawn(move || -> Result<()> {
        let file = File::create(&output_file_buf)?;
        let buf_writer = BufWriter::with_capacity(io_utils::IO_BUFFER_SIZE, file);
        let mut writer = zstd::Encoder::new(buf_writer, 3)?;
        while let Ok(tasks) = receiver.recv() {
            for task in tasks {
                io_utils::write_binary_record(&mut writer, task.hash, &task.id)?;
            }
        }
        writer.finish()?;
        Ok(())
    });

    // Track genomes that contribute no tags instead of silently dropping them:
    // a missing path is reported in missing_genomes.txt; a present-but-unreadable
    // FASTA (or one with parse errors) is a hard error — a database built from
    // corrupt genomes is a correctness hazard, not a warning.
    let missing: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());
    let failed: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

    let pb = ProgressBar::new(genomes.len() as u64);
    genomes.par_iter().for_each_with(sender, |s, genome| {
        match &genome.genome_path {
            Some(genome_path) if genome_path.exists() => match parse_fastx_file(genome_path) {
                Ok(mut reader) => {
                    let mut tasks = Vec::new();
                    let mut tag_index = 0usize;
                    let mut record_errors = 0usize;
                    let mut first_error: Option<String> = None;
                    while let Some(record) = reader.next() {
                        match record {
                            Ok(record) => {
                                let seq_id = std::str::from_utf8(record.id())
                                    .unwrap_or("seq")
                                    .split_whitespace()
                                    .next()
                                    .unwrap_or("seq")
                                    .to_string();
                                let mut sequence = record.seq().to_vec();
                                sequence.make_ascii_uppercase();
                                let positions = enzyme.find_all_tags(&sequence);
                                for (pos, len) in positions {
                                    tag_index += 1;
                                    let tag_seq = &sequence[pos..pos + len];
                                    let hash_val = canonical_hash(tag_seq);
                                    let id_str = format!(
                                        "{}|{}|{}|{}|0|-",
                                        genome.gcf_id,
                                        tag_index,
                                        seq_id,
                                        pos + 1
                                    );
                                    tasks.push(WriteTask {
                                        hash: hash_val,
                                        id: id_str,
                                    });
                                }
                            }
                            Err(e) => {
                                record_errors += 1;
                                if first_error.is_none() {
                                    first_error = Some(format!("{}", e));
                                }
                            }
                        }
                    }
                    if record_errors > 0 {
                        failed.lock().expect("failed-poisoned").push(format!(
                            "{} ({}): {} record(s) failed to parse, first: {}",
                            genome.gcf_id,
                            genome_path.display(),
                            record_errors,
                            first_error.unwrap_or_default()
                        ));
                    }
                    if !tasks.is_empty() {
                        s.send(tasks).expect("Failed to send digest tasks");
                    }
                }
                Err(e) => failed.lock().expect("failed-poisoned").push(format!(
                    "{} ({}): {}",
                    genome.gcf_id,
                    genome_path.display(),
                    e
                )),
            },
            _ => missing
                .lock()
                .expect("missing-poisoned")
                .push(genome.gcf_id.clone()),
        }
        pb.inc(1);
    });
    pb.finish();
    writer_thread.join().unwrap()?;

    report_missing_genomes(
        &missing.into_inner().expect("missing-poisoned"),
        output_file,
    )?;
    let failed = failed.into_inner().expect("failed-poisoned");
    if !failed.is_empty() {
        bail!(
            "{} genome(s) failed to digest:\n  {}",
            failed.len(),
            failed.join("\n  ")
        );
    }
    Ok(())
}

// ================== Low-memory streaming approach ==================
// Instead of loading all enzyme records into memory (~2+ GB), we stream
// from disk 2–3 times per taxonomy level. This trades I/O for memory,
// reducing peak usage by ~78%.
//
// Pass 1: Determine per-tag uniqueness (taxonomy interned to u32 indices)
// Pass 2: (only if remove_redundant) Find within-genome duplicate tags
// Pass 3: Write unique tags to compact database

fn build_database_for_level(
    enzyme_file: &Path,
    enzyme: &'static Enzyme,
    output_dir: &Path,
    level: TaxonomyLevel,
    genomes: &[GenomeRecord],
    remove_redundant: bool,
) -> Result<()> {
    // Build lookup tables: GCF ID → genome index, genome index → taxonomy index
    let gcf_to_idx: FxHashMap<&str, u32> = genomes
        .iter()
        .enumerate()
        .map(|(i, g)| (g.gcf_id.as_str(), i as u32))
        .collect();

    let mut taxonomy_to_idx: FxHashMap<String, u32> = FxHashMap::default();
    let mut gcf_tax: Vec<u32> = Vec::with_capacity(genomes.len());
    for genome in genomes {
        if level as usize > genome.taxonomy.len() {
            bail!("Taxonomy level index out of range");
        }
        let taxonomy_str = genome.taxonomy[0..level as usize].join("\t");
        let next_id = taxonomy_to_idx.len() as u32;
        let tax_idx = *taxonomy_to_idx.entry(taxonomy_str).or_insert(next_id);
        gcf_tax.push(tax_idx);
    }

    // ── Pass 1: determine per-tag uniqueness (stream from disk) ──
    // tag_status[hash] = taxonomy_idx   → tag belongs to exactly one taxon
    // tag_status[hash] = u32::MAX       → tag is shared across 2+ taxa
    tracing::info!("Step 1: Collecting tag taxonomy information ...");
    let mut tag_status: FxHashMap<Hash, u32> = FxHashMap::default();
    {
        let mut reader = io_utils::open_binary_reader(enzyme_file)?;
        let mut buf = String::with_capacity(256);
        while let Some(hash) = reader.next_record_reuse(&mut buf)? {
            let gcf_id = buf.split('|').next().unwrap_or("");
            if let Some(&gi) = gcf_to_idx.get(gcf_id) {
                let tax = gcf_tax[gi as usize];
                tag_status
                    .entry(hash)
                    .and_modify(|v| {
                        if *v != tax && *v != u32::MAX {
                            *v = u32::MAX;
                        }
                    })
                    .or_insert(tax);
            }
        }
    }

    // ── Pass 2 (only when remove_redundant): find within-genome duplicate tags ──
    // Only tracks tags already known to be unique to one taxon, keeping the sets small.
    let dup_set: FxHashSet<(u32, Hash)> = if remove_redundant {
        tracing::info!("Step 2: Checking within-genome tag redundancy ...");
        let mut seen: FxHashSet<(u32, Hash)> = FxHashSet::default();
        let mut dup: FxHashSet<(u32, Hash)> = FxHashSet::default();
        {
            let mut reader = io_utils::open_binary_reader(enzyme_file)?;
            let mut buf = String::with_capacity(256);
            while let Some(hash) = reader.next_record_reuse(&mut buf)? {
                // Skip tags already known to be shared across taxa
                if tag_status.get(&hash).map_or(true, |&v| v == u32::MAX) {
                    continue;
                }
                let gcf_id = buf.split('|').next().unwrap_or("");
                if let Some(&gi) = gcf_to_idx.get(gcf_id) {
                    let key = (gi, hash);
                    if !seen.insert(key) {
                        dup.insert(key);
                    }
                }
            }
        }
        // Release the larger `seen` set; keep only the much smaller `dup` set
        drop(seen);
        dup
    } else {
        FxHashSet::default()
    };

    // ── Pass 3: write unique tags to compact database ──
    let step = if remove_redundant { 3 } else { 2 };
    tracing::info!("Step {}: Writing unique tags to database ...", step);
    let output_path = output_dir.join(format!("{}.{}.iibdb", enzyme.name, level.name()));
    let file = File::create(&output_path)?;
    let buf_writer = BufWriter::with_capacity(io_utils::IO_BUFFER_SIZE, file);

    let gcf_ids: Vec<&str> = genomes.iter().map(|g| g.gcf_id.as_str()).collect();
    let mut compact_writer = io_utils::CompactDatabaseWriter::new(buf_writer, &gcf_ids)?;
    let mut unique_genome_count: FxHashSet<u32> = FxHashSet::default();

    {
        let mut reader = io_utils::open_binary_reader(enzyme_file)?;
        let mut buf = String::with_capacity(256);
        while let Some(hash) = reader.next_record_reuse(&mut buf)? {
            // Skip tags shared across taxa
            if tag_status.get(&hash).map_or(true, |&v| v == u32::MAX) {
                continue;
            }
            let gcf_id = buf.split('|').next().unwrap_or("");
            if let Some(&gi) = gcf_to_idx.get(gcf_id) {
                let dominated = remove_redundant && dup_set.contains(&(gi, hash));
                if !dominated {
                    unique_genome_count.insert(gi);
                    compact_writer.write_record(hash, gi)?;
                }
            }
        }
    }
    compact_writer.finish()?;

    tracing::info!("  Output database: {}", output_path.display());
    tracing::info!(
        "  Contains unique tags for {} genomes",
        unique_genome_count.len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    const BCGI_TAG: &str = "ACGTACGTAC" /* flank */ ;

    fn bcgi_site_seq() -> String {
        // [ACGT]{10}CGA[ACGT]{6}TGC[ACGT]{10} — one complete BcgI tag.
        format!("{}CGAACGTACTGC{}", BCGI_TAG, "TGCTGCTGCT")
    }

    #[test]
    fn digest_fails_loudly_on_unreadable_genome() {
        let tmp = std::env::temp_dir().join("f2qual_digest_corrupt_test");
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let good = tmp.join("good.fna");
        let mut f = File::create(&good).unwrap();
        writeln!(f, ">c1\n{}", bcgi_site_seq()).unwrap();
        drop(f);
        let bad = tmp.join("bad.fna");
        let mut f = File::create(&bad).unwrap();
        f.write_all(b"\x00\x01\x02 not a fasta").unwrap();
        drop(f);

        let genomes = vec![
            GenomeRecord {
                gcf_id: "GCF_good.1".into(),
                taxonomy: vec!["d__Bacteria".into()],
                genome_path: Some(good),
            },
            GenomeRecord {
                gcf_id: "GCF_bad.1".into(),
                taxonomy: vec!["d__Bacteria".into()],
                genome_path: Some(bad),
            },
        ];
        let enzyme = enzyme_by_name("BcgI").unwrap();
        let out = tmp.join("BcgI.enzyme.iibdb");
        let result = digest_genomes(&genomes, enzyme, &out);
        let err = result.expect_err("corrupt genome FASTA must not be silently digested as 0 tags");
        assert!(
            format!("{err}").contains("GCF_bad.1"),
            "error should name the genome: {err}"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn digest_reports_genomes_with_missing_paths() {
        let tmp = std::env::temp_dir().join("f2qual_digest_missing_test");
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let good = tmp.join("good.fna");
        let mut f = File::create(&good).unwrap();
        writeln!(f, ">c1\n{}", bcgi_site_seq()).unwrap();
        drop(f);

        let genomes = vec![
            GenomeRecord {
                gcf_id: "GCF_good.1".into(),
                taxonomy: vec!["d__Bacteria".into()],
                genome_path: Some(good),
            },
            GenomeRecord {
                gcf_id: "GCF_gone.1".into(),
                taxonomy: vec!["d__Bacteria".into()],
                genome_path: Some(tmp.join("gone.fna")),
            },
        ];
        let enzyme = enzyme_by_name("BcgI").unwrap();
        let out = tmp.join("BcgI.enzyme.iibdb");
        digest_genomes(&genomes, enzyme, &out).unwrap();

        let missing = tmp.join("missing_genomes.txt");
        assert!(missing.exists(), "missing_genomes.txt was not written");
        let content = std::fs::read_to_string(&missing).unwrap();
        assert!(content.contains("GCF_gone.1"));

        let _ = std::fs::remove_dir_all(&tmp);
    }
}
