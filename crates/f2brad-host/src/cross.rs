use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;

use anyhow::{anyhow, Context, Result};
use clap::Args;
use indicatif::{ParallelProgressIterator, ProgressStyle};
use needletail::parse_fastx_file;
use rayon::prelude::*;
use tracing;

use f2brad_core::enzymes::{enzyme_by_id, enzyme_by_name};
use f2brad_core::extract::Hash;

#[derive(Args, Debug)]
pub struct CrossArgs {
    /// Human tag TSV produced by `f2brad-host digest` (sites file)
    #[arg(short = 't', long = "human-tags", required = true)]
    pub human_tags: PathBuf,

    /// Microbial genome list TSV: species_name<TAB>genome_path
    #[arg(short = 'l', long = "genome-list", required = true)]
    pub genome_list: PathBuf,

    /// Enzyme name (e.g. BcgI, BsaXI, AlfI) or numeric ID (1–16)
    #[arg(short = 's', long = "site", required = true)]
    pub enzyme_site: String,

    /// Output directory
    #[arg(short = 'o', long = "output", required = true)]
    pub output_dir: PathBuf,

    /// Maximum Hamming distance to call a collision (default: 2)
    #[arg(long = "max-mismatch", default_value = "2")]
    pub max_mismatch: usize,

    /// Number of parallel threads
    #[arg(short = 'j', long = "threads", default_value = "4")]
    pub threads: usize,
}

#[derive(Debug, Clone)]
struct HumanTag {
    canonical: Vec<u8>,
    hash: Hash,
}

#[derive(Debug, Default, Clone)]
struct CollisionRecord {
    species: String,
    distance: usize,
    human_hash: Hash,
    microbe_canonical: Vec<u8>,
}

#[derive(Debug, Default, Clone)]
struct GenomeResult {
    total_tags: usize,
    /// Identity of unique microbial tags, stored as canonical hashes rather than
    /// sequences: at GTDB scale (~1e9 unique tags) a HashSet<Vec<u8>> costs tens
    /// of GB in heap overhead, while u64 costs ~8 B per entry. Hash collisions
    /// are negligible for this summary statistic (~0.03 expected at 1e9 tags).
    unique_tags: HashSet<Hash>,
    collisions: Vec<CollisionRecord>,
}

pub fn run(args: CrossArgs) -> Result<()> {
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global();

    let enzyme = if let Ok(site_num) = args.enzyme_site.parse::<u8>() {
        enzyme_by_id(site_num).ok_or_else(|| anyhow!("Invalid enzyme ID"))?
    } else {
        enzyme_by_name(&args.enzyme_site).ok_or_else(|| anyhow!("Invalid enzyme name"))?
    };

    std::fs::create_dir_all(&args.output_dir).with_context(|| {
        format!(
            "Failed to create output directory: {}",
            args.output_dir.display()
        )
    })?;

    tracing::info!("Loading human tags from {}", args.human_tags.display());
    let human_tags = load_human_tags(&args.human_tags)?;
    tracing::info!("Loaded {} human tags", human_tags.len());

    let max_mismatch = args.max_mismatch.clamp(1, 3);
    tracing::info!(
        "Building human tag index for Hamming distance <= {}",
        max_mismatch
    );
    let index = HumanTagIndex::new(&human_tags, max_mismatch);

    tracing::info!(
        "Reading microbial genome list from {}",
        args.genome_list.display()
    );
    let genomes = read_genome_list(&args.genome_list)?;
    tracing::info!("Loaded {} genome entries", genomes.len());

    // Process genomes in parallel. Each thread accumulates tags, collisions, and
    // per-genome unique tag sets; the reduce step merges them into global totals.
    let pb = indicatif::ProgressBar::new(genomes.len() as u64)
        .with_style(
            ProgressStyle::with_template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({per_sec}) {msg}")
                .unwrap()
                .progress_chars("#>-"),
        );
    pb.set_message("microbial genomes");
    let merged: GenomeResult = genomes
        .par_iter()
        .progress_with(pb)
        .fold(GenomeResult::default, |mut acc, (species, path)| {
            process_microbial_genome(species, path, &index, max_mismatch, enzyme, &mut acc);
            acc
        })
        .reduce(GenomeResult::default, |mut a, b| {
            a.total_tags += b.total_tags;
            a.unique_tags.extend(b.unique_tags);
            a.collisions.extend(b.collisions);
            a
        });

    // Aggregate collisions.
    let mut species_counts: HashMap<String, [usize; 4]> = HashMap::new();
    let mut human_mask: HashSet<Hash> = HashSet::new();
    let mut microbe_mask: HashSet<Vec<u8>> = HashSet::new();
    let collisions_path = args
        .output_dir
        .join(format!("collisions.{}.{}.tsv", enzyme.name, max_mismatch));
    {
        let file = File::create(&collisions_path).with_context(|| {
            format!(
                "Failed to create collisions file: {}",
                collisions_path.display()
            )
        })?;
        let mut writer = BufWriter::new(file);
        writeln!(writer, "human_hash\tspecies\tdistance\tmicrobe_canonical")?;
        for rec in &merged.collisions {
            human_mask.insert(rec.human_hash);
            microbe_mask.insert(rec.microbe_canonical.clone());
            let counts = species_counts.entry(rec.species.clone()).or_default();
            counts[rec.distance] += 1;
            writeln!(
                writer,
                "{:016x}\t{}\t{}\t{}",
                rec.human_hash,
                rec.species,
                rec.distance,
                String::from_utf8_lossy(&rec.microbe_canonical)
            )?;
        }
    }

    // Write species summary.
    let summary_path = args.output_dir.join(format!(
        "species_summary.{}.{}.tsv",
        enzyme.name, max_mismatch
    ));
    {
        let file = File::create(&summary_path).with_context(|| {
            format!("Failed to create summary file: {}", summary_path.display())
        })?;
        let mut writer = BufWriter::new(file);
        writeln!(
            writer,
            "species\tcollisions_0\tcollisions_1\tcollisions_2\tcollisions_total"
        )?;
        let mut species_vec: Vec<_> = species_counts.iter().collect();
        species_vec.sort_by(|a, b| {
            b.1[0..=max_mismatch]
                .iter()
                .sum::<usize>()
                .cmp(&a.1[0..=max_mismatch].iter().sum::<usize>())
        });
        for (species, counts) in species_vec {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}",
                species,
                counts[0],
                counts[1],
                counts[2],
                counts[0..=max_mismatch].iter().sum::<usize>()
            )?;
        }
    }

    // Write human masking list.
    let human_mask_path = args
        .output_dir
        .join(format!("human_mask.{}.{}.txt", enzyme.name, max_mismatch));
    {
        let file = File::create(&human_mask_path).with_context(|| {
            format!(
                "Failed to create human mask file: {}",
                human_mask_path.display()
            )
        })?;
        let mut writer = BufWriter::new(file);
        for hash in &human_mask {
            writeln!(writer, "{:016x}", hash)?;
        }
    }

    // Write microbial masking list (tags that should be excluded from the
    // microbial database because they are indistinguishable from human tags).
    let microbe_mask_path = args
        .output_dir
        .join(format!("microbe_mask.{}.{}.txt", enzyme.name, max_mismatch));
    {
        let file = File::create(&microbe_mask_path).with_context(|| {
            format!(
                "Failed to create microbe mask file: {}",
                microbe_mask_path.display()
            )
        })?;
        let mut writer = BufWriter::new(file);
        for canonical in &microbe_mask {
            writeln!(writer, "{}", String::from_utf8_lossy(canonical))?;
        }
    }

    // Write cross summary.
    let cross_summary_path = args.output_dir.join(format!(
        "cross_summary.{}.{}.txt",
        enzyme.name, max_mismatch
    ));
    {
        let file = File::create(&cross_summary_path).with_context(|| {
            format!(
                "Failed to create cross summary file: {}",
                cross_summary_path.display()
            )
        })?;
        let mut writer = BufWriter::new(file);
        writeln!(writer, "total_microbial_tags\t{}", merged.total_tags)?;
        writeln!(
            writer,
            "unique_microbial_tags\t{}",
            merged.unique_tags.len()
        )?;
        writeln!(writer, "unique_human_tags_masked\t{}", human_mask.len())?;
        writeln!(
            writer,
            "unique_microbial_tags_masked\t{}",
            microbe_mask.len()
        )?;
        let microbe_mask_fraction = if merged.unique_tags.is_empty() {
            0.0
        } else {
            microbe_mask.len() as f64 / merged.unique_tags.len() as f64
        };
        writeln!(
            writer,
            "microbial_mask_fraction\t{:.6}",
            microbe_mask_fraction
        )?;
    }

    tracing::info!(
        "Genomes: {} | total microbial tags: {} | unique microbial tags: {}",
        genomes.len(),
        merged.total_tags,
        merged.unique_tags.len()
    );
    tracing::info!(
        "Found {} colliding human tags and {} colliding microbial tags across {} species",
        human_mask.len(),
        microbe_mask.len(),
        species_counts.len()
    );
    tracing::info!(
        "Wrote {}, {}, {}, {}, {}",
        collisions_path.display(),
        summary_path.display(),
        human_mask_path.display(),
        microbe_mask_path.display(),
        cross_summary_path.display()
    );

    Ok(())
}

fn load_human_tags(path: &PathBuf) -> Result<Vec<HumanTag>> {
    let file = File::open(path)
        .with_context(|| format!("Failed to open human tags: {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut tags = Vec::new();
    for (i, line) in reader.lines().enumerate() {
        let line = line?;
        if i == 0 || line.is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 7 {
            continue;
        }
        let canonical = parts[4].as_bytes().to_vec();
        let hash = u64::from_str_radix(parts[5], 16)
            .with_context(|| format!("Invalid hash on line {}: {}", i + 1, parts[5]))?;
        tags.push(HumanTag { canonical, hash });
    }
    Ok(tags)
}

fn read_genome_list(path: &PathBuf) -> Result<Vec<(String, PathBuf)>> {
    let file = File::open(path)
        .with_context(|| format!("Failed to open genome list: {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut genomes = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 2 {
            continue;
        }
        let species = parts[0].to_string();
        let path = PathBuf::from(parts[1]);
        genomes.push((species, path));
    }
    Ok(genomes)
}

fn process_microbial_genome(
    species: &str,
    path: &PathBuf,
    index: &HumanTagIndex,
    max_mismatch: usize,
    enzyme: &f2brad_core::enzymes::Enzyme,
    out: &mut GenomeResult,
) {
    let mut reader = match parse_fastx_file(path) {
        Ok(r) => r,
        Err(e) => {
            tracing::warn!("Failed to open {}: {}", path.display(), e);
            return;
        }
    };

    while let Some(record) = reader.next() {
        let record = match record {
            Ok(r) => r,
            Err(e) => {
                tracing::warn!("Failed to read record from {}: {}", path.display(), e);
                continue;
            }
        };
        let seq = record.seq();
        let seq_bytes = seq.as_ref();
        let tags = enzyme.find_all_tags(seq_bytes);
        for (offset, len) in tags {
            let tag_seq = &seq_bytes[offset..offset + len];
            let canonical = canonicalize(tag_seq);
            out.total_tags += 1;
            out.unique_tags
                .insert(f2brad_core::extract::canonical_hash(&canonical));
            if let Some((distance, human_hash)) = index.find_collision(&canonical, max_mismatch) {
                out.collisions.push(CollisionRecord {
                    species: species.to_string(),
                    distance,
                    human_hash,
                    microbe_canonical: canonical,
                });
            }
        }
    }
}

fn canonicalize(seq: &[u8]) -> Vec<u8> {
    let fwd = seq.to_vec();
    let rc = reverse_complement(&fwd);
    if fwd <= rc {
        fwd
    } else {
        rc
    }
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            x => x,
        })
        .collect()
}

/// Index for finding human tags within a given Hamming distance of a query.
struct HumanTagIndex {
    /// tag length
    tag_len: usize,
    /// part size for pigeonhole
    part_size: usize,
    /// buckets[p][part_sequence] = list of human tag indices
    buckets: Vec<HashMap<Vec<u8>, Vec<usize>>>,
    /// canonical sequences
    canonical: Vec<Vec<u8>>,
    /// hashes
    hashes: Vec<Hash>,
}

impl HumanTagIndex {
    fn new(tags: &[HumanTag], max_mismatch: usize) -> Self {
        let tag_len = tags[0].canonical.len();
        let parts = max_mismatch + 1;
        let part_size = tag_len.div_ceil(parts);
        let mut buckets: Vec<HashMap<Vec<u8>, Vec<usize>>> = vec![HashMap::new(); parts];
        for (i, tag) in tags.iter().enumerate() {
            for (p, bucket) in buckets.iter_mut().enumerate() {
                let start = p * part_size;
                let end = ((p + 1) * part_size).min(tag_len);
                if start >= tag_len {
                    continue;
                }
                let part = tag.canonical[start..end].to_vec();
                bucket.entry(part).or_default().push(i);
            }
        }
        Self {
            tag_len,
            part_size,
            buckets,
            canonical: tags.iter().map(|t| t.canonical.clone()).collect(),
            hashes: tags.iter().map(|t| t.hash).collect(),
        }
    }

    /// Find the closest human tag within `max_mismatch` of `query`. Returns
    /// (distance, human_hash) for the first match found at the smallest
    /// distance. Exact matches are returned first.
    fn find_collision(&self, query: &[u8], max_mismatch: usize) -> Option<(usize, Hash)> {
        // Try exact match first.
        let parts = max_mismatch + 1;
        let mut candidates: Vec<usize> = Vec::new();
        for (p, bucket) in self.buckets.iter().enumerate().take(parts) {
            let start = p * self.part_size;
            let end = ((p + 1) * self.part_size).min(self.tag_len);
            if start >= self.tag_len {
                continue;
            }
            let part = &query[start..end];
            if let Some(idxs) = bucket.get(part) {
                candidates.extend(idxs.iter().copied());
            }
        }
        candidates.sort_unstable();
        candidates.dedup();

        // Check distances in ascending order to return the closest match.
        let mut best: Option<(usize, Hash)> = None;
        for &idx in &candidates {
            let dist = hamming_distance(query, &self.canonical[idx]);
            if dist <= max_mismatch && (best.is_none() || dist < best.unwrap().0) {
                best = Some((dist, self.hashes[idx]));
                if dist == 0 {
                    break;
                }
            }
        }
        best
    }
}

fn hamming_distance(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b.iter()).filter(|(x, y)| x != y).count()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write as IoWrite;

    fn bcgi_tag() -> Vec<u8> {
        // [ACGT]{10}CGA[ACGT]{6}TGC[ACGT]{10} — one complete 32 bp BcgI tag.
        b"ACGTACGTACCGAACGTACTGCTGCTGCTGCT".to_vec()
    }

    fn human_index(max_mismatch: usize) -> HumanTagIndex {
        // A human tag far from any test tag (all-C), so no collisions occur.
        let canonical = vec![b'C'; 32];
        let tag = HumanTag {
            hash: f2brad_core::extract::canonical_hash(&canonical),
            canonical,
        };
        HumanTagIndex::new(&[tag], max_mismatch)
    }

    #[test]
    fn microbial_unique_tags_dedup_by_hash_across_genomes() {
        let tmp = std::env::temp_dir().join("f2cross_dedup_test");
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        // Two genomes carrying the exact same tag twice each.
        let tag = bcgi_tag();
        for name in ["g1.fna", "g2.fna"] {
            let mut f = File::create(tmp.join(name)).unwrap();
            writeln!(
                f,
                ">c1\n{}{}",
                String::from_utf8_lossy(&tag),
                String::from_utf8_lossy(&tag)
            )
            .unwrap();
        }
        let enzyme = enzyme_by_name("BcgI").unwrap();
        let index = human_index(2);

        let mut acc = GenomeResult::default();
        for name in ["g1.fna", "g2.fna"] {
            let path = tmp.join(name);
            process_microbial_genome("sp", &path, &index, 2, enzyme, &mut acc);
        }

        assert_eq!(acc.total_tags, 4, "4 tag occurrences across 2 genomes");
        assert_eq!(
            acc.unique_tags.len(),
            1,
            "identical tags must dedup to 1 unique entry"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }
}
