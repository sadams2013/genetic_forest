//! Streaming VCF loader.
//!
//! Two-pass strategy: pass 1 counts bi-allelic SNPs that survive MAF and
//! missingness filters; pass 2 allocates a `PackedStore` of exactly the right
//! size and fills it. At 100k × 1M this avoids reallocation on a ~25 GB
//! backing vector at the cost of one extra file traversal (small compared
//! with VCF parse time).
//!
//! Phase 2 scope:
//! - Bi-allelic SNP filter at load (REF length 1, exactly one ALT of length 1).
//! - MAF / missingness filters computed from pre-imputation call counts.
//! - `--encoding dominant`: any alt allele dose ≥ 1 → 1, else 0.
//! - `--missing drop | impute-major | impute-minor`.
//!
//! Not yet supported: additive / recessive encodings, dosage (`DS`) fields,
//! multi-allelic splitting. See PLAN "Open questions" for the deferral notes.

use crate::store::PackedStore;

use noodles_vcf as vcf;
use vcf::variant::record::samples::series::value::genotype::Phasing;
use vcf::variant::record::samples::series::Value as SeriesValue;
use vcf::variant::record::samples::Series as _;
use vcf::variant::record::AlternateBases as _;

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

#[derive(Debug, Clone, Copy)]
pub enum Encoding {
    Dominant,
}

#[derive(Debug, Clone, Copy)]
pub enum MissingHandling {
    Drop,
    ImputeMajor,
    ImputeMinor,
}

#[derive(Debug, Clone)]
pub struct VcfLoadParams {
    pub maf_floor: f64,
    pub missingness_ceiling: f64,
    pub encoding: Encoding,
    pub missing: MissingHandling,
}

impl Default for VcfLoadParams {
    fn default() -> Self {
        VcfLoadParams {
            maf_floor: 0.01,
            missingness_ceiling: 0.05,
            encoding: Encoding::Dominant,
            missing: MissingHandling::ImputeMajor,
        }
    }
}

pub struct VcfLoadResult {
    pub store: PackedStore,
    pub sample_ids: Vec<String>,
    pub variant_ids: Vec<String>,
}

/// Per-variant summary used to decide filter pass/fail and imputation direction.
#[derive(Debug, Clone, Copy)]
struct VariantSummary {
    /// Number of samples with at least one missing allele (counted as missing).
    n_missing: usize,
    /// Count of alt alleles among called samples (no missing alleles).
    alt_alleles: usize,
    /// Count of ref alleles among called samples (no missing alleles).
    ref_alleles: usize,
}

impl VariantSummary {
    /// Minor allele frequency over called samples. Returns 0 if no calls.
    fn maf(&self) -> f64 {
        let total_alleles = self.alt_alleles + self.ref_alleles;
        if total_alleles == 0 {
            return 0.0;
        }
        let minor = self.alt_alleles.min(self.ref_alleles) as f64;
        minor / total_alleles as f64
    }

    /// Major allele is REF iff ref_alleles > alt_alleles.
    fn major_is_ref(&self) -> bool {
        self.ref_alleles >= self.alt_alleles
    }
}

/// Load a VCF (plain or bgzf-compressed based on extension) into a `PackedStore`
/// of dominantly-encoded binary genotypes.
pub fn load_vcf(path: &str, params: &VcfLoadParams) -> Result<VcfLoadResult, String> {
    let sample_ids = read_sample_ids(path)?;
    let n_samples = sample_ids.len();
    if n_samples == 0 {
        return Err(format!("VCF {} has no samples in header", path));
    }

    eprintln!("VCF pass 1/2: filtering and counting survivors");
    let (n_survivors, _) = scan(path, n_samples, params, |_, _| {})?;
    eprintln!(
        "VCF pass 1/2: {} variants will be loaded (of all records scanned)",
        n_survivors
    );

    let mut store = PackedStore::zeros(n_samples, n_survivors);
    let mut variant_ids: Vec<String> = Vec::with_capacity(n_survivors);

    eprintln!("VCF pass 2/2: packing genotypes");
    let mut variant_ix = 0usize;
    scan(path, n_samples, params, |record_ctx, summary| {
        if variant_ix >= n_survivors {
            return;
        }
        write_variant(&mut store, variant_ix, n_samples, &record_ctx, &summary, params);
        variant_ids.push(record_ctx.id.clone());
        variant_ix += 1;
    })?;
    eprintln!("VCF pass 2/2: done, {} variants packed", variant_ix);

    Ok(VcfLoadResult {
        store,
        sample_ids,
        variant_ids,
    })
}

/// Data extracted from one passing record during a scan pass.
/// Owned so we can emit it from the scan callback without lifetime gymnastics.
struct RecordCtx {
    id: String,
    /// One entry per sample. `None` = missing, `Some(n)` = alt-allele dosage (0/1/2).
    alt_doses: Vec<Option<u8>>,
}

/// Walk the VCF once, applying filters, invoking `on_pass` for each surviving
/// record. Returns `(n_survivors, n_records_seen)`.
fn scan<F: FnMut(RecordCtx, VariantSummary)>(
    path: &str,
    n_samples: usize,
    params: &VcfLoadParams,
    mut on_pass: F,
) -> Result<(usize, usize), String> {
    let mut reader = open_vcf_reader(path)?;
    let header = reader
        .read_header()
        .map_err(|e| format!("reading VCF header from {}: {}", path, e))?;

    let mut n_survivors = 0usize;
    let mut n_records = 0usize;
    let mut record = vcf::Record::default();

    loop {
        let bytes_read = reader
            .read_record(&mut record)
            .map_err(|e| format!("reading VCF record in {}: {}", path, e))?;
        if bytes_read == 0 {
            break;
        }
        n_records += 1;

        if !is_biallelic_snp(&record) {
            continue;
        }

        let (alt_doses, summary) = summarize(&record, &header, n_samples)?;

        if params.missing == MissingHandling::Drop
            && summary.n_missing > 0
            && (summary.n_missing as f64 / n_samples as f64) > params.missingness_ceiling
        {
            continue;
        }
        // For drop-mode, the filter above is the authoritative call. For impute
        // modes we still enforce the ceiling so we don't impute wildly-missing
        // variants.
        if (summary.n_missing as f64 / n_samples as f64) > params.missingness_ceiling {
            continue;
        }

        if summary.maf() < params.maf_floor {
            continue;
        }

        let id = extract_variant_id(&record);
        on_pass(
            RecordCtx { id, alt_doses },
            summary,
        );
        n_survivors += 1;
    }

    Ok((n_survivors, n_records))
}

/// Open a VCF at `path`, auto-detecting bgzf compression by extension.
fn open_vcf_reader(
    path: &str,
) -> Result<vcf::io::Reader<Box<dyn BufRead>>, String> {
    let p = Path::new(path);
    let ext = p
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let file = File::open(path).map_err(|e| format!("opening {}: {}", path, e))?;
    let reader: Box<dyn BufRead> = if ext == "gz" || ext == "bgz" {
        Box::new(BufReader::new(noodles_bgzf::Reader::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    Ok(vcf::io::Reader::new(reader))
}

/// Read the sample-name list from a VCF header without consuming records.
fn read_sample_ids(path: &str) -> Result<Vec<String>, String> {
    let mut reader = open_vcf_reader(path)?;
    let header = reader
        .read_header()
        .map_err(|e| format!("reading VCF header from {}: {}", path, e))?;
    Ok(header.sample_names().iter().cloned().collect())
}

fn is_biallelic_snp(record: &vcf::Record) -> bool {
    let ref_bases = record.reference_bases();
    if ref_bases.len() != 1 {
        return false;
    }
    let alts = record.alternate_bases();
    let mut iter = alts.iter();
    let first = match iter.next() {
        Some(Ok(a)) => a,
        _ => return false,
    };
    if iter.next().is_some() {
        return false;
    }
    first.len() == 1
}

/// ID string for a variant: the VCF `ID` field if present and not `.`,
/// otherwise `CHROM:POS:REF:ALT`.
fn extract_variant_id(record: &vcf::Record) -> String {
    let ids_binding = record.ids();
    let id_str = ids_binding.as_ref().trim();
    if !id_str.is_empty() && id_str != "." {
        // VCF allows multiple IDs separated by `;`; keep the raw joined form.
        return id_str.to_string();
    }
    let chrom = record.reference_sequence_name();
    let pos = record
        .variant_start()
        .and_then(|p| p.ok())
        .map(|p| usize::from(p).to_string())
        .unwrap_or_else(|| "0".to_string());
    let ref_b = record.reference_bases();
    let alts_binding = record.alternate_bases();
    let alt_b = alts_binding
        .iter()
        .next()
        .and_then(|r| r.ok())
        .unwrap_or("");
    format!("{}:{}:{}:{}", chrom, pos, ref_b, alt_b)
}

/// Walk a bi-allelic SNP record, returning per-sample alt-allele dosage
/// (or `None` for missing) and an aggregate `VariantSummary`.
fn summarize(
    record: &vcf::Record,
    header: &vcf::Header,
    n_samples: usize,
) -> Result<(Vec<Option<u8>>, VariantSummary), String> {
    let mut doses: Vec<Option<u8>> = Vec::with_capacity(n_samples);
    let mut n_missing = 0usize;
    let mut alt_alleles = 0usize;
    let mut ref_alleles = 0usize;

    let samples = record.samples();
    // Find the GT series.
    let mut gt_series_opt = None;
    for series in samples.series() {
        let name = series
            .name(header)
            .map_err(|e| format!("reading series name: {}", e))?;
        if name == "GT" {
            gt_series_opt = Some(series);
            break;
        }
    }
    let Some(gt_series) = gt_series_opt else {
        return Err("VCF record is missing GT series".into());
    };

    for i in 0..n_samples {
        // `.get()` returns `Option<Option<io::Result<Value>>>`:
        //   outer None  = sample index out of range (shouldn't happen here)
        //   inner None  = explicit missing value for this sample
        //   Err         = parse error in the cell
        let val_opt: Option<SeriesValue> = match gt_series.get(header, i) {
            None => {
                return Err(format!("GT series truncated at sample {}", i));
            }
            Some(None) => None,
            Some(Some(Err(e))) => {
                return Err(format!("decoding GT for sample {}: {}", i, e));
            }
            Some(Some(Ok(v))) => Some(v),
        };

        let dose: Option<u8> = match val_opt {
            Some(SeriesValue::Genotype(gt)) => {
                let mut any_missing = false;
                let mut alt = 0u8;
                let mut ref_ct = 0u8;
                for allele_res in gt.iter() {
                    let (position, _phasing): (Option<usize>, Phasing) =
                        allele_res.map_err(|e| format!("decoding allele: {}", e))?;
                    match position {
                        None => { any_missing = true; }
                        Some(0) => { ref_ct += 1; }
                        Some(_) => { alt += 1; }
                    }
                }
                if any_missing {
                    None
                } else {
                    ref_alleles += ref_ct as usize;
                    alt_alleles += alt as usize;
                    Some(alt)
                }
            }
            _ => None,
        };
        if dose.is_none() {
            n_missing += 1;
        }
        doses.push(dose);
    }

    Ok((
        doses,
        VariantSummary { n_missing, alt_alleles, ref_alleles },
    ))
}

/// Write one variant's column into `store` at `variant_ix`, applying
/// encoding and missing-handling policy.
fn write_variant(
    store: &mut PackedStore,
    variant_ix: usize,
    n_samples: usize,
    ctx: &RecordCtx,
    summary: &VariantSummary,
    params: &VcfLoadParams,
) {
    for s in 0..n_samples {
        let dose = ctx.alt_doses[s];
        let resolved: Option<u8> = match (dose, params.missing) {
            (Some(d), _) => Some(d),
            (None, MissingHandling::Drop) => {
                // In drop-mode we already rejected high-missingness variants;
                // for low-missingness residual calls we still need a value.
                // Convention: impute to major allele.
                Some(if summary.major_is_ref() { 0 } else { 2 })
            }
            (None, MissingHandling::ImputeMajor) => {
                Some(if summary.major_is_ref() { 0 } else { 2 })
            }
            (None, MissingHandling::ImputeMinor) => {
                Some(if summary.major_is_ref() { 2 } else { 0 })
            }
        };
        let encoded = match params.encoding {
            Encoding::Dominant => if resolved.unwrap_or(0) >= 1 { 1 } else { 0 },
        };
        store.set(s, variant_ix, encoded);
    }
}

impl PartialEq for MissingHandling {
    fn eq(&self, other: &Self) -> bool {
        matches!(
            (self, other),
            (MissingHandling::Drop, MissingHandling::Drop)
                | (MissingHandling::ImputeMajor, MissingHandling::ImputeMajor)
                | (MissingHandling::ImputeMinor, MissingHandling::ImputeMinor)
        )
    }
}
