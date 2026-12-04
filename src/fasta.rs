use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use flate2::read::MultiGzDecoder;
use noodles::core::Region;
use noodles::fasta;

/// Indexed or in-memory FASTA reference reader backed by `noodles::fasta`.
///
/// When a `.fai` index exists alongside an uncompressed FASTA file, contigs are
/// queried on demand via `noodles::fasta::io::IndexedReader` so whole-genome
/// references (e.g. GRCh38) never need to be held in memory at once.
pub struct ReferenceFasta {
    backend: FastaBackend,
    contig_order: Vec<String>,
    contig_lengths: HashMap<String, u64>,
}

enum FastaBackend {
    Indexed {
        path: PathBuf,
        index: fasta::fai::Index,
    },
    InMemory {
        sequences: HashMap<String, Vec<u8>>,
    },
}

impl ReferenceFasta {
    /// Open a reference FASTA, automatically using `<path>.fai` when present
    /// for uncompressed FASTA files.
    pub fn open(path: &Path) -> Result<Self> {
        if !is_gzip_path(path) {
            let fai_path = PathBuf::from(format!("{}.fai", path.display()));
            if fai_path.is_file() {
                return Self::open_indexed(path, &fai_path);
            }
        }
        Self::open_in_memory(path)
    }

    fn open_indexed(fasta_path: &Path, fai_path: &Path) -> Result<Self> {
        let index = fasta::fai::fs::read(fai_path)
            .with_context(|| format!("reading FASTA index {}", fai_path.display()))?;
        let mut contig_order = Vec::new();
        let mut contig_lengths = HashMap::new();
        for record in index.as_ref() {
            let name = String::from_utf8_lossy(record.name().as_ref()).into_owned();
            contig_lengths.insert(name.clone(), record.length());
            contig_order.push(name);
        }
        if contig_lengths.is_empty() {
            bail!("no contigs found in {}", fai_path.display());
        }
        Ok(Self {
            backend: FastaBackend::Indexed {
                path: fasta_path.to_path_buf(),
                index,
            },
            contig_order,
            contig_lengths,
        })
    }

    fn open_in_memory(path: &Path) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("opening FASTA {}", path.display()))?;
        let reader: Box<dyn Read> = if is_gzip_path(path) {
            Box::new(MultiGzDecoder::new(file))
        } else {
            Box::new(file)
        };
        let mut fasta_reader = fasta::io::Reader::new(BufReader::with_capacity(256 * 1024, reader));
        let mut sequences = HashMap::new();
        let mut contig_order = Vec::new();
        let mut contig_lengths = HashMap::new();

        for result in fasta_reader.records() {
            let record =
                result.with_context(|| format!("reading FASTA record from {}", path.display()))?;
            let name = String::from_utf8_lossy(record.name()).into_owned();
            let seq: Vec<u8> = record
                .sequence()
                .as_ref()
                .iter()
                .map(u8::to_ascii_uppercase)
                .collect();
            contig_lengths.insert(name.clone(), seq.len() as u64);
            contig_order.push(name.clone());
            sequences.insert(name, seq);
        }

        if sequences.is_empty() {
            bail!("no reference sequences found in {}", path.display());
        }

        Ok(Self {
            backend: FastaBackend::InMemory { sequences },
            contig_order,
            contig_lengths,
        })
    }

    #[cfg(test)]
    pub fn from_map(sequences: HashMap<String, Vec<u8>>) -> Self {
        let mut contig_order: Vec<String> = sequences.keys().cloned().collect();
        contig_order.sort();
        let contig_lengths = sequences
            .iter()
            .map(|(k, v)| (k.clone(), v.len() as u64))
            .collect();
        Self {
            backend: FastaBackend::InMemory { sequences },
            contig_order,
            contig_lengths,
        }
    }

    pub fn has_contig(&self, contig: &str) -> bool {
        self.contig_lengths.contains_key(contig)
    }

    pub fn contig_length(&self, contig: &str) -> Option<u64> {
        self.contig_lengths.get(contig).copied()
    }

    pub fn contig_order(&self) -> &[String] {
        &self.contig_order
    }

    #[allow(dead_code)]
    pub fn is_indexed(&self) -> bool {
        matches!(self.backend, FastaBackend::Indexed { .. })
    }

    /// Fetch the uppercase sequence for a single contig. Thread-safe.
    pub fn fetch_contig(&self, contig: &str) -> Result<Vec<u8>> {
        match &self.backend {
            FastaBackend::InMemory { sequences } => sequences
                .get(contig)
                .cloned()
                .with_context(|| format!("reference is missing contig {contig}")),
            FastaBackend::Indexed { path, index } => {
                let file = File::open(path)
                    .with_context(|| format!("opening FASTA {}", path.display()))?;
                let mut reader = fasta::io::IndexedReader::new(
                    BufReader::with_capacity(256 * 1024, file),
                    index.clone(),
                );
                let region = Region::new(contig, ..);
                let record = reader.query(&region).with_context(|| {
                    format!("querying contig '{contig}' from {}", path.display())
                })?;
                Ok(record
                    .sequence()
                    .as_ref()
                    .iter()
                    .map(u8::to_ascii_uppercase)
                    .collect())
            }
        }
    }
}

pub fn is_gzip_path(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("gz") || e.eq_ignore_ascii_case("bgz"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn indexed_fasta_matches_in_memory_fasta() {
        let dir = std::env::temp_dir().join(format!(
            "happy_eval_fai_test_{}",
            std::process::id()
        ));
        let _ = std::fs::create_dir_all(&dir);
        let fa_path = dir.join("test.fa");
        let fai_path = dir.join("test.fa.fai");

        let fa_content = ">chr1 desc\nACGTacgtAC\nGT\n>chr2\nTTGGCC\n";
        std::fs::File::create(&fa_path)
            .unwrap()
            .write_all(fa_content.as_bytes())
            .unwrap();

        let in_mem = ReferenceFasta::open(&fa_path).unwrap();
        assert!(!in_mem.is_indexed());

        let chr1_offset = ">chr1 desc\n".len();
        let chr2_offset = chr1_offset + "ACGTacgtAC\nGT\n>chr2\n".len();
        let fai_content =
            format!("chr1\t12\t{chr1_offset}\t10\t11\nchr2\t6\t{chr2_offset}\t6\t7\n");
        std::fs::File::create(&fai_path)
            .unwrap()
            .write_all(fai_content.as_bytes())
            .unwrap();

        let indexed = ReferenceFasta::open(&fa_path).unwrap();
        assert!(indexed.is_indexed());
        assert_eq!(
            indexed.fetch_contig("chr1").unwrap(),
            b"ACGTACGTACGT".to_vec()
        );
        assert_eq!(indexed.fetch_contig("chr2").unwrap(), b"TTGGCC".to_vec());
        assert_eq!(
            indexed.fetch_contig("chr1").unwrap(),
            in_mem.fetch_contig("chr1").unwrap()
        );
        assert_eq!(
            indexed.fetch_contig("chr2").unwrap(),
            in_mem.fetch_contig("chr2").unwrap()
        );

        let _ = std::fs::remove_dir_all(&dir);
    }
}
