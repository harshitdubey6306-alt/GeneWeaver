# GeneWeaver — GPU-Accelerated CRISPR Sequence Alignment Engine

GeneWeaver is a high-performance bioinformatics backend built in Python that accelerates CRISPR-Cas9 guide RNA target and off-target searches across genomic sequences. By vectorizing sliding-window comparisons onto CUDA GPUs via **CuPy** (with seamless **NumPy** CPU fallback), GeneWeaver evaluates thousands of genomic positions in parallel, verifies SpCas9 `NGG` Protospacer Adjacent Motifs (PAMs), scans both forward (`+`) and reverse-complement (`-`) DNA strands, and logs execution telemetry to SQLite.

---

## Architecture & Repository Layout

```text
GeneWeaver/
├── api/
│   └── main.py               # FastAPI REST endpoints (single, batch, dual-strand, upload, export)
├── data/
│   └── sample_genome.fasta   # Sample FASTA genomic dataset for immediate testing
├── src/
│   ├── batch_processor.py    # Concurrent multi-guide alignment executor
│   ├── benchmark.py          # CPU vs. vectorized GPU/NumPy latency benchmarking utility
│   ├── cli.py                # Command-line interface for local FASTA/sequence alignment
│   ├── cpu_alignment.py      # Sequential sliding-window baseline algorithm
│   ├── database.py           # SQLite schema & telemetry logging module
│   ├── exporter.py           # Aggregated analytics and CSV report generator
│   ├── gpu_alignment.py      # Chunked, memory-safe vectorized CuPy/NumPy alignment engine
│   ├── gpu_utils.py          # Hardware detection & automatic CUDA/CPU fallback wrapper
│   ├── pam_scorer.py         # SpCas9 NGG PAM verification & cleavage risk tiering
│   ├── sequence_parser.py    # FASTA file reader and metadata stripper
│   ├── strand_scanner.py     # Forward (+) & reverse-complement (-) double-helix scanner
│   └── validators.py         # Genomic & IUPAC nucleotide input sanitization
├── tests/
│   ├── test_alignment.py     # Unit tests for engine parity and sequence validation
│   ├── test_api.py           # Integration tests for FastAPI REST endpoints
│   └── test_features.py      # Unit tests for PAM scoring, strand scanning, and CSV export
└── requirements.txt          # Project dependencies