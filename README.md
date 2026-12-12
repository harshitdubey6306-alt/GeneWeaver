# GeneWeaver — GPU-Accelerated CRISPR Sequence Alignment & Guide Design Engine

GeneWeaver is a high-performance bioinformatics backend and interactive console built in Python that accelerates CRISPR-Cas9 guide RNA design, on-target alignment, and off-target searches across genomic sequences. By vectorizing sliding-window comparisons onto CUDA GPUs via **CuPy** (with automatic **NumPy** CPU fallback), GeneWeaver evaluates thousands of genomic positions in parallel, verifies SpCas9 `NGG` Protospacer Adjacent Motifs (PAMs), scans both forward (`+`) and reverse-complement (`-`) DNA strands, designs optimal guide RNAs, and logs execution telemetry to SQLite.

---

## Architecture & Repository Layout

```text
GeneWeaver/
├── .github/workflows/
│   └── ci.yml                # Automated GitHub Actions Pytest CI pipeline
├── api/
│   └── main.py               # FastAPI REST endpoints & web UI server
├── data/
│   └── sample_genome.fasta   # Sample FASTA genomic dataset for immediate testing
├── src/
│   ├── batch_processor.py    # Concurrent multi-guide alignment executor
│   ├── benchmark.py          # CPU vs. vectorized GPU/NumPy latency benchmarking utility
│   ├── cli.py                # Command-line interface for alignment, guide design & benchmarks
│   ├── cpu_alignment.py      # Sequential sliding-window baseline algorithm
│   ├── database.py           # SQLite schema & telemetry logging module
│   ├── exporter.py           # Aggregated analytics and CSV report generator
│   ├── gpu_alignment.py      # Chunked, memory-safe vectorized CuPy/NumPy alignment engine
│   ├── gpu_utils.py          # Hardware detection & automatic CUDA/CPU fallback wrapper
│   ├── guide_designer.py     # Automated SpCas9 guide RNA extractor & quality scorer
│   ├── pam_scorer.py         # SpCas9 NGG PAM verification & cleavage risk tiering
│   ├── sequence_parser.py    # FASTA file reader and metadata stripper
│   ├── strand_scanner.py     # Forward (+) & reverse-complement (-) double-helix scanner
│   └── validators.py         # Genomic & IUPAC nucleotide input sanitization
├── static/
│   └── index.html            # Interactive browser dashboard for alignment & guide design
├── tests/
│   ├── test_alignment.py     # Unit tests for engine parity and sequence validation
│   ├── test_api.py           # Integration tests for FastAPI REST endpoints
│   ├── test_features.py      # Unit tests for PAM scoring, strand scanning, and CSV export
│   └── test_guide_designer.py# Unit & API tests for automated guide RNA design
├── Dockerfile                # Production container specification
└── requirements.txt          # Project dependencies