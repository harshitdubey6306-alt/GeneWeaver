import argparse
import json
import sys
import time
from src.sequence_parser import parse_fasta
from src.validators import validate_alignment_inputs, SequenceValidationError, sanitize_sequence
from src.gpu_utils import check_hardware_status
from src.strand_scanner import scan_both_strands
from src.database import log_alignment_run
from src.benchmark import run_benchmark
from src.guide_designer import design_top_guides
from src.pam_scorer import NUCLEASE_PROFILES


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="geneweaver",
        description="GeneWeaver CLI — GPU-Accelerated CRISPR Sequence Alignment Engine",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    # Subcommand 1: align
    align_cmd = subparsers.add_parser("align", help="Run dual-strand CRISPR alignment")
    group = align_cmd.add_mutually_exclusive_group(required=True)
    group.add_argument("-f", "--fasta", type=str, help="Path to input FASTA file")
    group.add_argument("-s", "--sequence", type=str, help="Raw target genome DNA string")

    align_cmd.add_argument("-g", "--guide", required=True, type=str, help="CRISPR guide sequence")
    align_cmd.add_argument("-m", "--mismatches", type=int, default=1, help="Max mismatches (default: 1)")
    align_cmd.add_argument(
        "-n",
        "--nuclease",
        type=str,
        default="SpCas9",
        choices=list(NUCLEASE_PROFILES.keys()),
        help="CRISPR nuclease PAM profile (default: SpCas9)",
    )
    align_cmd.add_argument("--json", action="store_true", help="Output raw JSON report")

    # Subcommand 2: design
    design_cmd = subparsers.add_parser("design", help="Recommend top SpCas9 guide RNAs for a target sequence")
    design_group = design_cmd.add_mutually_exclusive_group(required=True)
    design_group.add_argument("-f", "--fasta", type=str, help="Path to input FASTA file")
    design_group.add_argument("-s", "--sequence", type=str, help="Raw target genome DNA string")

    design_cmd.add_argument("-l", "--length", type=int, default=20, help="Guide spacer length (default: 20)")
    design_cmd.add_argument("-k", "--top-k", type=int, default=5, help="Number of top guides to return (default: 5)")
    design_cmd.add_argument("--json", action="store_true", help="Output raw JSON report")

    # Subcommand 3: benchmark
    bench_cmd = subparsers.add_parser("benchmark", help="Benchmark CPU vs. GPU/NumPy speed")
    bench_cmd.add_argument(
        "--sizes",
        nargs="+",
        type=int,
        default=[10_000, 50_000, 150_000],
        help="Genome lengths to benchmark",
    )

    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    if args.command == "benchmark":
        report = run_benchmark(genome_lengths=args.sizes)
        print(f"Active Backend: {report['hardware']['backend']}")
        for row in report["benchmarks"]:
            print(
                f"Length {row['genome_length']:>7} | CPU: {row['cpu_ms']:>8.2f} ms | "
                f"Vectorized: {row['vectorized_ms']:>6.2f} ms | Speedup: {row['speedup_factor']}"
            )
        return

    if args.command == "design":
        raw_genome = parse_fasta(args.fasta) if args.fasta else args.sequence
        if raw_genome.startswith("Error:"):
            print(raw_genome, file=sys.stderr)
            sys.exit(1)

        try:
            clean_genome = sanitize_sequence(raw_genome)
        except SequenceValidationError as exc:
            print(f"Validation Error: {exc}", file=sys.stderr)
            sys.exit(1)

        guides = design_top_guides(clean_genome, guide_length=args.length, top_k=args.top_k)
        if args.json:
            print(json.dumps({"genome_length": len(clean_genome), "guides": guides}, indent=2))
            return

        print(f"\n[GeneWeaver Guide Designer] Scanned {len(clean_genome)} bp | Top {len(guides)} SpCas9 Guides:\n")
        for idx, g in enumerate(guides, start=1):
            print(
                f"  #{idx} | Guide: {g['guide_sequence']} | PAM: {g['pam']} | "
                f"GC: {g['gc_percent']}% | Off-Targets: {g['off_target_count']} | Score: {g['design_score']}"
            )
        return

    if args.command == "align":
        raw_genome = parse_fasta(args.fasta) if args.fasta else args.sequence
        if raw_genome.startswith("Error:"):
            print(raw_genome, file=sys.stderr)
            sys.exit(1)

        try:
            genome, guide = validate_alignment_inputs(
                genome_sequence=raw_genome,
                target_crispr=args.guide,
                max_mismatches=args.mismatches,
            )
        except SequenceValidationError as exc:
            print(f"Validation Error: {exc}", file=sys.stderr)
            sys.exit(1)

        hardware = check_hardware_status()
        start_time = time.perf_counter()
        scan_result = scan_both_strands(
            genome,
            guide,
            max_mismatches=args.mismatches,
            nuclease=args.nuclease,
        )
        elapsed_ms = (time.perf_counter() - start_time) * 1000

        all_indices = [hit["index"] for hit in scan_result["hits"]]
        run_id = log_alignment_run(
            target_crispr=guide,
            genome_length=len(genome),
            max_mismatches=args.mismatches,
            backend=hardware["backend"],
            execution_ms=elapsed_ms,
            match_indices=all_indices,
        )

        if args.json:
            print(json.dumps({"run_id": run_id, "execution_ms": round(elapsed_ms, 4), **scan_result}, indent=2))
            return

        print(
            f"\n[GeneWeaver Run #{run_id}] Nuclease: {scan_result['nuclease']} ({scan_result['pam_motif']}) "
            f"| Backend: {hardware['backend']} | Time: {elapsed_ms:.2f} ms"
        )
        print(
            f"Matches Found: {scan_result['total_match_count']} "
            f"(+{scan_result['forward_match_count']} forward / -{scan_result['reverse_match_count']} reverse)\n"
        )
        for hit in scan_result["hits"]:
            print(
                f"  Strand {hit['strand']} | Index: {hit['index']:<6} | "
                f"Seq: {hit['matched_sequence']} | PAM: {hit['downstream_pam']} | "
                f"Score: {hit['cleavage_score']} ({hit['risk_tier']})"
            )


if __name__ == "__main__":
    main()