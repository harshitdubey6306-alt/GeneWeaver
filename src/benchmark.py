import random
import time
from src.cpu_alignment import naive_align
from src.gpu_alignment import gpu_align
from src.gpu_utils import check_hardware_status


def generate_synthetic_genome(length: int, seed: int = 42) -> str:
    """Generates a deterministic random DNA sequence of the given length."""
    rng = random.Random(seed)
    return "".join(rng.choices(["A", "C", "G", "T"], k=length))


def run_benchmark(
    genome_lengths: list[int] | None = None,
    target_crispr: str = "CGATCGATCGATCGATCGAT",
    max_mismatches: int = 1,
) -> dict:
    """
    Compares execution latency between the baseline naive CPU sliding window
    and the vectorized GPU/NumPy engine across scaling genome sizes.
    """
    if genome_lengths is None:
        genome_lengths = [10_000, 50_000, 150_000]

    hardware = check_hardware_status()
    comparisons = []

    for length in genome_lengths:
        genome = generate_synthetic_genome(length)

        # Time sequential CPU baseline
        cpu_start = time.perf_counter()
        cpu_hits = naive_align(genome, target_crispr, max_mismatches=max_mismatches)
        cpu_ms = (time.perf_counter() - cpu_start) * 1000

        # Time vectorized GPU/NumPy engine
        gpu_start = time.perf_counter()
        gpu_hits = gpu_align(genome, target_crispr, max_mismatches=max_mismatches)
        gpu_ms = (time.perf_counter() - gpu_start) * 1000

        speedup = round(cpu_ms / gpu_ms, 2) if gpu_ms > 0 else 0.0

        comparisons.append({
            "genome_length": length,
            "cpu_ms": round(cpu_ms, 4),
            "vectorized_ms": round(gpu_ms, 4),
            "speedup_factor": f"{speedup}x",
            "matches_verified": cpu_hits == gpu_hits,
            "match_count": len(gpu_hits),
        })

    return {
        "hardware": hardware,
        "target_crispr": target_crispr,
        "max_mismatches": max_mismatches,
        "benchmarks": comparisons,
    }


if __name__ == "__main__":
    report = run_benchmark()
    print(f"Backend: {report['hardware']['backend']}")
    for row in report["benchmarks"]:
        print(
            f"Length {row['genome_length']:>7} | CPU: {row['cpu_ms']:>8.2f} ms | "
            f"Vectorized: {row['vectorized_ms']:>6.2f} ms | Speedup: {row['speedup_factor']}"
        )