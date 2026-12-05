import csv
import io
from src.database import fetch_recent_runs


def compute_analytics_summary(limit: int = 100) -> dict:
    """
    Aggregates execution telemetry and match statistics across logged
    CRISPR alignment runs in the SQLite database.
    """
    runs = fetch_recent_runs(limit=limit)
    if not runs:
        return {
            "total_runs": 0,
            "avg_execution_ms": 0.0,
            "total_matches_found": 0,
            "backend_breakdown": {},
        }

    total_runs = len(runs)
    avg_ms = sum(r["execution_ms"] for r in runs) / total_runs
    total_matches = sum(r["match_count"] for r in runs)

    backend_counts: dict[str, int] = {}
    for r in runs:
        backend = r["backend"]
        backend_counts[backend] = backend_counts.get(backend, 0) + 1

    return {
        "total_runs": total_runs,
        "avg_execution_ms": round(avg_ms, 4),
        "total_matches_found": total_matches,
        "backend_breakdown": backend_counts,
    }


def export_runs_to_csv(limit: int = 50) -> str:
    """Serializes recent alignment run records into an RFC-compliant CSV string."""
    runs = fetch_recent_runs(limit=limit)
    output = io.StringIO()
    fieldnames = [
        "id",
        "created_at",
        "target_crispr",
        "genome_length",
        "max_mismatches",
        "backend",
        "execution_ms",
        "match_count",
        "match_indices",
    ]
    writer = csv.DictWriter(output, fieldnames=fieldnames)
    writer.writeheader()
    for row in runs:
        writer.writerow({key: row.get(key, "") for key in fieldnames})

    return output.getvalue()