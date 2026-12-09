import re
from src.strand_scanner import scan_both_strands


def calculate_gc_content(sequence: str) -> float:
    """Calculates the percentage of G and C bases in a DNA string."""
    if not sequence:
        return 0.0
    gc_count = sum(1 for base in sequence.upper() if base in {"G", "C"})
    return round((gc_count / len(sequence)) * 100, 2)


def score_guide_candidate(guide: str, genome_sequence: str) -> dict:
    """
    Evaluates a 20-nt candidate spacer sequence for SpCas9 efficacy:
    - Optimal GC content (40% - 60%)
    - Absence of poly-T termination signals (TTTT) or 4+ homopolymer runs
    - Minimal off-target hits across both strands of the input genome
    """
    gc_pct = calculate_gc_content(guide)
    has_poly_t = "TTTT" in guide
    has_homopolymer = bool(re.search(r"(A{4,}|C{4,}|G{4,}|T{4,})", guide))

    # Base score starts at 100 and deducts penalties for suboptimal properties
    score = 100.0
    if gc_pct < 40.0 or gc_pct > 60.0:
        score -= abs(50.0 - gc_pct) * 1.2
    if has_poly_t:
        score -= 25.0
    elif has_homopolymer:
        score -= 10.0

    # Check specificity (subtract 1 for the on-target site itself)
    scan = scan_both_strands(genome_sequence, guide, max_mismatches=1)
    off_targets = max(0, scan["total_match_count"] - 1)
    score -= off_targets * 15.0

    final_score = round(max(0.0, min(100.0, score)), 2)

    return {
        "guide_sequence": guide,
        "gc_percent": gc_pct,
        "has_poly_t": has_poly_t,
        "off_target_count": off_targets,
        "design_score": final_score,
    }


def design_top_guides(
    genome_sequence: str,
    guide_length: int = 20,
    top_k: int = 5,
) -> list[dict]:
    """
    Scans the forward strand for all 3'-NGG PAM sites, extracts upstream
    candidate spacers, scores each for efficacy/specificity, and returns top_k.
    """
    seq = genome_sequence.upper()
    candidates = []
    seen = set()

    for pam_pos in range(guide_length, len(seq) - 2):
        pam = seq[pam_pos : pam_pos + 3]
        if pam[1:] == "GG":
            spacer = seq[pam_pos - guide_length : pam_pos]
            if spacer in seen or set(spacer) - {"A", "C", "G", "T"}:
                continue
            seen.add(spacer)

            metrics = score_guide_candidate(spacer, seq)
            metrics["cut_site_index"] = pam_pos - 3
            metrics["pam"] = pam
            candidates.append(metrics)

    candidates.sort(key=lambda item: item["design_score"], reverse=True)
    return candidates[:top_k]