from src.gpu_alignment import gpu_align
from src.pam_scorer import evaluate_pam_and_score, NUCLEASE_PROFILES

COMPLEMENT_TABLE = str.maketrans({
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
    "N": "N",
    "R": "Y",
    "Y": "R",
    "S": "S",
    "W": "W",
    "K": "M",
    "M": "K",
})


def reverse_complement(sequence: str) -> str:
    """Returns the 5' -> 3' reverse complement of a DNA sequence."""
    return sequence.upper().translate(COMPLEMENT_TABLE)[::-1]


def scan_both_strands(
    genome_sequence: str,
    target_crispr: str,
    max_mismatches: int = 1,
    nuclease: str = "SpCas9",
) -> dict:
    """
    Runs parallel CRISPR alignment and PAM scoring across both the forward (+)
    sense strand and the reverse-complement (-) antisense strand for a chosen nuclease.
    """
    profile = NUCLEASE_PROFILES.get(nuclease)
    if not profile:
        raise ValueError(f"Unsupported nuclease '{nuclease}'. Choose from: {', '.join(NUCLEASE_PROFILES)}")

    pam_motif = profile["pam"]
    pam_orientation = profile["orientation"]
    genome_len = len(genome_sequence)
    target_len = len(target_crispr)

    # 1. Forward (+) strand scan
    forward_indices = gpu_align(
        genome_sequence, target_crispr, max_mismatches=max_mismatches
    )
    forward_scored = evaluate_pam_and_score(
        genome_sequence,
        target_crispr,
        forward_indices,
        pam_motif=pam_motif,
        pam_orientation=pam_orientation,
    )
    for hit in forward_scored:
        hit["strand"] = "+"

    # 2. Reverse-complement (-) strand scan
    rev_comp_genome = reverse_complement(genome_sequence)
    rev_raw_indices = gpu_align(
        rev_comp_genome, target_crispr, max_mismatches=max_mismatches
    )
    rev_scored = evaluate_pam_and_score(
        rev_comp_genome,
        target_crispr,
        rev_raw_indices,
        pam_motif=pam_motif,
        pam_orientation=pam_orientation,
    )
    for hit in rev_scored:
        hit["forward_coordinate"] = genome_len - (hit["index"] + target_len)
        hit["strand"] = "-"

    combined_hits = sorted(
        forward_scored + rev_scored,
        key=lambda item: item["cleavage_score"],
        reverse=True,
    )

    return {
        "nuclease": nuclease,
        "pam_motif": pam_motif,
        "forward_match_count": len(forward_scored),
        "reverse_match_count": len(rev_scored),
        "total_match_count": len(combined_hits),
        "hits": combined_hits,
    }