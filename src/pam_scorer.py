IUPAC_BASES: dict[str, set[str]] = {
    "A": {"A"},
    "C": {"C"},
    "G": {"G"},
    "T": {"T"},
    "R": {"A", "G"},
    "Y": {"C", "T"},
    "S": {"G", "C"},
    "W": {"A", "T"},
    "K": {"G", "T"},
    "M": {"A", "C"},
    "B": {"C", "G", "T"},
    "D": {"A", "G", "T"},
    "H": {"A", "C", "T"},
    "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}

NUCLEASE_PROFILES: dict[str, dict[str, str]] = {
    "SpCas9": {"pam": "NGG", "orientation": "3prime"},
    "SaCas9": {"pam": "NNGRRT", "orientation": "3prime"},
    "Cas12a": {"pam": "TTTV", "orientation": "5prime"},
}


def matches_iupac_motif(sequence: str, motif: str) -> bool:
    """Checks whether a concrete DNA sequence satisfies an IUPAC degenerate PAM motif."""
    if len(sequence) != len(motif):
        return False
    return all(
        base in IUPAC_BASES.get(motif_char, set())
        for base, motif_char in zip(sequence.upper(), motif.upper())
    )


def evaluate_pam_and_score(
    genome_sequence: str,
    target_crispr: str,
    match_indices: list[int],
    pam_motif: str = "NGG",
    pam_orientation: str = "3prime",
) -> list[dict]:
    """
    Inspects flanking bases at each matched index for a valid CRISPR PAM
    (3'-downstream for Cas9 variants, 5'-upstream for Cas12a) and calculates
    an off-target cleavage risk score (0.0 to 1.0).
    """
    target_len = len(target_crispr)
    genome_len = len(genome_sequence)
    pam_len = len(pam_motif)
    scored_hits = []

    for idx in match_indices:
        window = genome_sequence[idx : idx + target_len]
        mismatches = sum(1 for a, b in zip(window, target_crispr) if a != b)

        if pam_orientation == "5prime":
            pam_start = idx - pam_len
            pam_end = idx
            flanking_pam = genome_sequence[pam_start:pam_end] if pam_start >= 0 else ""
        else:
            pam_start = idx + target_len
            pam_end = pam_start + pam_len
            flanking_pam = genome_sequence[pam_start:pam_end] if pam_end <= genome_len else ""

        has_valid_pam = matches_iupac_motif(flanking_pam, pam_motif)

        base_identity = max(0.0, (target_len - mismatches) / target_len)
        pam_multiplier = 1.0 if has_valid_pam else 0.25
        cleavage_score = round(base_identity * pam_multiplier, 4)

        if cleavage_score >= 0.85:
            risk_tier = "HIGH"
        elif cleavage_score >= 0.45:
            risk_tier = "MODERATE"
        else:
            risk_tier = "LOW"

        scored_hits.append({
            "index": idx,
            "matched_sequence": window,
            "mismatches": mismatches,
            "downstream_pam": flanking_pam or "NONE",
            "pam_motif": pam_motif,
            "valid_pam": has_valid_pam,
            "cleavage_score": cleavage_score,
            "risk_tier": risk_tier,
        })

    scored_hits.sort(key=lambda item: item["cleavage_score"], reverse=True)
    return scored_hits