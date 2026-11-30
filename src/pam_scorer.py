def evaluate_pam_and_score(
    genome_sequence: str,
    target_crispr: str,
    match_indices: list[int],
    pam_motif: str = "NGG",
) -> list[dict]:
    """
    Inspects the downstream flanking bases at each matched index for a valid
    CRISPR PAM sequence (default: 3'-NGG for SpCas9) and calculates an
    off-target cleavage risk score (0.0 to 1.0).
    """
    target_len = len(target_crispr)
    genome_len = len(genome_sequence)
    pam_len = len(pam_motif)
    scored_hits = []

    for idx in match_indices:
        window = genome_sequence[idx : idx + target_len]
        mismatches = sum(1 for a, b in zip(window, target_crispr) if a != b)

        # Extract downstream PAM sequence immediately following the guide match
        pam_start = idx + target_len
        pam_end = pam_start + pam_len
        flanking_pam = genome_sequence[pam_start:pam_end] if pam_end <= genome_len else ""

        has_valid_pam = False
        if len(flanking_pam) == pam_len:
            has_valid_pam = all(
                motif_char == "N" or motif_char == base
                for motif_char, base in zip(pam_motif.upper(), flanking_pam)
            )

        # Higher score = stronger cleavage likelihood (exact match + valid NGG PAM = 1.0)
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
            "valid_pam": has_valid_pam,
            "cleavage_score": cleavage_score,
            "risk_tier": risk_tier,
        })

    # Sort hits by highest cleavage score first
    scored_hits.sort(key=lambda item: item["cleavage_score"], reverse=True)
    return scored_hits