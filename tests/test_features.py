from src.pam_scorer import evaluate_pam_and_score
from src.strand_scanner import reverse_complement, scan_both_strands
from src.exporter import export_runs_to_csv


def test_pam_scoring_distinguishes_valid_ngg():
    """Verifies hits followed by an NGG PAM receive a 1.0 HIGH cleavage score."""
    # Guide: CGATCGATCG followed by AGG (valid NGG PAM) vs TTT (invalid PAM)
    genome = "AAAACGATCGATCGAGGTTTTCGATCGATCGTTTTT"
    hits = evaluate_pam_and_score(genome, "CGATCGATCG", [4, 21])

    assert hits[0]["index"] == 4
    assert hits[0]["valid_pam"] is True
    assert hits[0]["cleavage_score"] == 1.0
    assert hits[0]["risk_tier"] == "HIGH"

    assert hits[1]["index"] == 21
    assert hits[1]["valid_pam"] is False
    assert hits[1]["risk_tier"] == "LOW"


def test_reverse_complement_and_dual_strand_scan():
    """Ensures guides matching on the antisense (-) strand are detected."""
    # Reverse complement of 'CGATCGATCG' is 'CGATCGATCG' (palindromic); test non-palindromic guide
    guide = "AGCTTAGCTA"
    rev_comp = reverse_complement(guide)  # TAGCTAAGCT
    genome = f"TTTTT{rev_comp}GGGTAAAA"

    result = scan_both_strands(genome, guide, max_mismatches=0)
    assert result["reverse_match_count"] >= 1
    assert any(hit["strand"] == "-" for hit in result["hits"])


def test_csv_exporter_headers():
    """Verifies CSV export contains expected telemetry column headers."""
    csv_output = export_runs_to_csv(limit=5)
    first_line = csv_output.splitlines()[0]
    assert "target_crispr" in first_line
    assert "execution_ms" in first_line