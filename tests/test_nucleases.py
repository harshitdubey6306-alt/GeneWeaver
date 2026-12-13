import pytest
from fastapi.testclient import TestClient
from api.main import app
from src.pam_scorer import matches_iupac_motif, evaluate_pam_and_score
from src.strand_scanner import scan_both_strands

client = TestClient(app)


def test_iupac_degenerate_pam_matching():
    """Verifies IUPAC motif matching for SaCas9 (NNGRRT) and Cas12a (TTTV)."""
    assert matches_iupac_motif("AAGAGT", "NNGRRT") is True
    assert matches_iupac_motif("AAGGGC", "NNGRRT") is False
    assert matches_iupac_motif("TTTA", "TTTV") is True
    assert matches_iupac_motif("TTTT", "TTTV") is False


def test_cas12a_5prime_upstream_pam_scoring():
    """Ensures Cas12a inspects the 5'-upstream flanking region for TTTV PAMs."""
    # 5'-TTTC upstream of guide CGATCGATCG
    genome = "AAAATTTCCGATCGATCGTTTT"
    hits = evaluate_pam_and_score(
        genome_sequence=genome,
        target_crispr="CGATCGATCG",
        match_indices=[8],
        pam_motif="TTTV",
        pam_orientation="5prime",
    )
    assert hits[0]["valid_pam"] is True
    assert hits[0]["downstream_pam"] == "TTTC"
    assert hits[0]["cleavage_score"] == 1.0
    assert hits[0]["risk_tier"] == "HIGH"


def test_sacas9_dual_strand_endpoint():
    """Tests POST /api/v1/align/dual-strand with SaCas9 (3'-NNGRRT) nuclease profile."""
    payload = {
        "genome_sequence": "AAAACGATCGATCGAAGAGTGGGG",
        "target_crispr": "CGATCGATCG",
        "nuclease": "SaCas9",
        "max_mismatches": 0,
    }
    response = client.post("/api/v1/align/dual-strand", json=payload)
    assert response.status_code == 200
    data = response.json()
    assert data["nuclease"] == "SaCas9"
    assert data["pam_motif"] == "NNGRRT"
    assert data["hits"][0]["valid_pam"] is True


def test_unsupported_nuclease_rejected():
    """Ensures invalid nuclease names raise ValueError / HTTP 422."""
    with pytest.raises(ValueError):
        scan_both_strands("AAAACGATCGATCGAGGTTTT", "CGATCGATCG", nuclease="Cas99")