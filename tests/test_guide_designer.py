from fastapi.testclient import TestClient
from api.main import app
from src.guide_designer import calculate_gc_content, score_guide_candidate, design_top_guides

client = TestClient(app)


def test_gc_content_calculation():
    """Verifies accurate GC percentage computation."""
    assert calculate_gc_content("GCGCATAT") == 50.0
    assert calculate_gc_content("GGGGCCCC") == 100.0
    assert calculate_gc_content("") == 0.0


def test_poly_t_penalty_in_guide_scoring():
    """Ensures guides containing TTTT termination signals receive a lower design score."""
    clean_guide = "ACGTCGTAGCATGCTAGCTA"  # 50% GC, no homopolymers
    poly_t_guide = "TTTTCGTAGCATGCTAGCTA"  # 40% GC, contains TTTT
    genome = f"GGGG{clean_guide}AGGCCCC{poly_t_guide}AGGTTTT"

    clean_score = score_guide_candidate(clean_guide, genome)["design_score"]
    poly_t_score = score_guide_candidate(poly_t_guide, genome)["design_score"]
    assert clean_score > poly_t_score


def test_design_top_guides_finds_ngg_candidates():
    """Verifies candidate spacers upstream of 3'-NGG PAMs are extracted and ranked."""
    genome = "AGCTTAGCTAGCTACGATCGATCGATCGATCGTAGCTAGCTAGAAAACGATCGATCGAGGTTTT"
    guides = design_top_guides(genome, guide_length=20, top_k=3)
    assert len(guides) >= 1
    assert guides[0]["pam"].endswith("GG")
    assert 0.0 <= guides[0]["design_score"] <= 100.0


def test_guide_design_api_endpoint():
    """Tests POST /api/v1/guides/design end-to-end."""
    payload = {
        "genome_sequence": "AGCTTAGCTAGCTACGATCGATCGATCGATCGTAGCTAGCTAGAAAACGATCGATCGAGGTTTT",
        "guide_length": 20,
        "top_k": 3,
    }
    response = client.post("/api/v1/guides/design", json=payload)
    assert response.status_code == 200
    data = response.json()
    assert data["candidates_returned"] >= 1
    assert "design_score" in data["guides"][0]