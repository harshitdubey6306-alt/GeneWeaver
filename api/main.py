import time
from pathlib import Path
from fastapi import FastAPI, HTTPException, UploadFile, File, Form
from fastapi.responses import PlainTextResponse, FileResponse
from pydantic import BaseModel, Field
from src.gpu_utils import check_hardware_status
from src.gpu_alignment import gpu_align
from src.database import init_db, log_alignment_run, fetch_recent_runs
from src.validators import validate_alignment_inputs, SequenceValidationError, sanitize_sequence
from src.batch_processor import run_batch_alignment
from src.benchmark import run_benchmark
from src.pam_scorer import evaluate_pam_and_score
from src.strand_scanner import scan_both_strands
from src.exporter import compute_analytics_summary, export_runs_to_csv
from src.guide_designer import design_top_guides

app = FastAPI(
    title="GeneWeaver API",
    description="REST API for GPU-Accelerated CRISPR Sequence Alignment",
    version="1.2.0"
)


@app.on_event("startup")
def startup_event():
    """Ensures the SQLite database table is initialized when the API starts."""
    init_db()


class AlignmentRequest(BaseModel):
    genome_sequence: str = Field(..., min_length=1, description="Target DNA genome or FASTA text")
    target_crispr: str = Field(..., min_length=5, description="CRISPR guide sequence to search for")
    max_mismatches: int = Field(default=1, ge=0, le=5, description="Maximum allowed base mismatches")
    allow_ambiguous: bool = Field(default=False, description="Allow IUPAC ambiguous bases like N")
    nuclease: str = Field(default="SpCas9", description="CRISPR nuclease: SpCas9, SaCas9, or Cas12a")


class BatchAlignmentRequest(BaseModel):
    genome_sequence: str = Field(..., min_length=1, description="Target DNA genome or FASTA text")
    target_crisprs: list[str] = Field(..., min_length=1, max_length=50, description="List of CRISPR guides")
    max_mismatches: int = Field(default=1, ge=0, le=5, description="Maximum allowed base mismatches")
    allow_ambiguous: bool = Field(default=False, description="Allow IUPAC ambiguous bases like N")


class GuideDesignRequest(BaseModel):
    genome_sequence: str = Field(..., min_length=25, description="Target DNA region to design guides for")
    guide_length: int = Field(default=20, ge=15, le=25, description="Spacer length upstream of NGG PAM")
    top_k: int = Field(default=5, ge=1, le=20, description="Number of top-ranked guides to return")


@app.get("/", include_in_schema=False)
def serve_dashboard():
    """Serves the interactive GeneWeaver web console."""
    return FileResponse(Path("static/index.html"))


@app.get("/health")
def health_check():
    """Returns API health status and active compute backend (GPU or CPU)."""
    return {
        "status": "online",
        "hardware": check_hardware_status()
    }


@app.post("/api/v1/guides/design")
def recommend_crispr_guides(request: GuideDesignRequest):
    """Scans a target DNA sequence for NGG PAM sites and ranks candidate CRISPR guides."""
    try:
        clean_genome = sanitize_sequence(request.genome_sequence)
    except SequenceValidationError as exc:
        raise HTTPException(status_code=422, detail=str(exc))

    if len(clean_genome) < request.guide_length + 3:
        raise HTTPException(
            status_code=422,
            detail=f"Genome must be at least {request.guide_length + 3} bases long."
        )

    guides = design_top_guides(
        genome_sequence=clean_genome,
        guide_length=request.guide_length,
        top_k=request.top_k,
    )
    return {
        "genome_length": len(clean_genome),
        "candidates_returned": len(guides),
        "guides": guides,
    }


@app.post("/api/v1/align")
def submit_alignment(request: AlignmentRequest):
    """Validates genomic inputs, runs parallel alignment, logs metrics, and returns matches."""
    try:
        genome, target = validate_alignment_inputs(
            genome_sequence=request.genome_sequence,
            target_crispr=request.target_crispr,
            max_mismatches=request.max_mismatches,
            allow_ambiguous=request.allow_ambiguous
        )
    except SequenceValidationError as exc:
        raise HTTPException(status_code=422, detail=str(exc))

    hardware = check_hardware_status()
    start_time = time.perf_counter()
    matches = gpu_align(genome, target, max_mismatches=request.max_mismatches)
    elapsed_ms = (time.perf_counter() - start_time) * 1000

    scored_hits = evaluate_pam_and_score(genome, target, matches)

    run_id = log_alignment_run(
        target_crispr=target,
        genome_length=len(genome),
        max_mismatches=request.max_mismatches,
        backend=hardware["backend"],
        execution_ms=elapsed_ms,
        match_indices=matches
    )

    return {
        "run_id": run_id,
        "status": "completed",
        "backend": hardware["backend"],
        "execution_ms": round(elapsed_ms, 4),
        "match_count": len(matches),
        "match_indices": matches,
        "scored_hits": scored_hits,
    }


@app.post("/api/v1/align/dual-strand")
def submit_dual_strand_alignment(request: AlignmentRequest):
    """Scans both forward (+) and reverse-complement (-) DNA strands with PAM scoring."""
    try:
        genome, target = validate_alignment_inputs(
            genome_sequence=request.genome_sequence,
            target_crispr=request.target_crispr,
            max_mismatches=request.max_mismatches,
            allow_ambiguous=request.allow_ambiguous,
        )
    except SequenceValidationError as exc:
        raise HTTPException(status_code=422, detail=str(exc))

    hardware = check_hardware_status()
    start_time = time.perf_counter()
    try:
        scan_report = scan_both_strands(
            genome,
            target,
            max_mismatches=request.max_mismatches,
            nuclease=request.nuclease,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    elapsed_ms = (time.perf_counter() - start_time) * 1000

    all_indices = [hit["index"] for hit in scan_report["hits"]]
    run_id = log_alignment_run(
        target_crispr=target,
        genome_length=len(genome),
        max_mismatches=request.max_mismatches,
        backend=hardware["backend"],
        execution_ms=elapsed_ms,
        match_indices=all_indices,
    )

    return {
        "run_id": run_id,
        "status": "completed",
        "backend": hardware["backend"],
        "execution_ms": round(elapsed_ms, 4),
        **scan_report,
    }


@app.post("/api/v1/align/upload")
async def upload_fasta_alignment(
    fasta_file: UploadFile = File(..., description="FASTA (.fasta, .fa, .txt) genomic file"),
    target_crispr: str = Form(..., min_length=5, description="CRISPR guide sequence"),
    max_mismatches: int = Form(default=1, ge=0, le=5),
    allow_ambiguous: bool = Form(default=False),
):
    """Parses an uploaded FASTA file, runs parallel CRISPR alignment, and logs results."""
    allowed_extensions = (".fasta", ".fa", ".fna", ".txt")
    if not fasta_file.filename or not fasta_file.filename.lower().endswith(allowed_extensions):
        raise HTTPException(
            status_code=400,
            detail=f"Unsupported file format. Allowed extensions: {', '.join(allowed_extensions)}"
        )

    raw_bytes = await fasta_file.read()
    try:
        raw_text = raw_bytes.decode("utf-8")
    except UnicodeDecodeError:
        raise HTTPException(status_code=400, detail="Uploaded FASTA file must be valid UTF-8 text.")

    try:
        genome, target = validate_alignment_inputs(
            genome_sequence=raw_text,
            target_crispr=target_crispr,
            max_mismatches=max_mismatches,
            allow_ambiguous=allow_ambiguous,
        )
    except SequenceValidationError as exc:
        raise HTTPException(status_code=422, detail=str(exc))

    hardware = check_hardware_status()
    start_time = time.perf_counter()
    matches = gpu_align(genome, target, max_mismatches=max_mismatches)
    elapsed_ms = (time.perf_counter() - start_time) * 1000

    scored_hits = evaluate_pam_and_score(genome, target, matches)

    run_id = log_alignment_run(
        target_crispr=target,
        genome_length=len(genome),
        max_mismatches=max_mismatches,
        backend=hardware["backend"],
        execution_ms=elapsed_ms,
        match_indices=matches,
    )

    return {
        "run_id": run_id,
        "filename": fasta_file.filename,
        "status": "completed",
        "backend": hardware["backend"],
        "genome_length": len(genome),
        "execution_ms": round(elapsed_ms, 4),
        "match_count": len(matches),
        "match_indices": matches,
        "scored_hits": scored_hits,
    }


@app.post("/api/v1/align/batch")
def submit_batch_alignment(request: BatchAlignmentRequest):
    """Executes concurrent alignment across multiple CRISPR guide sequences."""
    try:
        return run_batch_alignment(
            genome_sequence=request.genome_sequence,
            target_crisprs=request.target_crisprs,
            max_mismatches=request.max_mismatches,
            allow_ambiguous=request.allow_ambiguous,
        )
    except SequenceValidationError as exc:
        raise HTTPException(status_code=422, detail=str(exc))


@app.get("/api/v1/history")
def get_alignment_history(limit: int = 10):
    """Fetches recent CRISPR alignment runs and timing metrics from the database."""
    if limit < 1 or limit > 100:
        raise HTTPException(status_code=400, detail="limit must be between 1 and 100.")
    return {"runs": fetch_recent_runs(limit=limit)}


@app.get("/api/v1/analytics")
def get_alignment_analytics(limit: int = 100):
    """Returns aggregated performance telemetry and match metrics across logged runs."""
    if limit < 1 or limit > 500:
        raise HTTPException(status_code=400, detail="limit must be between 1 and 500.")
    return compute_analytics_summary(limit=limit)


@app.get("/api/v1/export/csv", response_class=PlainTextResponse)
def download_alignment_csv(limit: int = 50):
    """Exports recent CRISPR alignment runs as a downloadable CSV report."""
    if limit < 1 or limit > 500:
        raise HTTPException(status_code=400, detail="limit must be between 1 and 500.")
    csv_data = export_runs_to_csv(limit=limit)
    return PlainTextResponse(
        content=csv_data,
        media_type="text/csv",
        headers={"Content-Disposition": "attachment; filename=geneweaver_alignments.csv"},
    )


@app.get("/api/v1/benchmark")
def get_performance_benchmark(max_size: int = 100_000):
    """Runs a live CPU vs. vectorized GPU/NumPy latency benchmark."""
    if max_size < 1_000 or max_size > 500_000:
        raise HTTPException(status_code=400, detail="max_size must be between 1,000 and 500,000.")
    sizes = [1_000, min(10_000, max_size), max_size]
    unique_sizes = sorted(set(sizes))
    return run_benchmark(genome_lengths=unique_sizes)