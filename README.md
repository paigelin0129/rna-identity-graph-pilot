# RNA Identity Graph Pilot (Aim 1)

Deterministic, rule-based identity graph for 31 human sncRNA queries (`miRNA`, `tRF`, `piRNA`, `snoRNA`, `snRNA`, and parent `tRNA`) aligned to `GRCh38`.

## Quick Start

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 1. Verify Appendix B (31 Pilot queries + `T1'` / `T3'`)

```bash
python verify_appendix_b.py --strict
```

Expected: `33/33 PASS, 0 KNOWN_GAP, 0 FAIL`.

### 2. Run Unit & API Tests

```bash
pytest tests/test_pilot_v2.py
```

Expected: `8 passed`.

### 3. Launch the Local Web UI

```bash
uvicorn app:app --host 127.0.0.1 --port 8765
```

Then open http://127.0.0.1:8765 in your browser (linking rules page at http://127.0.0.1:8765/rules).

## Repository Contents

- `app.py` — FastAPI backend serving `/api/pilot/queries`, `/api/query/{query_id}`, `/`, and `/rules`
- `schema.sql` — 15-table SQLite schema enforcing sequence MD5, 0-based GRCh38 locus, and two-dimensional alias constraints
- `build_v2.py` & `run_pilot.py` — Offline deterministic ETL & graph builder (reads raw miRBase, GtRNAdb, MINTbase, piRBase, Rfam, HGNC, GENCODE, and RNAcentral r28 files)
- `verify_appendix_b.py` — Standalone Appendix B verification script
- `tests/test_pilot_v2.py` — Pytest suite
- `static/` — Frontend UI (`index.html`, `rules.html`, `app.js`, `styles.css`, `vendor/cytoscape.min.js`)
- `data/` — Pre-built `pilot_v2.sqlite`, exported TSVs (`nodes.tsv`, `aliases.tsv`, `edges.tsv`, `accessions.tsv`, `query_results.tsv`), and `validation_report.html`
