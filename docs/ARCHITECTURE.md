# `easymsa-mcp` Holistic Repository Architecture & Engineering Design

## 1. Positioning & Core Design Principles

`easymsa-mcp` bridges a critical gap in current bioinformatics AI agent tooling:
1. **Existing MSA Skills** (e.g., `GPTomics/bioSkills`) provide static CLI instructions for `MAFFT`/`MUSCLE5` requiring local Bioconda installation and lack routing for massive nucleotide cohorts ($10^4\text{--}10^6$ viral genomes or $>100\text{ kb}$ organellar genomes).
2. **Existing Bio-MCPs** (e.g., `bio-mcp`, `BioContextAI`) cover BLAST, SeqKit, and literature search, but lack an end-to-end **multiple sequence alignment + realignment + billion-cell interactive visualization** MCP server.

### Five Architectural Guardrails
1. **Path-In, Path-Out, Summary-Only Context Safety**: Never return raw multi-megabyte FASTA sequences in MCP tool responses or tell the LLM to `cat`/`read_file` large FASTA inputs. Every tool reads from disk (plain, compressed or in ZIP/tar archives) and writes outputs + JSON reproducibility summaries to disk.
2. **Hybrid Cloud + Local Execution (`easymsa_cloud` | `local` | `auto`)**:
   - **Cloud (`https://easymsa.cn`)**: Opt-in zero-install engine for public/non-confidential DNA/RNA datasets; automatically stream-compresses plain FASTA into `.fasta.gz` prior to upload (shrinking redundant cohorts $3\times\text{--}13\times$).
   - **Local CLI**: Used automatically for **protein (`AA`) sequences**, explicit offline/confidential datasets (`privacy="local_only"`), or when user-requested local tools (`mafft`, `muscle`, `clustalo`, `halign`, `fmalign2`, `minipoa`, `realign_n`) are preferred and present on `PATH`.
3. **One-Time User Execution Preference & Persistent Memory (`~/.easymsa-mcp/config.json`)**:
   - **First-Use Choice**: Before the first alignment or realignment run (`run_msa` / `refine_alignment`), if the user has not yet chosen a default execution backend (neither saved in `~/.easymsa-mcp/config.json` nor explicitly set via `EASYMSA_DEFAULT_BACKEND`), the system **must ask the user once** to choose their preferred default backend (`easymsa_cloud` for zero-install cloud execution on `https://easymsa.cn`, or `local` for offline local CLI tools).
   - **Programmatic Gate + Persistence**: When unconfigured, `run_msa` / `refine_alignment` returns a structured `{"status": "preference_required", ...}` response without uploading data. Once the user answers, the agent calls `configure_backend_preference(default_backend="easymsa_cloud" | "local")`, which persists `{ "default_backend": "...", "configured_at": "..." }` to `~/.easymsa-mcp/config.json` (overridable via `EASYMSA_CONFIG_PATH`).
   - **Never Re-Prompt**: All subsequent runs automatically resolve `backend="auto"` using the user's persisted `default_backend` **without asking again** (note: if `default_backend == "easymsa_cloud"` and a dataset is detected as **protein (`AA`)**, it transparently falls back to an available local protein aligner or reports which local binary to install, because `easymsa.cn` cloud is nucleotide-specialized). Users can change their saved preference at any time via `configure_backend_preference` or `easymsa-mcp config --default-backend ...`.
4. **Asynchronous State-Machine Resilience**: Large alignments can run up to 30 minutes (`1,800 s` server limit). Every cloud submission persists `{jobId, token, statusUrl, resultUrl, viewerUrl, expiresAt}` to `<output_dir>/easymsa_job.json` so interrupted sessions resume polling cleanly without duplicate resubmission.
5. **Progressive Disclosure Skill Layout**: `skills/multiple-sequence-alignment/SKILL.md` stays concise (~180 lines), offloading exhaustive parameter tables, API codes, and edge-case troubleshooting to `references/*.md` and providing a zero-dependency `scripts/fasta_qc.py` fallback when users install only the Skill folder without the MCP server.

---

## 2. Complete Repository Directory Layout

```text
easymsa-mcp/
├── README.md                                  # Quickstart (MCP + Skill + Plugin + CLI)
├── LICENSE                                    # MIT License
├── pyproject.toml                             # PyPI package (`uvx easymsa-mcp`)
├── plugin.json                                # Antigravity Plugin manifest
├── .claude-plugin/
│   └── plugin.json                            # Claude Code Plugin manifest
├── mcp_config.json                            # Bundled Stdio MCP configuration
├── server.json                                # Official MCP Registry (`cn.easymsa/easymsa-mcp`)
├── assets/
│   └── logo.svg                               # 128x128 high-contrast square plugin icon
├── docs/
│   └── ARCHITECTURE.md                        # Full system design & contracts (this file)
│
├── src/easymsa_mcp/                           # Python package (`mcp` + `httpx` + `pydantic`)
│   ├── __init__.py                            # Package version
│   ├── cli.py                                 # Entrypoint: `easymsa-mcp` (stdio / streamable-http / cli subcommands)
│   ├── server.py                              # SDK 2 MCPServer or SDK 1 FastMCP registering 7 tools
│   ├── config.py                              # Env/config (`EASYMSA_API_BASE_URL`, timeouts, local bin overrides)
│   ├── models.py                              # Pydantic v2 input/output schemas for deterministic JSON contracts
│   ├── fasta_stream.py                        # Streaming reader/writer (.fasta, .gz, .xz, .bz2, .zip)
│   ├── qc_router.py                           # Alphabet detection, length/k-mer/identity stats, orientation check, algorithm router
│   ├── cloud_client.py                        # EasyMSA HTTP v1 client (`/api/jobs`, `/api/realign/jobs`, `.fasta.gz` download, HashRouter URLs)
│   ├── local_runner.py                        # Local binary discovery & execution (`halign`, `fmalign2`, `minipoa`, `mafft`, `muscle`, `clustalo`, `realign_n`)
│   ├── alignment_stats.py                     # Post-MSA metrics (columns, gap fraction, entropy/conservation, outlier rows, submatrix slicer)
│   └── bundle.py                              # Reproducibility bundle writer (`alignment_report.json`, `easymsa_job.json`, `reproduce.sh`)
│
├── skills/multiple-sequence-alignment/        # Portable Agent Skill (`npx skills add malabz/easymsa-mcp`)
│   ├── SKILL.md                               # Main instruction file (~180 lines; bilingual trigger + EDAM metadata + 5-step SOP + Gotchas)
│   ├── usage-guide.md                         # Human-readable guide & prompt cookbook
│   ├── references/
│   │   ├── algorithm-selection.md             # Nucleotide + protein + codon-aware decision matrix & failure modes
│   │   ├── easymsa-cloud-protocol.md          # EasyMSA cloud states, trial limits, 7-day retention & viewer URLs
│   │   └── troubleshooting.md                 # Reverse-complement contamination, flank-poisoned guide trees, OOM & frameshifts
│   ├── scripts/
│   │   └── fasta_qc.py                        # Standalone stdlib-only Python QC & routing script (works even without MCP installed)
│   └── assets/
│       └── demo_viral_nt.fasta                # Synthetic homologous nucleotide demo dataset (for `--demo` & CI smoke tests)
│
└── tests/
    ├── test_fasta_qc_and_router.py            # Alphabet detection, reverse-complement warning, routing rules
    ├── test_cloud_client.py                   # Mocked EasyMSA API lifecycle (202 submit -> poll -> summary -> .fasta.gz download -> HashRouter URLs)
    ├── test_local_runner.py                   # CLI flag generation & tool discovery fallback
    ├── test_alignment_stats.py                # Post-alignment conservation, gap stats, outlier detection & slicing
    └── test_mcp_server_and_skill.py                     # Validates SKILL.md frontmatter, line count (140 to 200 lines), and relative links
```

---

## 3. MCP Server Tool Suite (7 High-Cohesion Tools)

All tool names are action-oriented, accept local file paths, and return structured JSON dicts:

### Tool 0: `configure_backend_preference`
- **Purpose**: Read or persist the user's one-time default backend choice (`"easymsa_cloud"` or `"local"`) in `~/.easymsa-mcp/config.json` (or `EASYMSA_CONFIG_PATH`) so the user is asked **once** before first use and never prompted again on future runs.
- **Inputs**: `default_backend: Literal["easymsa_cloud", "local"] | None = None`, `reset: bool = False`
- **Returns**: `{"configured": bool, "default_backend": str | None, "config_path": str, "configured_at": str | None}`

### Tool 1: `inspect_fasta`
- **Purpose**: Pre-alignment health check and data-driven method recommendation without loading sequences into LLM context.
- **Inputs**: `input_path: str`, `sample_pairs: int = 200`
- **Computes (streaming $O(1)$ memory)**:
  - Alphabet (`dna`, `rna`, `protein`, `mixed_or_invalid`), sequence count $N$, length stats (`min`, `p25`, `median`, `mean`, `p75`, `max`, `stdev`), GC/ambiguous base fraction, duplicate IDs, already-aligned check.
  - Sampled $k$-mer diversity & reference-relative Jaccard similarity + **strand-orientation check** (flags sequences likely reverse-complemented relative to the cohort reference!).
  - Local CLI inventory (`which` check for `halign`, `fmalign2`, `minipoa`, `mafft`, `muscle`, `clustalo`, `realign_n`).
- **Returns**: `FastaInspectionReport` including `recommended_backend` (`easymsa_cloud` vs `local`), `recommended_method` (`auto` / `halign3` / `fmalign2_mafft` / `minipoa` / `mafft` / `muscle`), rationale, estimated scale tier, and actionable warnings (e.g., *"3 sampled sequences appear reverse-complemented"*, *"Coding CDS detected: ask user if codon-aware dN/dS alignment is needed"*).

### Tool 2: `run_msa`
- **Purpose**: Unified entry point to submit or execute multiple sequence alignment.
- **Inputs**:
  - `input_path: str`
  - `output_dir: str`
  - `backend: Literal["auto", "easymsa_cloud", "local"] = "auto"`
  - `method: Literal["auto", "halign", "halign3", "fmalign2_mafft", "minipoa", "mafft", "muscle", "clustalo"] = "auto"`
  - `realign_enabled: bool = False`
  - `realign_pattern: Literal["local_then_global", "global_then_local"] = "local_then_global"` (maps to `1` or `2` on EasyMSA API)
  - `threads: int | None = None`
  - `wait: bool = True`
  - `max_wait_seconds: float = 120` (if cloud job takes longer than `max_wait_seconds`, cleanly returns `status="running"` + saved `easymsa_job.json` + resumable URLs instead of timing out!)
- **Cloud Optimization**: If `input_path` is uncompressed `.fasta`/`.fa` $> 32\text{ KiB}$, `cloud_client` transparently streams it into a temporary `.fasta.gz` upload stream before calling `POST /api/jobs`.
- **Returns**: Execution status (`completed` | `queued` | `running` | `failed` | `expired` | `error` | `preference_required`), local artifact paths (`aligned.fasta.gz` / `aligned.fasta`, `alignment_report.json`, `easymsa_job.json`), resolved algorithm, and EasyMSA web links:
  - `status_page_url`: `https://easymsa.cn/#/job/{jobId}?token={token}`
  - `result_page_url`: `https://easymsa.cn/#/results/{jobId}?token={token}&stage=final`
  - `viewer_url`: `https://easymsa.cn/#/results/{jobId}?token={token}&stage=final&tab=alignment`

### Tool 3: `get_msa_job`
- **Purpose**: Poll or resume an asynchronous EasyMSA cloud job (by `job_dir` containing `easymsa_job.json`, or explicit `job_id` + `token`) and download artifacts once `status == "completed"`.
- **Inputs**: `output_dir: str`, `job_id: str | None = None`, `token: str | None = None`, `stage: Literal["final", "initial", "refined"] = "final"`, `decompress_fasta: bool = True`, `wait_seconds: float = 30`
- **Endpoints Used**:
  - `GET /api/jobs/{job_id}?token={token}`
  - `GET /api/jobs/{job_id}/results/summary?token={token}&stage={stage}`
  - `GET /api/jobs/{job_id}/download/alignment/gz?token={token}&stage={stage}`
  - On failure: automatically fetches `GET /api/jobs/{job_id}/preprocess/result?token={token}` for structured QC diagnostics.

### Tool 4: `refine_alignment`
- **Purpose**: Post-alignment refinement of an existing nucleotide alignment via **ReAlign-N** (`POST /api/realign/jobs` in cloud mode or local `realign_n` binary).
- **Pre-flight Guardrails**: Validates EasyMSA's exact ReAlign-N trial constraints locally *before* network upload ($\le 2{,}000$ sequences, $\le 30{,}000$ columns, $\le 1{,}000{,}000$ aligned cells, strict `ACGTU-` alphabet, unique IDs) and returns clear guidance if out of bounds.

### Tool 5: `summarize_alignment`
- **Purpose**: Fast post-alignment validation & quality audit on any local aligned FASTA (`.fasta` / `.fasta.gz`).
- **Computes**: Sequence count $N$, column count $L$, overall gap percentage, per-row gap distribution, all-gap / $>50\%$-gap column counts, Shannon entropy conservation summary, and **outlier sequence detection** (sequences with anomalous gap fraction or suspicious low identity against consensus).

### Tool 6: `extract_subalignment`
- **Purpose**: Slice a massive alignment by sequence ID list/regex and/or 1-based column interval `[start_col, end_col]` (or reference sequence coordinates!) into a new FASTA file, optionally returning a compact preview ($\le 25$ rows $\times 120$ cols) when small enough.

---

## 4. Production EasyMSA API Alignment Matrix

Every cloud call strictly adheres to the verified `easymsa-server` (`http-v1`) and frontend HashRouter contracts:

| Capability | Verified EasyMSA Production Contract |
| :--- | :--- |
| **Health & Tool Probe** | `GET /api/health`, `GET /api/health/queue`, `GET /api/health/tools` |
| **Submit Alignment** | `POST /api/jobs` (`multipart/form-data`: `job_name`, `input_file`, `preprocess_mode` in `{audit, filter}`, `preprocess_strictness` in `{strict, normal, lenient}`, `algorithm` in `{auto, halign3, fmalign2_mafft, minipoa, mafft}`, `algorithm_params` JSON, `realign_enabled`, `realign_pattern` in `{1, 2}`) |
| **Submit Standalone ReAlign-N** | `POST /api/realign/jobs` (`input_file`, `job_name`, `realign_pattern` in `{1, 2}`) |
| **Poll Status** | `GET /api/jobs/{job_id}?token={token}` (HTTP 200 even when worker `status=="failed"`; inspect `failure` object; `410 JOB_EXPIRED` after 7-day retention) |
| **Fetch Structured Summary** | `GET /api/jobs/{job_id}/results/summary?token={token}&stage={final\|initial\|refined}` |
| **Download Compressed FASTA** | `GET /api/jobs/{job_id}/download/alignment/gz?token={token}&stage={stage}` (or `gz.xz` / `/download` zip) |
| **Direct Interactive Viewer Link** | `https://easymsa.cn/#/results/{url_encoded_job_id}?token={url_encoded_token}&stage={stage}&tab=alignment` |

---

## 5. Agent Skill Architecture (`skills/multiple-sequence-alignment/`)

Synthesizing the strongest patterns from `GPTomics/bioSkills`, `ssinder/hdock`, `K-Dense-AI/phylogenetics`, and `ClawBio`:

1. **`SKILL.md` (~180 lines, token-lean)**:
   - **Frontmatter**: `name: multiple-sequence-alignment`, bilingual trigger `description` ("Use when aligning three or more homologous DNA, RNA, or protein sequences... 用于多序列比对..."), `license: MIT`, `metadata` with EDAM ontology (`topic_0182`, `operation_0492`, `format_1929`).
   - **Trigger & Anti-Trigger (`When to Use` vs `When NOT to Use`)**: Explicitly routes read-to-reference mapping (`BWA`/`minimap2`/`STAR`), database homology search (`BLAST`/`MMseqs2`), and below-twilight-zone (`<20%` protein identity → `Foldseek`/`Foldmason`) away from sequence MSA; flags coding `dN/dS` inputs for codon-aware alignment (`PAL2NAL`/`MACSE`).
   - **5-Step Standard Operating Procedure**:
     1. **Inspect & Gate** (`inspect_fasta` or `scripts/fasta_qc.py` — check alphabet, scale, orientation, duplicates, privacy).
     2. **Route Backend & Method** (Decision tree: nucleotide cohorts $\to$ EasyMSA `auto` [HAlign for $N \ge 10{,}000$ or ultra-large close cohorts, FMAlign2 for ultralong genomes/plastomes, minipoa/MAFFT for smaller/divergent sets]; protein/confidential $\to$ local `MAFFT L-INS-i` / `MUSCLE5`).
     3. **Execute & Persist Credentials** (`run_msa` / `get_msa_job`; save `easymsa_job.json`; handle async polling gracefully).
     4. **Optional Refinement** (`refine_alignment` via `ReAlign-N` when nucleotide cohort fits trial bounds and exhibits local gap-shift artifacts).
     5. **Validate & Hand Off** (`summarize_alignment`; inspect gap distribution & outlier sequences; provide direct EasyMSA interactive viewer URL + downstream `ClipKIT`/`IQ-TREE` guidance).
   - **High-Signal `## Gotchas`**:
     - Never read raw large FASTA files into conversation context.
     - `queued`/`aligning` is NOT a failure — never resubmit duplicate jobs while running.
     - Unchecked reverse-complemented viral/amplicon sequences destroy progressive alignments — always inspect strand warnings first.
     - `mafft --auto` silently downgrades above 200 sequences; EasyMSA's trained CART router + HAlign/FMAlign2 avoids memory blowups on massive nucleotide cohorts.
     - Coding sequences for `dN/dS` (`PAML`/`HyPhy`) must never be aligned as plain nucleotides.

---

## 6. Dual Transport & CLI Modes (`src/easymsa_mcp/cli.py`)

A single `easymsa-mcp` binary supports three modes (inspired by `genomoncology/biomcp`):
1. **`easymsa-mcp` (default: Stdio MCP Server)**: Zero-config local MCP integration via `uvx easymsa-mcp`.
2. **`easymsa-mcp --transport streamable-http --port 8765`**: Remote Streamable HTTP `/mcp` server mode (can also be mounted behind `https://easymsa.cn/mcp`!).
3. **`easymsa-mcp inspect | align | status | summarize ...`**: Direct human/script CLI subcommands sharing the exact same Python core, making testing and standalone usage effortless.

---

## 7. Implementation and measurement details

The CLI and SDK adapters call the same functions in `workflows.py`. Both execution paths apply the preference gate before reading input. The saved choice is independent of one-off backend overrides. An explicit first backend and `save_preference_and_run=True` can complete onboarding in one request. With no explicit choice, `auto` remains gated. `discovery.py` probes binaries without invoking them.

### Memory and QC

The FASTA iterator keeps one record in memory. Temporary SQLite indexes hold IDs and a length histogram for exact duplicate counts and quartiles. Inspection uses bounded storage in RAM with respect to sequence count, plus the longest record, sampled words and archive metadata. Temporary disk space scales with input identifiers. The full alignment audit uses packed counters per observed symbol and column, then a second pass over rows. No complete alignment matrix is held in memory.

Similarity, strand and CDS hints are heuristic. The [selection guide](../skills/multiple-sequence-alignment/references/algorithm-selection.md) describes the reference, sampling windows, ambiguity rules and thresholds. The client recommendation is independent of the server's adaptive auto plan.

### Alignment metrics

- Gaps are hyphens or dots. Overall gap fraction divides gap count by total cells. Majority-gap columns have strictly more than half their cells gapped, including all-gap columns.
- Conservation is the modal residue fraction among non-gaps. Fully conserved columns require every row to have the same non-gap symbol. An all-gap column contributes to neither the mean nor the median conservation or entropy.
- Normalized Shannon entropy is `-sum(p log p) / log(K)` over non-gap symbols. K is 4 for nucleotides or 20 for proteins, increased to the number of distinct observed non-gap symbols if larger. Tied modal residues all count as consensus matches.
- An outlier has over 50% gaps, a gap fraction more than 0.30 above the cohort median, or over 35% non-gap mismatches against column consensus. The report gives a total and at most 25 examples. These thresholds indicate rows worth investigating.
- Reference cuts include both selected ungapped residues and all alignment columns between them. The reference can be excluded from the selected output rows.

### Packaging and verification

The wheel contains the synthetic demo. `tools/sync_skill.py` builds a standalone copy of the standard-library modules for the portable inspector. Tests check that copy, preference isolation, HTTP v1 through MockTransport, subprocess execution, both MCP transports, manifests and skill links. SDK 1.x receives address settings on construction. SDK 2.x receives them when running Streamable HTTP.

## 8. Multi-Channel Distribution Roadmap

1. **GitHub (`malabz/easymsa-mcp`)** + **Zenodo DOI** + **`bio.tools` cross-link**
2. **PyPI (`easymsa-mcp`)** → enables `uvx easymsa-mcp` globally
3. **Official MCP Registry (`registry.modelcontextprotocol.io`)** under `cn.easymsa/easymsa-mcp` → auto-syncs to **Glama** & **Smithery**
4. **`BioContextAI` (`biocontext.ai`)** & **`punkpeye/awesome-mcp-servers`** (Bioinformatics section PR)
5. **`skills.sh` (`npx skills add malabz/easymsa-mcp`)** & **`agenticskills.io`**
6. **EasyMSA Official Portal (`https://easymsa.cn/#/docs`)** — dedicated *"Use in AI Agents (MCP & Skill)"* section
