# EasyMSA MCP architecture

The Python package exposes the same eight MCP tools and CLI operations through
[workflows.py](../src/easymsa_mcp/workflows.py). The local server streams FASTA
from paths it can access. It returns summaries and artifact paths, with an
optional small preview for a slice.

## Connections and data location

| Entry point | Where it runs | Data access |
| --- | --- | --- |
| `uvx easymsa-mcp` or `easymsa-mcp serve` | Local stdio process | Full local-file streaming, offline tools and hybrid cloud jobs |
| `easymsa-mcp serve --transport streamable-http --port 8765` | Local Streamable HTTP at `http://127.0.0.1:8765/mcp` | Same files and executable permissions as the server account |
| `https://api.easymsa.cn/mcp` | Zero-install remote Streamable HTTP MCP endpoint | Pasted input and lightweight cloud workflows approved for transfer |
| `https://api.easymsa.cn` | Production HTTP API | Job submission, polling, diagnostics and downloads |
| `https://easymsa.cn` | Production frontend | Status, results and interactive alignment viewer |

A remote MCP client can use this configuration for the hosted service.

```json
{"mcpServers": {"easymsa-cloud": {"url": "https://api.easymsa.cn/mcp"}}}
```

Local paths belong to the machine running the server. Use the stdio process for
private files or large local cohorts. Keep the self-hosted HTTP listener on
loopback unless an authenticated, isolated deployment controls access.

## The eight tools

| MCP name | CLI subcommand | Contract |
| --- | --- | --- |
| `configure_backend_preference` | `config` | Read, save or reset a default backend |
| `inspect_fasta` | `inspect` | Inspect local records, report QC, recommend a method and list available executables |
| `prepare_fasta` | `prepare` | Write a cleaned copy and a map of modified records locally |
| `run_msa` | `align` | Align a FASTA file in a fresh directory, with optional nucleotide refinement |
| `get_msa_job` | `status` | Resume a saved job or import credentials, then fetch the requested stage |
| `refine_alignment` | `refine` | Apply ReAlign-N to an existing nucleotide alignment |
| `summarize_alignment` | `summarize` | Audit an equal-width FASTA and flag unusual rows |
| `extract_subalignment` | `slice` | Filter rows and extract an inclusive interval to a new FASTA |

[server.py](../src/easymsa_mcp/server.py) resolves Python annotations for MCP
SDK 1.x and 2.x and runs synchronous tools in worker threads. The
[CLI](../src/easymsa_mcp/cli.py) uses the same tool registry. Expected input,
filesystem and transport failures become structured error results. The CLI
returns exit code 1 for failures and 2 for usage errors or an unresolved
preference. A successful exit can mean a job is still pending.

### Choosing where to run

Only new alignments and refinements require a configured backend. Before reading
the input, the workflow checks `EASYMSA_DEFAULT_BACKEND` and then the preference
file at `EASYMSA_CONFIG_PATH` or `~/.easymsa-mcp/config.json`. An unconfigured
call returns `preference_required`. An interactive CLI can ask once. An agent
can save an explicit choice with `configure_backend_preference` or combine that
choice with `save_preference_and_run=True` and an explicit backend.

After configuration, `backend="auto"` uses the default. A per-call override
leaves the default intact. `privacy="local_only"` forces local execution. Local
jobs never fall back to an upload. Inspection reads the preference for display.
Preparation, summarization and slicing work without a preference or a network
connection.

## FASTA input and preparation

[fasta_stream.py](../src/easymsa_mcp/fasta_stream.py) yields one record at a
time from plain FASTA, gzip, XZ, bzip2, ZIP and tar archives. It reads FASTA
members in archive order without extracting them. IDs end at the first
whitespace. An output suffix of `.gz`, `.xz` or `.bz2` selects compression.
`atomic_path` stages files beside their destination and replaces them after a
successful write, preserving the compression suffix.

[qc_router.py](../src/easymsa_mcp/qc_router.py) uses temporary SQLite indexes
for duplicate IDs and exact length quartiles. The alphabet detector recognizes
IUPAC symbols and a `.faa` protein hint. The strand check estimates similarity from
distinct unambiguous 7-mers, normalizing U to T for nucleotide comparisons.
Each nucleotide word occupies one bit in a 16,384-bit integer. NumPy builds
the indices with vectorized shifts. The portable implementation rolls a 14-bit
index across each unambiguous run. Both compare forward and reverse sets
with integer intersections and population counts.
The strand check samples up to 200 pairs by default. Long rows contribute their
first and last 16,384 ungapped symbols.

The nucleotide selector `easymsa-halign5-n10000-20261111` uses a separate
5-mer calculation. The same streaming pass tracks raw widths and effective
ungapped lengths in SQLite, updates sample variances for length and GC fraction,
and retains a seeded reservoir of up to 2,000 full-sequence 5-mer masks.
At most 2,000 distinct unordered pairs contribute to the Jaccard statistics.
The size rule and domain guard precede traversal of `assets/decision_tree.json`.
`tools/sync_skill.py` generates a compressed copy for the package and standalone
inspector. See the [selection guide](../skills/multiple-sequence-alignment/references/algorithm-selection.md)
for the feature definitions, thresholds and fallback order.

[fasta_prepare.py](../src/easymsa_mcp/fasta_prepare.py) makes two passes.
The first identifies the alphabet, checks requested strand IDs and reserves
original IDs in SQLite. The second writes the prepared copy, preserving the
description after each ID.

- Terminal `*` markers are removed by default, retaining trailing gaps. Internal
  stops report the ID and 1-based ungapped position unless explicitly allowed.
- `strip_gaps=True` removes hyphens and dots. Empty and all-gap rows are dropped
  by default after cleanup. Repeated IDs receive `.2`, `.3` and later suffixes,
  skipping names already present anywhere in the input.
- Reverse complementation is opt-in for DNA or RNA and covers all IUPAC codes.
  A list selects original IDs. `"auto"` compares every informative row with the
  first informative reference, using the same rule as inspection. Reverse
  overlap must reach three words, exceed twice the forward overlap and reach
  at least 25% of the smaller word set.
- The output and map must have distinct paths from each other and the source.
  Changes create `<output>.map.json`. An explicit `id_map_path` requests a map
  even for unchanged input. Its `records` array contains each modified input
  position, original ID, output ID (null for a drop) and actions. Its `summary`
  matches the result. The response previews at most 20 dropped and 50 reversed
  IDs. The map streams complete entries to disk.

## Local alignment

[discovery.py](../src/easymsa_mcp/discovery.py) checks executable overrides
and PATH. Inspection and execution share the local priority order. Protein
inspection always recommends SuperMUSCLE. Local selection tries compatible
in-house aligners before legacy engines, with first priority for an explicit
CART `mafft_auto` prediction. With default privacy, when no compatible `malab`
executable is available locally for an in-house recommendation, `run_msa` and
`refine_alignment` pause with `inhouse_local_unavailable` (offering Conda,
GitHub source build, or switching to `easymsa_cloud`) unless
`allow_legacy_local_fallback=True` is explicitly supplied. A switch to a legacy
engine or from a nucleotide specialist to SuperMUSCLE produces
`promotion_notice` outside the Methods summary.

[local_runner.py](../src/easymsa_mcp/local_runner.py) launches an argument list with `shell=False`
in a temporary directory under the job directory. It substitutes unique
internal IDs and stores original headers and ungapped residue digests in SQLite.
Nucleotide input uses T internally. The runner restores RNA U after verification.
For HAlign and minipoa it also keeps the original ungapped sequence for each ID.
An output N may replace only a matching input position from `RYSWKMBDHV`.
The runner restores that symbol and checks the digest again. It verifies every
output record and the common alignment width before publishing the FASTA.
HAlign-5 receives `--no-reference-output`. The aligner directory and MAFFT
directory precede inherited PATH entries so ReAlign-N can find `global_realignment`.

[models.py](../src/easymsa_mcp/models.py) validates `algorithm_params` after
method selection. A positive integer `thread` is valid for all local alignment
methods. Explicit `threads` takes precedence, followed by `thread`, then 1.
The runner sets `OMP_NUM_THREADS` to the effective value. Local preprocessing
requires `audit` and `normal`.

| Local method | Other parameters and command selection |
| --- | --- |
| [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) (`supermuscle` or `muscle5`) | `mode` accepts `auto`, `align` or `super5`. Auto uses `-align` through 500 rows and `-super5` above 500. Super5 adds `-amino` for proteins or `-nt` for nucleotides. |
| `muscle` | Same modes, with a 1,000-row automatic cutoff and MUSCLE 5 argument syntax |
| `mafft` | The CART `mafft_auto` plan defaults to `--auto`. Other MAFFT runs default to local pairs below 200 rows and `--auto` otherwise. Explicit modes are `auto`, `fast`, `localpair` and `globalpair`. Pair modes default to 1,000 iterations. Fast uses `--retree 2` and defaults to zero iterations. An explicit `maxiterate` (0–1,000) with omitted mode at 200 or more rows selects `--retree 2`. Boolean `reorder` enables `--reorder`. |
| `halign5` (aliases `halign`, `halign4`, `halign3`) | Local `halign5` passes `--no-reference-output -w halign5_work` and accepts `thread`, `msa_tool` (`minipoa`, `mafft`, `clustalo`), `insertion_merge` (`reference`, `reference-guided`, `msa`, `external-msa`) and boolean `enable_wfa`. Older `halign4` and `halign3` executables accept `thread` only, and local runs report the actual generation discovered. |
| `clustalo`, `fmalign2_mafft`, `minipoa` | Only `thread` is accepted. |

Local SuperMUSCLE accepts a boolean `gpu` and a nonnegative integer
`gpu_device`. CLI `--gpu` and `--gpu-device 1` map to `-gpu` and
`-gpu-device 1` after the output argument. A device implies GPU use.
Combining a device with explicit `gpu=false` fails validation. Cloud requests
reject GPU options.

## EasyMSA cloud lifecycle

[cloud_client.py](../src/easymsa_mcp/cloud_client.py) uses
`EASYMSA_API_BASE_URL` for API requests and `EASYMSA_FRONTEND_BASE_URL` for
viewer links. The [HTTP v1 reference](../skills/multiple-sequence-alignment/references/easymsa-cloud-protocol.md)
lists multipart fields, status codes and URLs.

1. Cloud nucleotide jobs use server-side `auto` or a named HAlign, FMAlign2
   with MAFFT, minipoa or MAFFT method. Protein `auto`, `supermuscle` and
   `muscle5` select cloud **SuperMUSCLE** (`algorithm=muscle5`) with `mode`
   and `thread` parameters. It rejects stop markers, filtering and ReAlign-N.
   An explicit MAFFT, MUSCLE 5 or Clustal Omega protein request can use an
   installed local binary when `allow_protein_local_fallback` is enabled.
   Otherwise it returns `PROTEIN_LOCAL_REQUIRED`.
2. `_reserve_submission` creates the job directory, checks for an existing
   handle and holds `.easymsa-submit.lock`. `upload_stream` uses
   `scratch_dir=directory` for same-disk temporary gzip files. Plain inputs
   above 32 KiB are compressed. Plain files up to 32 KiB and existing gzip
   FASTA pass through. XZ, bzip2 and archive members are
   normalized into one gzip stream.
3. `POST /api/jobs` submits an alignment. `POST /api/realign/jobs` submits
   standalone refinement. HTTP 202 triggers an atomic `easymsa_job.json`
   write containing the job ID, token, frontend links, API origin and
   provenance. The client does not retry submissions.
4. A short wait returns `running`. `wait=False` returns `queued`.
   `get_msa_job` resumes by directory or by job ID and token. It polls with
   GET, retrieves preprocessing diagnostics on failure or warnings, and
   downloads the selected `initial`, `refined` or `final` summary and gzip
   alignment. Decompression is optional. HTTP 410 reports expiration.
   Keep handles, reports and viewer links private. Save results within the
   seven-day retention window.

Standalone ReAlign-N requires at least two unique IDs, equal positive widths,
a residue per row and only `ACGTU-` without mixed T and U. Cloud trials also
limit the input to 2,000 rows, 30,000 columns and 1,000,000 cells. A combined
local run retains `initial.fasta` and runs refinement separately.

## Alignment QC and artifacts

[alignment_stats.py](../src/easymsa_mcp/alignment_stats.py) builds packed
column counts in pass one. NumPy reuses a 16 MiB `uint8` buffer for up to
2,048 rows and processes tiles of at most 4 MiB to leave room for temporary
arrays. An oversized single row is viewed directly. Pass two compares bytes
directly for one or two modes per column. Larger ties use a lookup table
with compact indices for very wide inputs.
NumPy sums eight adjacent byte counters per 64-bit addition. The fallback
packs byte indicators into Python integers. Both widen counts after at most
255 rows to avoid carrying between columns. Both engines use the same
ordered counts, floating-point formulas and outlier rules.

Hyphens and dots are gaps. Fully conserved columns
have one residue in every row. Conservation is the modal fraction among
non-gaps. Shannon entropy is divided by the log of the larger of the observed
alphabet size and the baseline (4 for nucleotides, 20 for proteins). All-gap
columns contribute to neither conservation nor entropy. Tied modes all count
as consensus matches.

Pass two stores a bounded ID and two rates per row. It reports minimum, median,
mean and maximum for gap fractions and for non-gap mismatch rates. All-gap
rows have no mismatch rate. If no rows have one, `per_sequence_mismatch_summary`
contains four zeros. The 32 MiB chunk budget covers input batches and scratch
arrays. Separate storage for a FASTA record, column statistics and row rates
scales with record length, width times observed alphabet size and row count.

### Adaptive outlier detection

For each rate, MAD is the median absolute deviation from its cohort median.
The nucleotide rules apply when all observed non-gap symbols belong to the
IUPAC nucleotide alphabet. The tool counts every flagged row and returns the
first 25 with reasons.

- A gap fraction above 0.50 or above `median + max(0.30, 3.5 × MAD)` is high.
- With at least four observed mismatch rates, a rate above
  `median + max(0.20, 3.5 × MAD)` is high if it also exceeds 0.25 for
  nucleotides or 0.35 for proteins.
- Nucleotides also trigger above 0.65, or above 0.35 when the median is at
  most 0.20. Proteins also trigger above 0.80. A divergent protein family can
  therefore share substantial mismatch without every member being flagged.

Slicing preserves input order. Column ranges and ungapped reference positions
are 1-based and inclusive. Inline previews require at most 25 rows and 120
columns. [bundle.py](../src/easymsa_mcp/bundle.py) writes `alignment_report.json`,
`report.md` and `reproduce.sh` with run details, file hashes and replay arguments.
A local run includes the local audit. For cloud jobs the bundle uses the
service summary. Run `summarize_alignment` on the downloaded FASTA for the
same local metrics.

## Distribution and verification

The pure-Python `py3-none-any` wheel contains the package and demo. The
NumPy dependency marker targets prebuilt wheels for Python 3.10–3.14 on
Linux x86_64/aarch64, macOS x86_64/arm64 and Windows AMD64, plus Windows
ARM64 from Python 3.11. Other targets skip NumPy unless the `fast` extra
is requested. The marker cannot check an individual interpreter's ABI or
package index. An unavailable import or `EASYMSA_DISABLE_NUMPY=1` selects
the compiler-free standard-library engine at runtime.

The source distribution also includes
the skill, manifests, documentation, tests, sync script and CI configuration.
`tools/sync_skill.py` regenerates the portable standard-library inspector and
demo. `--check` detects drift. The [CI workflow](../.github/workflows/ci.yml)
tests Python 3.10, 3.12 and 3.13 on Linux, macOS and Windows. The
[release workflow](../.github/workflows/release.yml) tests and builds the
source and wheel distributions on `v*` tags or manual dispatch. Only the
publish job receives the identity-token permission for PyPI Trusted Publishing.
