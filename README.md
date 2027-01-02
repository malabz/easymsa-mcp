# EasyMSA MCP

<!-- mcp-name: io.github.malabz/easymsa-mcp -->

Inspect, prepare, align, refine and audit homologous FASTA files through eight MCP tools, a command-line interface or a portable agent skill. Large sequences stay in files, and tools return bounded QC summaries, artifact paths and private viewer links (see the [portable SKILL.md specification](https://github.com/malabz/easymsa-mcp/blob/main/skills/multiple-sequence-alignment/SKILL.md)).

**You choose the execution backend once.** The local package can inspect and prepare files before you choose. Subsequent `auto` runs reuse your choice. For a private run, `--privacy local_only` works even before you set a default.

| Backend | What happens to the data | When to use it |
| --- | --- | --- |
| `easymsa_cloud` *(Recommended)* | Uploads nucleotide or protein FASTA to [EasyMSA](https://easymsa.cn/) (`https://api.easymsa.cn`). Returns an interactive viewer link and downloads results | Default choice for DNA/RNA cohorts (HAlign-5, FMAlign2, minipoa, MAFFT, ReAlign-N) and protein cohorts ([SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE)) without local installation |
| `local` | Invokes an installed executable on the server machine without uploading sequences | Confidential data or offline analysis with SuperMUSCLE, HAlign-5/4, FMAlign2, minipoa and ReAlign-N (via Conda or GitHub source build) |

## Quick start

With Python 3.10 or later, inspect the bundled demo from PyPI.

```sh
uvx easymsa-mcp inspect --demo --json
# or install into an environment:
python -m pip install easymsa-mcp
easymsa-mcp inspect --demo --json
```

To try unreleased changes from `main`, run directly from GitHub.

```sh
uvx --from git+https://github.com/malabz/easymsa-mcp easymsa-mcp inspect --demo --json
```

The demo contains 12 synthetic DNA records ranging from 317 to 325 bases. Inspection runs locally without an aligner or a network request. Without installing the package or configuring an MCP server, the bundled skill script [easymsa_cli.py](https://github.com/malabz/easymsa-mcp/blob/main/skills/multiple-sequence-alignment/scripts/easymsa_cli.py) runs the **entire 8-command cloud and local workflow** using only the Python 3.10+ standard library (`python -I -S easymsa_cli.py inspect --demo --json`), alongside the lightweight [fasta_qc.py](https://github.com/malabz/easymsa-mcp/blob/main/skills/multiple-sequence-alignment/scripts/fasta_qc.py).

`inspect`, `inspect_fasta` and `fasta_qc.py` run EasyMSA's trained 12-level CART selector (`easymsa-halign5-n10000-20261111`) for DNA/RNA. Look at `selector_decision` for the measured features and route. The demo falls below the 20-row training minimum and selects minipoa. At 10,000 nonempty records, HAlign-5 takes priority regardless of length. Protein inspection always recommends **SuperMUSCLE**.

For an MCP server, omit `inspect --demo --json`. After a pip installation, you can also configure the absolute path to the installed `easymsa-mcp` executable.

## First use and privacy

- With default privacy and no saved choice, an interactive terminal asks once on the first `align` or `refine`. MCP and noninteractive or `--json` calls return `status="preference_required"` with both options. They neither execute nor upload.
- An agent should ask the user once, call `configure_backend_preference(default_backend=...)` with the answer, then retry the original tool. An explicit first choice can also be saved with `--backend local --save-preference-and-run` or its cloud equivalent.
- `config --default-backend local` or `config --default-backend easymsa_cloud` saves the choice atomically in `~/.easymsa-mcp/config.json` with a UTC timestamp. `config --reset` removes the file.
- `--backend` changes a single run once configured. Use `--privacy local_only` (MCP `privacy="local_only"`) to run once offline with or without a saved default. This leaves the default unchanged and rules out cloud fallback. Explicit `--backend easymsa_cloud` conflicts with local-only privacy.
- Proteins on `easymsa_cloud` run via **[SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE)** (`algorithm=muscle5`, auto-selecting `-align` or `-super5`). Requesting local-only protein engines (`mafft`, `muscle`, `clustalo`) while defaulted to cloud falls back to local binaries when installed unless `--no-allow-protein-local-fallback` is set. Neither result changes the saved default.

The configuration belongs to the operating-system account running the MCP process. Give different users separate processes and config paths. Review the configured destination before using private data. Job handles, viewer links and reports contain access tokens. Store run directories privately and keep them out of version control.

## Connect an MCP client

### Zero-install cloud access

For pasted FASTA and lightweight cloud workflows, connect to the hosted Streamable HTTP MCP endpoint. Use only data approved for upload.

```json
{"mcpServers": {"easymsa-cloud": {"url": "https://api.easymsa.cn/mcp"}}}
```

### Local files and hybrid workflows

Run `uvx easymsa-mcp` for full local-file streaming, local aligners and cloud submission through stdio. The equivalent installed command is `easymsa-mcp serve --transport stdio`. The server expects paths accessible on the machine where it runs. A hosted endpoint cannot read a path on your computer.

| Client | Add the server |
| --- | --- |
| [Antigravity](https://antigravity.google/docs/mcp/) | Merge [mcp_config.json](https://github.com/malabz/easymsa-mcp/blob/main/mcp_config.json) through Manage MCP Servers → View raw config |
| [Claude Desktop](https://modelcontextprotocol.io/docs/develop/connect-local-servers) | In Settings → Developer → Edit Config, merge the JSON below into `claude_desktop_config.json` and restart |
| [Cursor](https://cursor.com/docs/context/mcp) | Merge the JSON into the project's `.cursor/mcp.json` |
| [Claude Code](https://code.claude.com/docs/en/mcp) | `claude mcp add --transport stdio easymsa -- uvx easymsa-mcp` |
| [Codex](https://developers.openai.com/codex/mcp/) | `codex mcp add easymsa -- uvx easymsa-mcp` |

```json
{
  "mcpServers": {
    "easymsa": {
      "command": "uvx",
      "args": ["easymsa-mcp"]
    }
  }
}
```

For Streamable HTTP use `easymsa-mcp serve --transport streamable-http --host 127.0.0.1 --port 8765` and connect to `http://127.0.0.1:8765/mcp`. This server reads and writes local paths, runs programs and has no built-in user authentication. Keep it on a trusted loopback interface unless you provide access controls and isolation.

### Install the skill

Run `npx skills add malabz/easymsa-mcp` interactively. For a non-interactive Codex installation, use the following command and replace `codex` with `claude-code` or `cursor` for those agents.

```sh
npx --yes skills add malabz/easymsa-mcp --agent codex -y
```

For an offline checkout copy [the complete skill directory](https://github.com/malabz/easymsa-mcp/tree/main/skills/multiple-sequence-alignment) to your agent's skills folder. The [usage guide](https://github.com/malabz/easymsa-mcp/blob/main/skills/multiple-sequence-alignment/usage-guide.md) includes example prompts and standalone scripts (`scripts/easymsa_cli.py` runs the full cloud and local lifecycle with Python 3.10+ stdlib alone, even when no MCP server is configured).

## CLI workflow

The following commands assume your chosen backend is configured and `cohort.fa.gz` is available. The `status` command is for cloud jobs. Run each new alignment or refinement in a fresh directory.

```sh
easymsa-mcp inspect --input cohort.fa.gz --json
easymsa-mcp align cohort.fa.gz -o run-01 --threads 2 --max-wait-seconds 30 --json
easymsa-mcp status -o run-01 --stage final --wait-seconds 30 --json
easymsa-mcp summarize run-01/aligned.fasta --json
easymsa-mcp slice run-01/aligned.fasta --id-regex '^sample' --start-col 20 --end-col 80 -o region.fa
easymsa-mcp slice run-01/aligned.fasta --reference-id sample1 --ref-start 10 --ref-end 45 -o reference-region.fa
easymsa-mcp refine run-01/aligned.fasta -o refined-01 --realign-pattern local_then_global
```

Write slices to a separate file. Use `slice --overwrite` (MCP `overwrite=True`) to replace an ordinary file. The command always protects managed run artifacts.

Use `--no-wait` to return after cloud acceptance. A process exit code of 0 includes accepted or pending jobs. Check `status` in JSON for completion. Exit 2 indicates a missing preference or command-line usage error, and exit 1 indicates a failed operation. Use `-v` or `--verbose` for full diagnostics in human output. Each command has `--help`.

Standalone cloud refinement requires 2–2,000 equal-width rows with unique IDs, at most 30,000 columns and at most 1,000,000 cells. Each row needs a residue. Only `ACGTU-` is allowed, without mixing T and U. See the [HTTP protocol](https://github.com/malabz/easymsa-mcp/blob/main/skills/multiple-sequence-alignment/references/easymsa-cloud-protocol.md) for full request fields, stages and diagnostic states.

### Prepare a copy before alignment

`prepare_fasta` and `easymsa-mcp prepare` work locally without a backend preference. They read the same compressed files and archives as `inspect` and write plain FASTA or `.gz`, `.xz` or `.bz2`. Always choose a separate output path.

```sh
easymsa-mcp prepare proteins.faa -o clean.faa.gz --json
easymsa-mcp prepare cohort.fa -o oriented.fa --reverse-complement-ids sample2 sample8
easymsa-mcp prepare cohort.fa -o checked.fa --auto-reverse-complement --id-map-path changes.json
```

By default, preparation removes terminal `*` markers, drops empty or all-gap rows and gives repeated IDs unique suffixes such as `.2` and `.3`. Descriptions are preserved. Disable individual changes with `--no-strip-terminal-stops`, `--no-drop-empty` or `--no-deduplicate-ids`. Use `--strip-gaps` only when you want unaligned sequences. An internal stop reports the ID and 1-based ungapped position. `--allow-internal-stops` retains it for review. Both local and cloud alignment reject any remaining `*` in protein input.

For nucleotides, pass confirmed original IDs or set `reverse_complement_ids="auto"` to check **every** row against the first informative reference using the inspector's 7-mer rule. Verify the reference orientation first. Changes produce `<output>.map.json` with a summary and one entry per modified record. An explicit `--id-map-path` writes the map even if nothing changed.

Preparation protects both the FASTA and its provenance map by default. Use `--overwrite` (MCP `overwrite=True`) for intentional replacement. After a successful overwrite, preparation removes the previous default map if no map is needed or you selected a different `--id-map-path`. Check `warnings` if fewer than two records remain.

### Installing local EasyMSA (`malab`) aligners

Install the engines you need in the environment that runs the CLI or MCP server.

| Platform | Engine | Command |
| --- | --- | --- |
| Linux, macOS, Windows | SuperMUSCLE | `conda install -c malab -c conda-forge supermuscle` |
| Linux / WSL2 (`glibc >= 2.17`) | Full `malab` suite (all 5 engines) | `conda install -c malab -c conda-forge -c bioconda supermuscle halign5 fmalign2 minipoa realign_n` |
| Linux / WSL2 | HAlign-5 (or `halign4`) | `conda install -c malab -c conda-forge -c bioconda halign5` |
| Linux / WSL2 | FMAlign2 | `conda install -c malab -c conda-forge -c bioconda fmalign2` |
| Linux / WSL2 | minipoa | `conda install -c malab -c conda-forge minipoa` |
| Linux / WSL2 | ReAlign-N | `conda install -c malab -c conda-forge -c bioconda realign_n` |

The nucleotide specialists currently have Linux-only Conda packages. Windows users can run the wrapper and aligners together inside WSL2, or use `easymsa_cloud` with zero setup.

If Conda is unavailable or inconvenient, build any `malab` engine directly from source without `sudo` and set `EASYMSA_<TOOL>_BIN` (or add to `PATH`):

- **SuperMUSCLE** (Linux / macOS ARM64 & Intel / Windows MSYS2): `git clone https://github.com/pinglu-zhang/SuperMUSCLE.git && cd SuperMUSCLE && make -j CPU_ONLY=1 PORTABLE=1` → `bin/supermuscle` (`EASYMSA_SUPERMUSCLE_BIN`)
- **HAlign-5** (Linux, CMake ≥ 3.28): `git clone https://github.com/pinglu-zhang/HAlign-5.git && cd HAlign-5 && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DHALIGN5_NATIVE_ARCH=OFF && cmake --build build --target halign5 -j 4` → `build/halign5` (`EASYMSA_HALIGN_BIN`)
- **FMAlign2** (Linux / Windows MSYS2): `git clone https://github.com/malabz/FMAlign2.git && cd FMAlign2 && make -j && make install PREFIX="$HOME/.local"` → `$HOME/.local/bin/fmalign2` (`EASYMSA_FMALIGN2_BIN`)
- **minipoa** (Linux, CMake): `git clone https://github.com/NCl3-lhd/minipoa.git && cd minipoa && cmake -S . -B build && cmake --build build -j 4` → `build/bin/minipoa` (`EASYMSA_MINIPOA_BIN`)
- **ReAlign-N** (Linux / WSL2): `git clone https://github.com/malabz/ReAlign-N.git && cd ReAlign-N && make && make -C src/global_realignment && cp src/global_realignment/bin/Release/global_realignment .` → `./realign_n` (`EASYMSA_REALIGN_N_BIN`)

Compare `recommended_method` with `resolved_local_method` to see what local `auto` will run. When `local` mode has no compatible `malab` binary installed (and `privacy != "local_only"`), `run_msa` / `refine_alignment` return `status="inhouse_local_unavailable"` so an agent or user can install via Conda/source or switch the run to `easymsa_cloud` before falling back; pass `--allow-legacy-local-fallback` (`allow_legacy_local_fallback=True`) only as a last resort when Conda, source build, and `easymsa_cloud` are all ruled out. A local run never uploads data without explicit user approval.

### Local algorithm options

With a GPU-capable SuperMUSCLE installation and a configured backend, select a local NVIDIA device or override the automatic alignment strategy.

```sh
easymsa-mcp align clean.faa.gz -o gpu-run --backend local --method supermuscle --gpu --gpu-device 1 --threads 4
easymsa-mcp align clean.faa.gz -o pair-run --backend local --method mafft --algorithm-params '{"mode":"globalpair","maxiterate":500,"reorder":true}'
```

In `run_msa`, use `backend="local"`, `method="supermuscle"` and `algorithm_params={"gpu": true, "gpu_device": 1, "mode": "super5"}`. A device index alone enables the GPU. Omit both GPU options for CPU execution. The cloud accepts SuperMUSCLE `mode` and `thread` only.

Local SuperMUSCLE (`muscle5` is an alias) and MUSCLE accept `auto`, `align` and `super5`. The automatic cutoffs are 500 and 1,000 rows respectively. Local HAlign-5 (`halign5`) accepts `msa_tool` (`minipoa`, `mafft`, `clustalo`), `insertion_merge` (`reference`, `reference-guided`, `msa`, `external-msa`) and boolean `enable_wfa`. MAFFT accepts `auto`, `fast`, `localpair` and `globalpair` with optional `maxiterate` and `reorder`. Every local alignment method accepts a positive `thread` in `algorithm_params`. Explicit `--threads` takes precedence. See the [algorithm guide](https://github.com/malabz/easymsa-mcp/blob/main/skills/multiple-sequence-alignment/references/algorithm-selection.md) for the defaults.

## Tool reference

| MCP tool | Purpose | CLI |
| --- | --- | --- |
| `configure_backend_preference` | Read, save or reset the default | `config` |
| `inspect_fasta` | Alphabet, length distribution, GC, duplicates, strand and coding hints, local tools and preference | `inspect` |
| `prepare_fasta` | Clean a separate FASTA, repair nucleotide orientation and record changes in an ID map | `prepare` |
| `run_msa` | Align via a saved backend or one-time override. Optionally refine | `align` |
| `get_msa_job` | Resume a job by directory or credentials and download `initial`, `refined` or `final` | `status` |
| `refine_alignment` | Run ReAlign-N on an existing nucleotide alignment | `refine` |
| `summarize_alignment` | Audit equal-width rows, gaps, conservation, entropy and outliers | `summarize` |
| `extract_subalignment` | Filter by ID list or regex, then slice by inclusive 1-based columns or ungapped reference positions | `slice` |

## Architecture and outputs

- The reader streams one record at a time from FASTA, gzip, xz, bzip2, ZIP and tar archives. QC uses a temporary SQLite index for exact ID and length statistics and bounded 7-mer comparisons for strand and similarity hints. See [algorithm selection](https://github.com/malabz/easymsa-mcp/blob/main/skills/multiple-sequence-alignment/references/algorithm-selection.md) for sampling limits.
- Cloud uploads automatically gzip plain inputs larger than 32 KiB. Temporary gzip files use the output directory's disk. The client writes `easymsa_job.json` immediately after HTTP 202. A wait timeout leaves the job resumable. Use `status` for an existing job. The worker ceiling is 1,800 seconds and cloud retention is seven days.
- Local tools run without a shell in a temporary directory. The runner restores full headers and verifies every ungapped sequence before publishing output.
- The two-pass audit stores column counts and per-row rates. It reports `per_sequence_mismatch_summary` and uses the median and median absolute deviation (MAD) to flag unusual rows, with separate nucleotide and protein thresholds. All-gap columns are omitted from conservation and entropy means. ID filtering preserves file order. Only slices of at most 25 rows and 120 columns include an inline preview.
- Completed jobs produce `aligned.fasta`, plus `aligned.fasta.gz` for cloud runs. Downloads also keep stage copies such as `aligned.initial.fasta` and `aligned.refined.fasta` with their gzip files. With `--no-decompress-fasta`, the latest result is gzip only. Earlier stage copies remain available. Every download must have unique IDs, nonempty rows with residues, a common width and dimensions matching the available summary. In audit mode the client also checks each ID and its ungapped residues against the unchanged local input. Check `input_verification` for the outcome of that comparison.
- Each run writes `alignment_report.json` with SHA-256 hashes, provenance, runtime and a separate UTC report timestamp. The final methods paragraph of `report.md` excludes private links. Keep the rest of the report private.
- `reproduce.sh` checks the original input SHA-256 before execution or upload and uses a separate replay directory by default. Local replays use `--privacy local_only` even without a saved backend. Running a cloud replay submits a new job. For an imported handle without input provenance it resumes the original job.

Read [the architecture](https://github.com/malabz/easymsa-mcp/blob/main/docs/ARCHITECTURE.md) for measurement definitions and [troubleshooting](https://github.com/malabz/easymsa-mcp/blob/main/skills/multiple-sequence-alignment/references/troubleshooting.md) for common failures.

## Configuration

| Variable | Default or effect |
| --- | --- |
| `EASYMSA_CONFIG_PATH` | `~/.easymsa-mcp/config.json` |
| `EASYMSA_DEFAULT_BACKEND` | A valid `local` or `easymsa_cloud` overrides the saved file, including after reset |
| `EASYMSA_API_BASE_URL`, `EASYMSA_FRONTEND_BASE_URL` | `https://api.easymsa.cn` and `https://easymsa.cn` |
| `EASYMSA_HTTP_TIMEOUT`, `EASYMSA_POLL_INTERVAL` | 60 and 2 seconds |
| `EASYMSA_LOCAL_TIMEOUT` | 1,800 seconds per local process |
| `EASYMSA_SUPERMUSCLE_BIN` | Override path for [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) (`conda install -c malab -c conda-forge supermuscle`) |
| `EASYMSA_MAFFT_BIN`, `EASYMSA_MUSCLE_BIN`, `EASYMSA_CLUSTALO_BIN` | Absolute executable overrides for MAFFT, MUSCLE 5 and Clustal Omega |
| `EASYMSA_HALIGN_BIN`, `EASYMSA_FMALIGN2_BIN`, `EASYMSA_MINIPOA_BIN`, `EASYMSA_REALIGN_N_BIN` | Nucleotide aligners and ReAlign-N. An HAlign 3 JAR requires Java |

Use executable paths without shell flags. Discovery prefers `halign5`, then `halign4`, then `halign` (skipping ELF binaries built for a newer `glibc` than the host), and local reports record the discovered HAlign generation (`halign5`, `halign4` or `halign3`). Set `EASYMSA_HALIGN_BIN` to select a specific build. Keep `global_realignment` beside `realign_n` and make MAFFT available for refinement. Legacy FMAlign2 bundles need their adjacent `ext` directory. Optional compatibility tools are available via `conda install -c bioconda mafft muscle clustalo`.

## Development and citation

From a local checkout, install the development dependencies and run the tests.

```sh
python -m pip install -e ".[dev]"
pytest -v
```

MCP 1.x provides compatibility on Python 3.10. The server also supports the MCP 2.x SDK on compatible Python releases.

EasyMSA ships as a pure-Python `py3-none-any` wheel. On mainstream 64-bit Linux, macOS and Windows installations with Python 3.10–3.14 (3.11+ on Windows ARM64), pip and uv request NumPy automatically for its prebuilt wheels. NumPy accelerates strand checks and processes aligned FASTA in bounded `uint8` chunks. Other platforms and Python 3.15+ skip the automatic dependency. The standard-library engine runs without a compiler when NumPy is unavailable or `EASYMSA_DISABLE_NUMPY=1` is set. The `easymsa-mcp[fast]` extra explicitly requests NumPy on any platform.

HTTP tests use `httpx.MockTransport` and local tests launch Python fixture programs. Run `python tools/sync_skill.py` after editing shared QC, model data or the demo, then `python tools/sync_skill.py --check` to verify the embedded tree and portable copy.

Cite **EasyMSA Team. EasyMSA MCP, version 0.1.7.** [Source repository](https://github.com/malabz/easymsa-mcp). Include the actual aligner, analysis parameters, version and [EasyMSA service](https://easymsa.cn/) when applicable. The wrapper and skill are [MIT licensed](https://github.com/malabz/easymsa-mcp/blob/main/LICENSE). External programs retain their own licenses.
