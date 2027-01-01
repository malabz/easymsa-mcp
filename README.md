# EasyMSA MCP

<!-- mcp-name: cn.easymsa/easymsa-mcp -->

Inspect, align, refine and audit homologous FASTA files through an MCP server, a command-line interface or a [portable agent skill](./skills/multiple-sequence-alignment/SKILL.md). Large sequences stay in files. Tools return bounded QC summaries, artifact paths and private viewer links.

**You choose the execution backend once.** Inspection is local. The first new alignment or refinement waits for your choice. Further `auto` runs reuse it.

| Backend | What happens to the data | When to use it |
| --- | --- | --- |
| `easymsa_cloud` | Uploads nucleotide or protein FASTA to [EasyMSA](https://easymsa.cn/) (`https://api.easymsa.cn`). Returns an interactive viewer link and downloads results | Public or approved DNA/RNA cohorts (HAlign, FMAlign2, minipoa, MAFFT, ReAlign-N) and protein cohorts ([SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE)) without local installation |
| `local` | Invokes an installed executable on the server machine without uploading sequences | Confidential data, offline analysis, or specialist local tools (SuperMUSCLE, MAFFT, MUSCLE 5, Clustal Omega) |

## Quick start from this checkout

Python 3.10+ is required. MCP 1.x provides compatibility on Python 3.10. The server also supports the MCP 2.x SDK on compatible Python releases.

```sh
python -m pip install -e ".[dev]"
easymsa-mcp inspect --demo --json
easymsa-mcp config --json
```

The demo has 12 synthetic DNA records, with lengths from 317 to 325 bases. Inspection needs no aligner and makes no network request. For a standalone check with no third-party packages, run `python skills/multiple-sequence-alignment/scripts/fasta_qc.py --demo --json`.

From a local checkout with uv, use `uvx --from . easymsa-mcp inspect --demo --json`. The package-name commands below use the published distribution once available. Before publication, use the absolute path to the installed `easymsa-mcp` executable in your MCP client's configuration and omit the `uvx` arguments.

## First use and privacy

- An interactive terminal asks once on the first `align` or `refine`. MCP and noninteractive or `--json` calls return `status="preference_required"` with both options. They neither execute nor upload.
- An agent should ask the user once, call `configure_backend_preference(default_backend=...)` with the answer, then retry the original tool. An explicit first choice can also be saved with `--backend local --save-preference-and-run` or its cloud equivalent.
- `config --default-backend local` or `config --default-backend easymsa_cloud` saves the choice atomically in `~/.easymsa-mcp/config.json` with a UTC timestamp. `config --reset` removes the file.
- `--backend` changes a single run once configured. Use `--privacy local_only` to force local execution regardless of the saved default. A local-only run never falls back to cloud.
- Proteins on `easymsa_cloud` run via **[SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE)** (`algorithm=muscle5`, auto-selecting `-align` or `-super5`). Requesting local-only protein engines (`mafft`, `muscle`, `clustalo`) while defaulted to cloud falls back to local binaries when installed unless `--no-allow-protein-local-fallback` is set. Neither result changes the saved default.

The configuration belongs to the operating-system account running the MCP process. Give different users separate processes and config paths. Review the configured destination before using private data. Job handles, viewer links and reports contain access tokens. Store run directories privately and keep them out of version control.

## Connect an MCP client

Run `uvx easymsa-mcp` for stdio. The equivalent installed command is `easymsa-mcp serve --transport stdio`. The server expects paths accessible on the machine where it runs.

| Client | Add the server |
| --- | --- |
| [Antigravity](https://antigravity.google/docs/mcp/) | Merge [mcp_config.json](./mcp_config.json) through Manage MCP Servers → View raw config |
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

Once the repository is accessible to the installer, run `npx skills add malabz/easymsa-mcp`. For an offline checkout copy [the complete skill directory](./skills/multiple-sequence-alignment/) to your agent's skills folder. The [usage guide](./skills/multiple-sequence-alignment/usage-guide.md) includes example prompts and a standalone inspector. Skill installation alone does not install aligner binaries.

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

Use `--no-wait` to return after cloud acceptance. A process exit code of 0 includes accepted or pending jobs. Check `status` in JSON for completion. Exit 2 indicates a missing preference or command-line usage error, and exit 1 indicates a failed operation. Each command has `--help`.

Standalone cloud refinement requires 2–2,000 equal-width rows with unique IDs, at most 30,000 columns and at most 1,000,000 cells. Each row needs a residue. Only `ACGTU-` is allowed, without mixing T and U. See the [HTTP protocol](./skills/multiple-sequence-alignment/references/easymsa-cloud-protocol.md) for full request fields, stages and diagnostic states.

## Tool reference

| MCP tool | Purpose | CLI |
| --- | --- | --- |
| `configure_backend_preference` | Read, save or reset the default | `config` |
| `inspect_fasta` | Alphabet, length distribution, GC, duplicates, strand and coding hints, local tools and preference | `inspect` |
| `run_msa` | Align via a saved backend or one-time override. Optionally refine | `align` |
| `get_msa_job` | Resume a job by directory or credentials and download `initial`, `refined` or `final` | `status` |
| `refine_alignment` | Run ReAlign-N on an existing nucleotide alignment | `refine` |
| `summarize_alignment` | Audit equal-width rows, gaps, conservation, entropy and outliers | `summarize` |
| `extract_subalignment` | Filter by ID list or regex, then slice by inclusive 1-based columns or ungapped reference positions | `slice` |

## Architecture and outputs

- The reader streams one record at a time from FASTA, gzip, xz, bzip2, ZIP and tar archives. QC uses a temporary SQLite index for exact ID and length statistics and bounded 7-mer comparisons for strand and similarity hints. See [algorithm selection](./skills/multiple-sequence-alignment/references/algorithm-selection.md) for sampling limits.
- Cloud uploads automatically gzip plain inputs larger than 32 KiB. The client writes `easymsa_job.json` immediately after HTTP 202. A wait timeout leaves the job resumable. Use `status` for an existing job. The worker ceiling is 1,800 seconds and cloud retention is seven days.
- Local tools run without a shell in a temporary directory. The runner restores full headers and verifies every ungapped sequence before publishing output.
- The audit uses two passes and memory proportional to column count and alphabet size. All-gap columns are counted separately and omitted from conservation and entropy means. ID filtering preserves file order. Only slices of at most 25 rows and 120 columns include an inline preview.
- Completed jobs produce `aligned.fasta`, plus `aligned.fasta.gz` for cloud runs. Use `--no-decompress-fasta` for gzip only. Each run writes `alignment_report.json` with SHA-256 hashes, provenance and timing, `report.md` and `reproduce.sh`. The shell script uses a separate replay directory by default. Running a cloud replay submits a new job. For an imported handle without input provenance it resumes the original job.

Read [the architecture](./docs/ARCHITECTURE.md) for measurement definitions and [troubleshooting](./skills/multiple-sequence-alignment/references/troubleshooting.md) for common failures.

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

Install local programs independently, for example `conda install -c malab -c conda-forge supermuscle` or `conda install -c bioconda mafft muscle clustalo`. Use executable paths without shell flags. ReAlign-N needs MAFFT. A legacy FMAlign2 bundle needs its adjacent `ext` directory.

## Development and citation

Run `pytest -v` after installing the dev extra. HTTP tests use `httpx.MockTransport` and local tests launch Python fixture programs. Run `python tools/sync_skill.py` after editing shared QC or the demo, then `python tools/sync_skill.py --check` to verify the portable copy.

Cite **EasyMSA Team. EasyMSA MCP, version 0.1.0.** [Source repository](https://github.com/malabz/easymsa-mcp). Include the actual aligner, analysis parameters, version and [EasyMSA service](https://easymsa.cn/) when applicable. The wrapper and skill are [MIT licensed](./LICENSE). External programs retain their own licenses.
