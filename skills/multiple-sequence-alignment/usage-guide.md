# Using the multiple sequence alignment skill

This skill helps an agent inspect and prepare homologous FASTA records, choose an aligner, track an EasyMSA job and check the resulting alignment. It can also audit an existing alignment or cut out a short region by coordinates.

## What you need

| Task | Prerequisite |
| --- | --- |
| Inspect data or run the **entire 8-command cloud + local workflow** using the skill alone (no MCP or `pip`/`uvx` needed) | Python 3.10+ stdlib and `scripts/easymsa_cli.py` (plus lightweight `scripts/fasta_qc.py`) |
| Run all eight tools over MCP | A local `easymsa-mcp` installation (`uvx easymsa-mcp`) or an MCP client configured to launch it |
| Align DNA, RNA or protein data on EasyMSA | Network access to the configured deployment and permission to upload the data |
| Align locally | A compatible binary on PATH or an absolute executable path configured for the MCP process |
| Align proteins | SuperMUSCLE on either backend. Local compatibility fallbacks include MAFFT, MUSCLE 5 and Clustal Omega |
| Refine locally | ReAlign-N with its sibling `global_realignment` and MAFFT |

Install from the repository with `npx skills add malabz/easymsa-mcp` when it is available. For a local checkout, copy the entire `multiple-sequence-alignment` directory into the agent's skills folder. Preserve the relative paths to the scripts, references and demo. Because `scripts/easymsa_cli.py` uses only the Python 3.10+ standard library, installing the skill alone is enough to run full EasyMSA cloud alignments (including gzip upload, job polling, download, QC, slicing, and viewer links) as well as local CLI aligners even without an MCP server.

### Connect your client

Run `uvx easymsa-mcp` over stdio for full local-file streaming, preparation and hybrid workflows. Pass paths that the local process can read. For pasted FASTA and lightweight cloud jobs, the zero-install remote Streamable HTTP endpoint accepts this client configuration.

```json
{"mcpServers": {"easymsa-cloud": {"url": "https://api.easymsa.cn/mcp"}}}
```

Use the hosted service only for data approved for transfer. The production HTTP API is `https://api.easymsa.cn` and the browser viewer runs at `https://easymsa.cn`.

## Try the local inspector

Run from this directory. The demo consists of twelve synthetic, non-reference fragments with small substitutions and indels.

```sh
python scripts/easymsa_cli.py inspect --demo --json
python scripts/easymsa_cli.py config --default-backend easymsa_cloud --json
python scripts/easymsa_cli.py align assets/demo_viral_nt.fasta -o run-demo --json
python scripts/easymsa_cli.py summarize run-demo/aligned.fasta --json
# Lightweight QC-only helper:
python scripts/fasta_qc.py --demo --json
```

Expect twelve DNA records with nonuniform lengths in the demo. The script runs offline with the standard library alone. It embeds the demo and EasyMSA's 12-level CART selector (`easymsa-halign5-n10000-20261111`), shared with `inspect_fasta` and `easymsa-mcp inspect`.

For DNA/RNA, `selector_decision` explains the result. The demo selects `minipoa` via `out_of_domain_fallback` because it has fewer than 20 rows. At 10,000 nonempty rows the priority rule selects HAlign-5 (`halign3`). Protein inspection always recommends SuperMUSCLE. Check `resolved_local_method` for what will actually run on this machine.

## Prepare the input locally

Use `prepare_fasta` or the installed CLI before choosing a backend. It leaves the original intact. By default it removes terminal `*` even before trailing gaps, assigns unique IDs to repeats and drops empty or all-gap records. It preserves descriptions. Internal stops report a 1-based ungapped position. Investigate these before cloud alignment.

```sh
easymsa-mcp prepare family.faa -o clean.faa.gz --json
easymsa-mcp prepare cohort.fa -o oriented.fa --reverse-complement-ids sample2 sample8
easymsa-mcp inspect oriented.fa --json
```

For confirmed nucleotide corrections, provide original IDs. To check all rows against a trusted first informative reference use `--auto-reverse-complement` or `reverse_complement_ids="auto"`. The inspector only samples pairs. The preparation tool applies the same 7-mer test across the entire file. Use `--strip-gaps` for unaligned output. Keep the generated `.map.json` file with the prepared FASTA. Request `--id-map-path audit.json` for a map even when no records change.

## Choose the default once (`easymsa_cloud` recommended)

The first alignment or refinement requires a choice between **`easymsa_cloud` (Recommended)** and `local`. The cloud option uploads nucleotide or protein data, runs EasyMSA's full Linux C++ `malab` suite with CART routing and optional ReAlign-N refinement, and provides an interactive billion-cell viewer with zero local setup. Local mode runs installed tools offline.

When using `local` mode without a compatible `malab` aligner installed, follow the 4-step order: (1) install via Conda (`-c malab`), (2) build from GitHub source and point `EASYMSA_<TOOL>_BIN` to the compiled executable (see [algorithm-selection.md](./references/algorithm-selection.md)), (3) if local `malab` execution is infeasible, re-confirm whether to run on `easymsa_cloud` (`backend="easymsa_cloud"`), and (4) only as a last resort pass `allow_legacy_local_fallback=True` (`--allow-legacy-local-fallback`) to use legacy third-party aligners.

If you choose local, save that answer with `python scripts/fasta_qc.py --set-default-backend local`. For cloud, use `--set-default-backend easymsa_cloud` instead. The script, CLI and MCP read the same config. Future `auto` calls use it without another question. Set `EASYMSA_CONFIG_PATH` when clients use separate home directories and need the same file. A valid `EASYMSA_DEFAULT_BACKEND` overrides that file.

A single-run override leaves the saved preference unchanged. For confidential data, request `privacy="local_only"`. No automatic fallback sends local work to the cloud.

## Installing local EasyMSA (`malab`) aligners

| Platform | Engine | Command |
| --- | --- | --- |
| Linux, macOS, Windows | SuperMUSCLE | `conda install -c malab -c conda-forge supermuscle` |
| Linux / WSL2 | HAlign-5 (or substitute `halign4`) | `conda install -c malab -c conda-forge -c bioconda halign5` |
| Linux / WSL2 | FMAlign2 | `conda install -c malab -c conda-forge -c bioconda fmalign2` |
| Linux / WSL2 | minipoa | `conda install -c malab -c conda-forge minipoa` |
| Linux / WSL2 | ReAlign-N | `conda install -c malab -c conda-forge -c bioconda realign_n` |

Run inspection again from the same environment as the wrapper. On macOS and Windows, use SuperMUSCLE locally or choose `easymsa_cloud` for approved uploads when a Linux-only engine is needed. On Windows, you can also run both the wrapper and tools inside WSL2.

Local `auto` tries compatible `malab` engines before MAFFT, MUSCLE 5 and Clustal Omega. Only a `mafft_auto` tree prediction puts MAFFT first. For example, with just MAFFT installed, a protein job still recommends SuperMUSCLE, runs MAFFT and returns `legacy_fallback_used=true`. Relay the `promotion_notice` or `recommended_install_hint` with the result. The [routing table](./references/algorithm-selection.md) lists every fallback.

## Run local SuperMUSCLE

For [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) with NVIDIA GPU support, enable `--gpu` and optionally name a zero-based device. The installed executable must be on PATH or configured through `EASYMSA_SUPERMUSCLE_BIN`.

```sh
easymsa-mcp align clean.faa.gz -o family-run --backend local --method supermuscle --gpu --gpu-device 0
easymsa-mcp summarize family-run/aligned.fasta --json
```

For MCP use `run_msa` with `backend="local"`, `method="supermuscle"` and `algorithm_params={"gpu": true, "gpu_device": 0}`. To force a strategy add `"mode": "align"` or `"mode": "super5"`. Auto uses `-align` through 500 rows and `-super5` above 500. Leave GPU settings out of cloud requests.

Read `per_sequence_mismatch_summary` alongside gap rates. Outlier detection compares rows using the cohort median and median absolute deviation (MAD). A divergent family can have high typical mismatch. Inspect flagged rows before excluding them.

## Example prompts

- “Inspect the FASTA at this path. Report strand warnings, length variation and duplicate IDs. Stop after inspection.”
- “Prepare a new protein FASTA with unique IDs and terminal stops removed. Keep the ID map and report any internal stops.”
- “Align these homologous rRNA sequences using my saved choice. Give me the report and, for a cloud job, the private viewer link.”
- “Use local mode just for this protein family. Flag high-mismatch rows and retain the complete alignment.”
- “Resume the job in my run directory. Download the final stage and tell me if refinement succeeded.”
- “Check whether this aligned FASTA fits ReAlign-N. Compare the original with a refined copy in a new directory.”
- “Extract ungapped positions 20 through 55 of reference row1, including insertion columns, for the IDs matching my regex.”

## From input to handoff

1. Inspect the path and verify homology, orientation, IDs, coding frame concerns and privacy.
2. Choose cloud automatic selection or a compatible local method. Read the [decision matrix](./references/algorithm-selection.md) for edge cases.
3. Write each new execution to its own directory. Resume a pending cloud job by that directory. Keep credentials and report links private.
4. Refine only if justified. The [protocol guide](./references/easymsa-cloud-protocol.md) lists limits and result stages.
5. Audit gaps, conservation and outlier rows. Keep the original alignment, reproducibility files and any downstream trimming mask.

For routine problems see the [troubleshooting table](./references/troubleshooting.md). The [agent instructions](./SKILL.md) specify the complete decision process.

When citing this release, use **EasyMSA Team. EasyMSA MCP, version 0.1.7.** Include the actual aligner, version, settings and backend from the run.
