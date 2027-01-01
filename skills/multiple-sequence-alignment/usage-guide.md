# Using the multiple sequence alignment skill

This skill helps an agent inspect homologous FASTA records, choose an aligner, track an EasyMSA job and check the resulting alignment. It can also audit an existing alignment or cut out a short region by coordinates.

## What you need

| Task | Prerequisite |
| --- | --- |
| Inspect data or remember a default using the skill alone | Python 3.10+ and the complete skill folder |
| Run all seven tools | A local `easymsa-mcp` installation or an MCP client configured to launch it |
| Align nucleotide data on EasyMSA | Network access to the configured deployment and permission to upload the data |
| Align locally | A compatible binary on PATH or an absolute executable path configured for the MCP process |
| Align proteins | Local MAFFT, MUSCLE 5 or Clustal Omega |
| Refine locally | ReAlign-N and its MAFFT dependency |

Install from the repository with `npx skills add malabz/easymsa-mcp` when it is available. For a local checkout, copy the entire `multiple-sequence-alignment` directory into the agent's skills folder. Preserve the relative paths to the script, references and demo. Installing the skill alone supplies inspection and workflow instructions. It does not install the server or aligner binaries.

## Try the local inspector

Run from this directory. The demo consists of twelve synthetic, non-reference fragments with small substitutions and indels.

```sh
python scripts/fasta_qc.py --demo --json
python scripts/fasta_qc.py --show-preference
python scripts/fasta_qc.py --input data/cohort.fasta.gz --json
```

Expect twelve DNA records with nonuniform lengths in the demo. The script uses only the Python standard library. It never submits data.

## Choose the default once

The first alignment or refinement requires a choice between `easymsa_cloud` and `local`. The cloud option uploads nucleotide data and provides an interactive viewer. Local mode runs installed tools offline. Protein inputs stay local regardless of the default.

If you choose local, save that answer with `python scripts/fasta_qc.py --set-default-backend local`. For cloud, use `--set-default-backend easymsa_cloud` instead. The script, CLI and MCP read the same config. Future `auto` calls use it without another question. Set `EASYMSA_CONFIG_PATH` when clients use separate home directories and need the same file. A valid `EASYMSA_DEFAULT_BACKEND` overrides that file.

A single-run override leaves the saved preference unchanged. For confidential data, request `privacy="local_only"`. No automatic fallback sends local work to the cloud.

## Example prompts

- “Inspect the FASTA at this path. Report strand warnings, length variation and duplicate IDs. Stop after inspection.”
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
