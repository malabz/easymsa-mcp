# Troubleshooting by symptom

Start with the most recent structured result. Preserve the input and job directory until you've identified the cause.

## Check the connection

For full local-file streaming and hybrid workflows, launch `uvx easymsa-mcp` on the machine with the files. The remote endpoint cannot read that machine's paths. For small pasted inputs approved for cloud use, configure the zero-install Streamable HTTP service.

```json
{"mcpServers": {"easymsa-cloud": {"url": "https://api.easymsa.cn/mcp"}}}
```

## Diagnose a result

| Symptom | Likely explanation | Next action |
| --- | --- | --- |
| `preference_required` | Neither a valid saved choice nor an environment default is available | Ask once (recommending `easymsa_cloud` first). Save the user's answer, then retry the original call |
| `inhouse_local_unavailable` | `local` mode was requested, but no compatible `malab` engine is installed locally | Try (1) Conda (`-c malab`), then (2) GitHub source build + `EASYMSA_<TOOL>_BIN`; if neither works, **ask the user again** whether to run on `easymsa_cloud` (`backend="easymsa_cloud"`). Use `allow_legacy_local_fallback=True` only as a last resort |
| Different clients disagree on the default | Different home directories, config overrides or service accounts | Compare `config_path` and `EASYMSA_DEFAULT_BACKEND` in each process. A valid environment setting takes precedence |
| Reset still shows configured | An environment default is active | Remove the environment setting in that client if the user wants to clear it |
| No such input file | The MCP server has a different working directory or filesystem | Provide an absolute path readable by the server. Check container mounts |
| Archive has no FASTA files | Unexpected suffix, nested compression or wrong archive | Provide plain FASTA members with supported extensions or a single compressed FASTA |
| Empty or all-gap row | Missing sequence or a fragment absent from the region | Check the source and review `dropped_empty_ids` after `prepare_fasta` |
| Duplicate IDs despite distinct headers | Only the first whitespace-delimited token is an ID | Run `easymsa-mcp prepare input.fa -o clean.fa` and keep `clean.fa.map.json`. Suffixes skip IDs already in use |
| Mixed alphabet | Protein and nucleotide rows, mixed T/U, or invalid characters | Check source types, split unrelated inputs and resolve ambiguous encodings explicitly |
| Possible reverse complements | Stronger reverse than forward overlap with the sampled reference | Confirm orientation. Pass `--reverse-complement-ids sample2 sample8` to `prepare` for specific nucleotide records. Use `--auto-reverse-complement` to check all rows against a trusted reference |
| Low overlap or many leading gaps | Nonhomologous flanks, fragments, circular origins or domain differences | Check boundaries and orientation. Consider a curated backbone and fragment addition |
| `PROTEIN_LOCAL_REQUIRED` | The requested protein aligner requires a local executable | Install the requested tool and choose local mode. For approved cloud data, choose `auto` or `supermuscle` |
| SuperMUSCLE rejects `*` | The cloud protein service disallows stop markers | Run `easymsa-mcp prepare family.faa -o clean.faa` for terminal stops. Check the reported residue and translation for internal stops. `--allow-internal-stops` retains them for local review |
| GPU option rejected or no device available | The job chose another method, cloud execution or an incompatible build | Use local SuperMUSCLE with `--backend local --method supermuscle --gpu` or `algorithm_params={"gpu": true}`. Check the NVIDIA device index before using `--gpu-device 0`. Omit GPU parameters for CPU use |
| Local preprocessing option rejected | Filtering and strictness overrides belong to nucleotide cloud jobs | Keep `audit` and `normal`. Use `prepare_fasta` for local cleanup |
| Gzip upload runs out of disk space | Temporary compression runs in the job directory | Choose an output directory with free space and check for an existing job before retrying |
| No local tool found | Missing package or different MCP process PATH | Check `available_local_tools` and `recommended_install_hint`. Follow the [Conda table](./algorithm-selection.md) or give a single absolute executable path in the tool override |
| Local auto selected an alternative | The recommended executable was unavailable | Compare `recommended_method` with `resolved_local_method` and relay `promotion_notice`. Keep local-only inputs offline |
| ReAlign-N cannot find `global_realignment` | Incomplete local installation | Keep the helper beside `realign_n`. Point `EASYMSA_REALIGN_N_BIN` to that executable and check the MAFFT installation |
| MAFFT uses a faster strategy | `--auto` changes strategy with dataset size | Examine stderr and method settings. Use a controlled smaller comparison if needed |
| Aligner changed IDs or residues | Incompatible tool version or lossy ambiguity conversion | Inspect the selected command and diagnostics. Compare ungapped sequences and try a compatible program |
| Timeout or excessive memory use locally | Dataset exceeds the selected method's resources | Review the scale rule, available memory and temporary storage. Adjust thread count or local time limit |
| Multipart validation error | Invalid job name, mode, algorithm or parameter object | Check the [wire fields](./easymsa-cloud-protocol.md). Use a fresh public ID and only supported parameters |
| HTTP 200 with `failed` | Worker failed after successful submission | Inspect `failure`, `preprocess_result` and `preprocess_summary`. Resolve the cause before any new job |
| `queued` or `aligning` persists | Work is pending or still active | Resume by directory after a bounded wait. Avoid duplicate submissions |
| Network interrupted after submission | The server may already have accepted the work | Look for `easymsa_job.json` and resume it. If acceptance is uncertain, verify job state before retrying |
| `JOB_EXPIRED` or HTTP 410 | Seven-day retention elapsed or job deleted | Recover local artifacts. Only start a new run if the original input and authorization are available |
| ReAlign-N rejects the input | Gaps, IDs, alphabet, shape or trial limit violation | Check all [trial constraints](./easymsa-cloud-protocol.md). Preserve ambiguous symbols for review |
| Refined stage unavailable | Optional refinement skipped or failed | Check `realignment.status` and retrieve `initial` or `final` |
| Viewer is blank | Expired token, incorrect URL encoding or wrong stage | Use the returned private `viewer_url` and check stage availability |
| Output has uneven rows | The file is unaligned, truncated or in the wrong format | Recover an intact aligned FASTA before interpreting column statistics |
| High mismatch or gap outlier | Divergence, short coverage, misorientation or alignment error | Compare `per_sequence_mismatch_summary` and gap statistics. The thresholds use the median and MAD. Inspect the affected region with a bounded slice |
| Reference slice is wider than its requested interval | Reference gaps fall between the selected residues | Review returned `start_col` and `end_col`. Internal insertions are preserved |
| Missing slice preview | More than 25 rows or 120 columns | Use the written path or narrow the selection |
| Unexpected stops or disrupted frame | Wrong translation table, incomplete CDS or frame-breaking gaps | Review CDS annotations and choose a [codon-aware workflow](./algorithm-selection.md) |

For a support request, provide package version, selected method, status, short redacted diagnostics and dataset dimensions. Remove bearer tokens, private links, sample names and raw sequences.
