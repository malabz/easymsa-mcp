# Troubleshooting by symptom

Start with the most recent structured result. Preserve the input and job directory until you've identified the cause.

| Symptom | Likely explanation | Next action |
| --- | --- | --- |
| `preference_required` | Neither a valid saved choice nor an environment default is available | Ask once. Save the user's answer, then retry the original call |
| Different clients disagree on the default | Different home directories, config overrides or service accounts | Compare `config_path` and `EASYMSA_DEFAULT_BACKEND` in each process. A valid environment setting takes precedence |
| Reset still shows configured | An environment default is active | Remove the environment setting in that client if the user wants to clear it |
| No such input file | The MCP server has a different working directory or filesystem | Provide an absolute path readable by the server. Check container mounts |
| Archive has no FASTA files | Unexpected suffix, nested compression or wrong archive | Provide plain FASTA members with supported extensions or a single compressed FASTA |
| Empty or all-gap row | Missing sequence or a fragment absent from the region | Verify source records. Preserve a record of exclusions |
| Duplicate IDs despite distinct headers | Only the first whitespace-delimited token is an ID | Create stable unique IDs with a reversible mapping, then rerun inspection |
| Mixed alphabet | Protein and nucleotide rows, mixed T/U, or invalid characters | Check source types, split unrelated inputs and resolve ambiguous encodings explicitly |
| Possible reverse complements | Stronger reverse than forward overlap with the sampled reference | Verify orientation and reference choice. Correct confirmed cases on a copy, then inspect again |
| Low overlap or many leading gaps | Nonhomologous flanks, fragments, circular origins or domain differences | Check boundaries and orientation. Consider a curated backbone and fragment addition |
| `PROTEIN_LOCAL_REQUIRED` | Cloud accepts nucleotides only | Install MAFFT or MUSCLE 5, expose its executable to the server and request local execution |
| No local tool found | MCP process inherited a different PATH | Configure an absolute `EASYMSA_MAFFT_BIN` or the appropriate tool override. Give a single executable path |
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
| High mismatch or gap outlier | Divergence, short coverage, misorientation or alignment error | Inspect the affected region with a bounded slice and check biological context |
| Reference slice is wider than its requested interval | Reference gaps fall between the selected residues | Review returned `start_col` and `end_col`. Internal insertions are preserved |
| Missing slice preview | More than 25 rows or 120 columns | Use the written path or narrow the selection |
| Unexpected stops or disrupted frame | Wrong translation table, incomplete CDS or frame-breaking gaps | Review CDS annotations and choose a [codon-aware workflow](./algorithm-selection.md) |

For a support request, provide package version, selected method, status, short redacted diagnostics and dataset dimensions. Remove bearer tokens, private links, sample names and raw sequences.
