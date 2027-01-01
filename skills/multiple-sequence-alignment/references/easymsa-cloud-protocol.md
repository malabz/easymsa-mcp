# EasyMSA HTTP v1

The default `EASYMSA_API_BASE_URL` is `https://api.easymsa.cn` and the default `EASYMSA_FRONTEND_BASE_URL` is `https://easymsa.cn`. Keep the API and frontend on the same trusted deployment. Resume checks the saved API origin. Treat status, results and viewer URLs as private bearer links.

## Endpoints

| HTTP request | Request data | Meaning |
| --- | --- | --- |
| `GET /api/health` | None | Service health |
| `GET /api/health/queue` | None | Queue health |
| `GET /api/health/tools` | None | Server tool inventory (including `muscle5: true` for SuperMUSCLE) |
| `POST /api/jobs` | Multipart alignment form | Submit a nucleotide or protein (`algorithm=muscle5`) job |
| `POST /api/realign/jobs` | Multipart aligned FASTA form | ReAlign-N only |
| `GET /api/jobs/{job_id}` | `token` | Status, progress, algorithm, preprocessing and failure |
| `GET /api/jobs/{job_id}/preprocess/result` | `token` | Structured preprocessing diagnostics |
| `GET /api/jobs/{job_id}/preprocess/summary` | `token` | Summary and counts |
| `GET /api/jobs/{job_id}/results/summary` | `token`, `stage` | Summary of selected stage |
| `GET /api/jobs/{job_id}/download/alignment/gz` | `token`, `stage` | Streamed gzip FASTA |

## Multipart submission

Send the following fields for `/api/jobs`. The client provides defaults and JSON encoding.

| Field | Wire value |
| --- | --- |
| `job_name` | Nonempty public ID up to 64 characters. Letters, digits, spaces, underscores, hyphens, parentheses and dots, excluding consecutive dots. Generated when omitted |
| `input_file` | Plain or gzip nucleotide/protein FASTA |
| `preprocess_mode` | `audit` by default, or `filter` when intentional nucleotide removals are acceptable (protein `muscle5` accepts `audit` only) |
| `preprocess_strictness` | `strict`, `normal` (default), `lenient` (nucleotide only) |
| `algorithm` | `auto` (default nucleotide), `muscle5` (SuperMUSCLE protein), `halign3`, `fmalign2_mafft`, `minipoa` or `mafft`. The client maps `supermuscle` to `muscle5` and `halign`, `halign4` or `halign5` to `halign3` |
| `algorithm_params` | JSON object encoded as a string. `thread` sets CPU threads; `muscle5` supports `mode` in `{"auto","align","super5"}`; `mafft` supports `mode`, `maxiterate`, `reorder` |
| `realign_enabled` | Lowercase `true` or `false` (nucleotide only; disallowed with `muscle5`) |
| `realign_pattern` | `1` for `local_then_global`, `2` for `global_then_local` |

For example, the MAFFT parameters `{"mode":"localpair","maxiterate":1000,"thread":2}` select an explicit mode. Use `auto` with an empty object to leave planning to the backend. Thread limits depend on deployment. Anonymous job names avoid leaking study details.

The client reserves the job directory and uses it as `scratch_dir` for temporary gzip uploads. Plain files larger than 32 KiB (32,768 bytes) are compressed on that disk. Plain files up to 32 KiB and existing gzip FASTA pass through. The client reads XZ, bzip2 and supported ZIP/tar members and streams normalized FASTA into a single gzip file. It sends one multipart file per job. The source is unchanged.

Use `prepare_fasta` locally to remove terminal stop markers before submitting proteins. The `gpu` and `gpu_device` parameters apply only to local SuperMUSCLE. Omit both from the multipart form.

Standalone `/api/realign/jobs` accepts just `input_file`, `job_name` and `realign_pattern`. Validate the complete alignment before transfer.

- 2 ≤ sequence count ≤ 2,000.
- All rows must have the same positive width of at most 30,000.
- Row count multiplied by width must be at most 1,000,000.
- First whitespace-delimited IDs must be unique. Every row must contain a residue.
- Accept A, C, G, T, U and the hyphen gap, case-insensitive. T and U cannot coexist. Dots and ambiguous bases fail.

## State, restart and retention

1. HTTP 202 returns `jobId` and `token`. Save `easymsa_job.json` before polling. Keep the job directory private. A missing `expiresAt` can be populated on a later status check.
2. A typical job moves through `queued`, `preprocessing`, `aligning`, optional `realigning` and `packaging`. Some stages may be skipped or pass between polls. Poll the same ID. Never retry a POST because a GET is slow.
3. `wait=False` returns the accepted job. A spent wait budget returns `running` and retains `remote_status` when known. `wait_seconds=0` on resume requests one status check. A client timeout does not cancel the worker. The service execution ceiling is 1,800 seconds.
4. HTTP 200 can still contain `status="failed"`. Inspect `failure.code`, `message` and `details`. Failed jobs and preprocessing warnings trigger best-effort requests for both diagnostic endpoints. Large or sequence-bearing fields are suppressed in tool output.
5. For `completed` jobs inspect `algorithm.resolvedName`, `realignment.status` and stage availability. The client downloads `aligned.fasta.gz` (and streams `aligned.fasta` by default), preserves stage-specific snapshots `aligned.<stage>.fasta.gz` / `aligned.<stage>.fasta` (`stage_alignment_path`) alongside the active output, and in `audit` mode verifies ungapped sequence multisets against the local original input (`input_verification="verified"`).
6. HTTP 410 maps to `JOB_EXPIRED` after expiration or deletion. Retention is seven days. Download before expiration and retain the local report and alignments.

## Selecting the correct stage

- `final` is the selected output. If refinement failed or was skipped, this may be the initial alignment.
- `initial` requests the initial MSA or the uploaded alignment of a standalone refinement.
- `refined` requires a successful refinement with an available refined result. A stage error leaves the job handle usable.

Use `get_msa_job(output_dir=run_dir, stage="initial")` or `easymsa-mcp status -o run --stage initial`. For a separate directory, resume with the original ID and token. Avoid putting tokens into command history or shared logs.

## HashRouter links

Encode each of `job_id` and `token` using `urllib.parse.quote(value, safe="")`. The fragment belongs to the frontend, while API requests carry the token as a query parameter.

```text
{frontend}/#/job/{job_id}?token={token}
{frontend}/#/results/{job_id}?token={token}&stage={stage}
{frontend}/#/results/{job_id}?token={token}&stage={stage}&tab=alignment
```

The corresponding MCP fields are `status_page_url`, `result_page_url` and `viewer_url`. Share the viewer link only where granting job access is intended.
