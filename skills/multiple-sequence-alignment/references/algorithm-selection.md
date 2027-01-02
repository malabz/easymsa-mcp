# Selecting an alignment strategy

Start with homology, locus boundaries and orientation. Very different lengths can reflect partial sequences, different domains or assembly artifacts. Equal length alone says little about positional homology. Keep input identifiers stable across all methods.

## EasyMSA CART selector

`inspect_fasta`, `easymsa-mcp inspect` and the portable [fasta_qc.py](../scripts/fasta_qc.py) run the same trained 12-level, 115-leaf tree locally. The model is `easymsa-halign5-n10000-20261111` (selector `0.4.2-halign5-n10000-20261111`). Inspection requires no upload. Protein cohorts always receive a SuperMUSCLE recommendation, with `align` through 500 rows and `super5` above. Mixed, empty and invalid inputs need correction. Alignment requires at least two nonempty records.

For DNA/RNA, read `selector_decision` for the eight measured features, route, selected plan, training-domain flag and leaf probabilities. The first matching row governs selection.

| Condition | `selection_route` | Plan |
| --- | --- | --- |
| At least 10,000 nonempty records, regardless of length | `forced_n_gte_10000` | `halign5` |
| Within the training domain of 20–10,000 records and median ungapped length 127–10,073 | `decision_tree` | Follow each split left at or below its threshold, right otherwise. Use the leaf's stored prediction. |
| 3,000–9,999 records, median above 10,073 and at most 1,000,000, length SD / median ≤ 0.02 and mean similarity ≥ 0.99 | `guarded_out_of_domain` | `halign5` |
| All other out-of-domain cohorts, including the 12-row demo | `out_of_domain_fallback` | `minipoa` |

At exactly 10,000 rows the priority rule can apply even when `in_domain` is true. Only tree predictions include normalized class counts. The largest count can differ from the stored prediction.

The `uniform-jaccard-2000-v1` features use nonempty ungapped rows with U treated as T.

- **Cohort statistics** include record count, exact median length, sample SD of lengths and sample SD of per-row canonical GC fractions. A row with no canonical bases contributes a GC fraction of zero.
- **5-mer statistics** use up to 2,000 records sampled uniformly by reservoir sampling with seed 42. Each record contributes its set of distinct unambiguous 5-mers across the full sequence. `kmer_distinct` counts their union. `kmer_diversity` divides that count by the sum of set sizes, or returns zero for an empty union.
- **Pairwise similarity** gives the mean and sample SD of set Jaccard scores over up to 2,000 distinct unordered pairs sampled uniformly with seed 42. Two empty sets score one. With no pairs, the mean is one. An SD with fewer than two observations is zero. The separate 7-mer strand check below has its own sample limit.

## Two-tier local fallback order

Read each row from left to right. Local `method="auto"` chooses the first installed compatible program. The in-house `malab` engines form Tier 1. The legacy compatibility engines form Tier 2. A `mafft_auto` prediction puts MAFFT first if it is available.

| Inspection plan | `recommended_method` | First choice and in-house alternatives | Remaining legacy fallbacks |
| --- | --- | --- | --- |
| Protein | `supermuscle` | SuperMUSCLE | MAFFT → MUSCLE 5 → Clustal Omega |
| `halign5` | `halign5` | HAlign → minipoa → FMAlign2 → SuperMUSCLE | MAFFT → MUSCLE 5 → Clustal Omega |
| `fmalign2_mafft` | `fmalign2_mafft` | FMAlign2 → HAlign → minipoa → SuperMUSCLE | MAFFT → MUSCLE 5 → Clustal Omega |
| `minipoa` | `minipoa` | minipoa → SuperMUSCLE → HAlign → FMAlign2 | MAFFT → MUSCLE 5 → Clustal Omega |
| `mafft_auto` | `mafft`, mode `auto` | MAFFT `--auto` → minipoa → SuperMUSCLE → HAlign → FMAlign2 | MUSCLE 5 → Clustal Omega |

`recommended_tool_available` checks the specific binary. `inhouse_tool_available` checks for any compatible in-house initial aligner. `resolved_local_method` previews the installed choice or returns `null`. ReAlign-N is reserved for nucleotide refinement. Explicit local methods require their own executable. A failed command stops the run.

When running in `local` mode (`privacy="default"`) with `method="auto"`, if the recommended engine belongs to the `malab` suite and **no** compatible `malab` executable is installed locally (`inhouse_tool_available=false`), `run_msa` (and `refine_alignment` without `realign_n`) returns `status="inhouse_local_unavailable"` instead of silently falling back to MAFFT/MUSCLE/ClustalO. Follow this strict 4-step order:

1. **Conda (`-c malab`)**: Install the prebuilt `malab` package if Conda/Mamba is convenient.
2. **Build from GitHub source**: If Conda is unavailable or on an architecture without prebuilt Conda binaries (e.g. Intel macOS or ARM64 Linux), compile from source (table below) and set `EASYMSA_<TOOL>_BIN`.
3. **Re-ask whether to run on `easymsa_cloud` (Recommended)**: If local `malab` execution is still unavailable, ask the user whether to run on remote `easymsa_cloud` (`backend="easymsa_cloud"`).
4. **Legacy local fallback (last resort only)**: Only after Conda, source build, and `easymsa_cloud` are all declined or impossible, pass `allow_legacy_local_fallback=True` (CLI `--allow-legacy-local-fallback`) to permit MAFFT, MUSCLE 5 or Clustal Omega. (`privacy="local_only"` already rules out cloud transfer and allows offline legacy fallback when no `malab` binary is available.)

If automatic selection uses a legacy engine in place of a recommended in-house one, `legacy_fallback_used` is true. A switch from a nucleotide specialist to SuperMUSCLE sets it to false. Both cases include `inhouse_recommended_method` and `promotion_notice`. Relay the advice separately from the Methods summary. Cloud `auto` still resolves the nucleotide method on the server. Record `algorithm.resolvedName` and any refinement fallback for the actual cloud run.

## Installing `malab` engines: Conda first, then GitHub source build

### 1. Cross-platform Conda installation (`-c malab`)

| Engine | Linux / WSL2 (`glibc >= 2.17`) | Native macOS / Windows | Conda command |
| --- | --- | --- | --- |
| SuperMUSCLE | Yes | Yes (`osx-arm64`, `win-64`) | `conda install -c malab -c conda-forge supermuscle` |
| Full Linux `malab` suite | Yes | No | `conda install -c malab -c conda-forge -c bioconda supermuscle halign5 fmalign2 minipoa realign_n` |
| HAlign-5 | Yes | No | `conda install -c malab -c conda-forge -c bioconda halign5` |
| HAlign-4 | Yes | No | `conda install -c malab -c conda-forge -c bioconda halign4` |
| FMAlign2 | Yes | No | `conda install -c malab -c conda-forge -c bioconda fmalign2` |
| minipoa | Yes | No | `conda install -c malab -c conda-forge minipoa` |
| ReAlign-N | Yes | No | `conda install -c malab -c conda-forge -c bioconda realign_n` |

### 2. Building from GitHub source (no Conda or `sudo` required)

When Conda is unavailable, restricted, or lacking a prebuilt binary for the host CPU/OS (such as Intel macOS, ARM64 Linux, or Windows MSYS2), clone the upstream repository, compile in user space, and either prepend the output directory to `PATH` or set the corresponding `EASYMSA_<TOOL>_BIN` variable:

| Engine & supported source targets | Official GitHub repository | User-space build commands | Output binary & environment variable |
| --- | --- | --- | --- |
| **SuperMUSCLE**<br>Linux (CPU / CUDA 12), macOS (ARM64 & Intel with Homebrew `libomp`), Windows (MSYS2 UCRT64) | https://github.com/pinglu-zhang/SuperMUSCLE | `git clone https://github.com/pinglu-zhang/SuperMUSCLE.git && cd SuperMUSCLE`<br>• Linux/MSYS2 CPU: `make -j"$(nproc)" CPU_ONLY=1 PORTABLE=1` (drop `CPU_ONLY=1` with CUDA 12)<br>• macOS: `brew install libomp && make -j"$(sysctl -n hw.ncpu)" CPU_ONLY=1 PORTABLE=1` | `bin/supermuscle` (`.exe`)<br>`EASYMSA_SUPERMUSCLE_BIN` |
| **HAlign-5**<br>Linux (C++20, CMake ≥ 3.28, OpenMP, zlib, libcurl; `minipoa` or `mafft` on `PATH`) | https://github.com/pinglu-zhang/HAlign-5 | `git clone https://github.com/pinglu-zhang/HAlign-5.git && cd HAlign-5 && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DHALIGN5_NATIVE_ARCH=OFF && cmake --build build --target halign5 -j 4` | `build/halign5`<br>`EASYMSA_HALIGN_BIN` |
| **FMAlign2**<br>Linux & Windows MSYS2/MinGW (GCC ≥ 9, `make`; `mafft` on `PATH`) | https://github.com/malabz/FMAlign2 | `git clone https://github.com/malabz/FMAlign2.git && cd FMAlign2 && make -j && make install PREFIX="$HOME/.local"` | `$HOME/.local/bin/fmalign2`<br>`EASYMSA_FMALIGN2_BIN` |
| **minipoa**<br>Linux (CMake ≥ 3.9, C11/C++11, zlib, OpenMP; auto-detects AVX2/SSE4.1) | https://github.com/NCl3-lhd/minipoa | `git clone https://github.com/NCl3-lhd/minipoa.git && cd minipoa && cmake -S . -B build && cmake --build build -j 4` | `build/bin/minipoa`<br>`EASYMSA_MINIPOA_BIN` |
| **ReAlign-N**<br>Linux / WSL2 (GCC ≥ 9.4, `make`; `mafft` on `PATH`) | https://github.com/malabz/ReAlign-N | `git clone https://github.com/malabz/ReAlign-N.git && cd ReAlign-N && make && make -C src/global_realignment && cp src/global_realignment/bin/Release/global_realignment .` | `./realign_n` (keep `global_realignment` beside it)<br>`EASYMSA_REALIGN_N_BIN` |

Run the wrapper in the same environment. On Linux (`glibc >= 2.17`) or WSL2, install all five engines together via `conda install -c malab -c conda-forge -c bioconda supermuscle halign5 fmalign2 minipoa realign_n`. Discovery tries `halign5`, `halign4`, then `halign`, and local runs report the actual HAlign generation discovered (`halign5`, `halign4` or `halign3`), while cloud submissions map all HAlign aliases to `algorithm=halign3`. Local `halign5` also accepts `msa_tool` (`minipoa`, `mafft`, `clustalo`), `insertion_merge` (`reference`, `reference-guided`, `msa`, `external-msa`) and boolean `enable_wfa` in `algorithm_params`. Set `EASYMSA_HALIGN_BIN` to pin an executable. For data approved for upload, `backend="easymsa_cloud"` provides the engines without local installation. Private runs stay local.

## Interpreting the inspector

- `lengths` counts aligned symbols, including gaps. Quartiles use linear interpolation and standard deviation uses the population denominator.
- Nucleotide ambiguity supports IUPAC codes. GC uses canonical A/C/G/T/U in the denominator. The inspector treats `.` and `-` as gaps.
- Protein-like letters outside the nucleotide alphabet and `.faa` input help identify proteins. Short amino acid strings entirely within the IUPAC nucleotide alphabet can be ambiguous. Supply a correctly named `.faa` for known proteins on either backend.
- The default compares at most 200 records with the first reference having informative 7-mers. It uses the first and last 16,384 symbols for longer rows. Increase `sample_pairs` up to 2,000 for more comparisons.
- The top-level `kmer_similarity` averages Jaccard overlap of distinct unambiguous 7-mers, using the better strand for nucleotides. It is sensitive to repeats, short rows, ordering and word length. It cannot be read as percent identity.
- A strand flag requires at least three reverse matches, more than twice the forward matches and at least 25% overlap relative to the smaller word set. Check the reference's orientation too.
- `cds_hint` requires at least 80% of rows to resemble an intact standard-code reading frame with start, terminal stop, no internal stop and length divisible by three. Alternative genetic codes, partial CDS and introns can defeat the heuristic.

## Algorithm parameters and specialist modes

Use `run_msa` with `algorithm_params` or CLI `--algorithm-params` for supported modes. The tables also describe native flags for specialist workflows. Keep the command, software version and inputs alongside the resulting FASTA.

### MAFFT

| Strategy | Useful when | Native flags |
| --- | --- | --- |
| L-INS-i | Small sets with conserved local motifs and variable flanks | `--localpair --maxiterate 1000` |
| G-INS-i | Similar lengths and global homology throughout | `--globalpair --maxiterate 1000` |
| E-INS-i | Several alignable blocks separated by large insertions | `--genafpair --ep 0 --maxiterate 1000` |
| FFT-NS-2 | A fast progressive baseline for larger sets | `--retree 2 --maxiterate 0` |
| Automatic | Resource-sensitive exploration | `--auto` |
| Add full-length records | Existing curated alignment plus new homologs | `--add new.fa existing.fa` |
| Add fragments | Partial queries on a full-length backbone | `--addfragments partial.fa existing.fa` |
| Check strand | Orientation varies and strand correction is intended | `--adjustdirection input.fa` |

An automatic `mafft_auto` selection runs `--auto` even on small cohorts. Explicit MAFFT requests and legacy fallbacks default to L-INS-i below 200 rows and `--auto` otherwise. Select `localpair`, `globalpair`, `fast` or `auto` with `mode`. Pair modes default to 1,000 iterations. Fast defaults to zero. Use `maxiterate` (0–1,000) for a specific count in these modes. Supplying only an iteration count at 200 or more rows selects `--retree 2`. Explicit `auto` leaves the strategy to MAFFT. Set `reorder` to true to permit row reordering. Other native strategies in the table require an external invocation.

When adding records, existing columns can move as new sites appear. `--keeplength` can discard insertions to preserve the coordinate system. `--mapout` records correspondence. Direction correction can prefix changed identifiers with `_R_`. Preserve an ID map and compare strand flags afterward. See the [MAFFT manual](https://mafft.cbrc.jp/alignment/software/manual/manual.html), [sequence addition guide](https://mafft.cbrc.jp/alignment/software/addsequences.html) and [direction options](https://mafft.cbrc.jp/alignment/software/adjustdirection.html).

### Protein alternatives and uncertainty

| Tool | Role | Limit |
| --- | --- | --- |
| [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) | Default protein engine on EasyMSA cloud (`algorithm=muscle5`) and preferred local CLI (`conda install -c malab -c conda-forge supermuscle`). Local auto uses `-align` through 500 rows and `-super5` above 500. Optional acceleration uses `--gpu` and `--gpu-device` locally | Cloud rejects stop markers (`*`) and GPU parameters. Local Super5 also accepts nucleotide input with `-nt` |
| [MUSCLE 5](https://drive5.com/muscle5/manual/cmd_align.html) | `-align` for up to 1,000 rows in this wrapper. Native `-stratified` generates replicates for sensitivity analysis | An ensemble needs separate handling before FASTA audit |
| [MUSCLE Super5](https://drive5.com/muscle5/manual/cmd_super5.html) | `-super5` for more than 1,000 rows | Full stratified ensembles require the regular align command |
| [Clustal Omega](https://github.com/GSLBiotech/clustal-omega/blob/master/README) | Scalable protein baseline with FASTA output | Compare ambiguous blocks with an independent method |
| [T-Coffee](https://tcoffee.org/Projects/tcoffee/documentation/index.html) | Consistency-based comparison, including structural constraints | Reserve for tractable, curated sets |
| Foldseek and [FoldMason](https://github.com/steineggerlab/foldmason) | Structure search and multiple structure alignment when sequence similarity is weak | Confirm comparable domains and structure quality |

Below about 20% pairwise protein identity, inspect structural evidence and alignment uncertainty before interpreting individual columns. This threshold is a rule of thumb.

### Coding sequences and downstream work

For dN/dS with PAML or HyPhy, confirm the translation table, orthology, sequence IDs and frame first. [PAL2NAL](https://doi.org/10.1093/nar/gkl315) projects an amino acid alignment onto matching coding sequences. [PRANK](https://ariloytynoja.github.io/prank-msa/) supports evolutionary codon alignment. [MACSE](https://academic.oup.com/mbe/article/35/10/2582/5079334) explicitly models frameshifts and stops. Investigate disruptions and document decisions before fitting a codon model.

For phylogenetic sensitivity checks, keep the original MSA and compare an independently trimmed copy. [ClipKIT](https://github.com/JLSteenwyk/ClipKIT) offers phylogenetically informed site selection and [trimAl](https://github.com/inab/trimal) offers automated and threshold-based trimming. Save retained site indices and compare coverage and tree support under the same inference settings. Apply codon masks in triplets. Do not discard descriptive gap-rich regions solely because they pass an outlier threshold.
