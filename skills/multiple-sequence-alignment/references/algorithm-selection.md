# Selecting an alignment strategy

Start with homology, locus boundaries and orientation. Very different lengths can reflect partial sequences, different domains or assembly artifacts. Equal length alone says little about positional homology. Keep input identifiers stable across all methods.

## Advisory routing versus execution

EasyMSA cloud `algorithm=auto` runs its adaptive decision tree (CART). The inspection rules below are transparent client heuristics. They do not reproduce the service's learned thresholds. Record `algorithm.resolvedName` and any refinement fallback when reporting an actual cloud run.

| Data and priority order | Inspection recommendation | What to verify |
| --- | --- | --- |
| Empty, mixed, invalid or fewer than two informative rows | Resolve input issues | Characters, file type, strand and record boundaries |
| Protein at any scale | [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) (EasyMSA cloud `algorithm=muscle5` or local `supermuscle`), MAFFT, MUSCLE 5 or Clustal Omega | Stop markers (`*`), domain homology, fragments and downstream need for codon coordinates |
| DNA/RNA, at least 10,000 records | HAlign (`halign3`), even if long | High-throughput guard. Check divergence before relying on conserved anchors |
| Remaining DNA/RNA with median length ≥15,000 | FMAlign2 with MAFFT (`fmalign2_mafft`) | Long homologous spans and collinearity. Check inversions and different circular origins |
| ≥200 nucleotide records, overlap ≥0.65 | HAlign | Check whether repetitive sequence inflates overlap |
| ≥200 shorter nucleotide records, overlap 0.15–0.65 or unavailable | minipoa | Inspect indel-rich regions and ordering sensitivity |
| Remaining small or divergent sets | MAFFT | Confirm homology and inspect the most divergent rows |

The order matters. Exact 0.65 follows the HAlign branch. Local automatic execution prefers an available recommended program, then compatible alternatives. Specify `method` when the choice is scientifically important. Inspect the resulting command. An explicit unavailable method fails with installation guidance.

## Interpreting the inspector

- `lengths` counts aligned symbols, including gaps. Quartiles use linear interpolation and standard deviation uses the population denominator.
- Nucleotide ambiguity supports IUPAC codes. GC uses canonical A/C/G/T/U in the denominator. The inspector treats `.` and `-` as gaps.
- Protein-like letters outside the nucleotide alphabet and `.faa` input help identify proteins. Short amino acid strings entirely within the IUPAC nucleotide alphabet can be ambiguous. Supply a correctly named `.faa` for known proteins on either backend.
- The default compares at most 200 records with the first reference having informative 7-mers. It uses the first and last 16,384 symbols for longer rows. Increase `sample_pairs` up to 2,000 for more comparisons.
- The similarity score averages Jaccard overlap of distinct unambiguous words, using the better strand for nucleotides. It is sensitive to repeats, short rows, ordering and word length. It cannot be read as percent identity.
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

The local wrapper defaults to L-INS-i below 200 rows and `--auto` otherwise. Select `localpair`, `globalpair`, `fast` or `auto` with `mode`. Pair modes default to 1,000 iterations. Fast defaults to zero. Use `maxiterate` (0–1,000) for a specific count in these modes. Supplying only an iteration count at 200 or more rows selects `--retree 2`. Explicit `auto` leaves the strategy to MAFFT. Set `reorder` to true to permit row reordering. Other native strategies in the table require an external invocation.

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
