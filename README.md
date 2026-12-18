# De novo repeat finder benchmark: imago vs RepeatModeler2 vs EDTA

Reproducible benchmark of three de novo repeat discovery tools on *Saccharomyces
cerevisiae* S288C (R64.1.1), evaluated against the 483 Ty insertions reported by
Carr, Bensasson & Bergman (2012), PLoS ONE 7(11):e50978.

## Contents

```
imago_benchmark/
├── run_all.sh              # orchestrator: setup → data → tools → evaluation
├── data/                   # shipped inputs (byte-identical to the published run)
│   ├── yeast_chr.fa        # NCBI RefSeq GCF_000146045.2_R64, 17 records, 12,157,105 bp
│   ├── carr_s2.txt         # Carr et al. 2012 supplementary S2 (element-level Ty calls)
│   ├── ty_ground_truth.bed # 483 elements: chrom, start(0-based), end, family|structure
│   ├── ty1_train.fa        # 27 full-length Ty1 (chrIV held out) — Experiments B/C
│   └── background.fa       # 7,610 Ty-free 1-kb windows — Experiment C
├── scripts/
│   ├── 00_setup_envs.sh        # mamba envs (rm2, rm415, edta) + Nim/imago build + patches
│   ├── 00_download_data.sh     # re-download inputs from NCBI/PLOS and rebuild BED
│   ├── 01_run_imago.sh         # Experiment A (def=12, undef=0/2/4); --full adds B/C
│   ├── 02_run_repeatmodeler2.sh# RepeatModeler2 library + RepeatMasker 4.1.5 masking
│   ├── 03_run_edta.sh          # EDTA --step all --anno 1 with resume loop
│   ├── 04_evaluate.py          # converts all outputs, computes all metrics
│   └── 05_prepare_corpora.py   # regenerates ty1_train.fa and background.fa
└── work/                   # created at run time: tool outputs and timing files
```

## Run

```bash
bash run_all.sh
```

Requires mamba (conda-forge + bioconda), ~10 GB disk, 8 threads, 16 GB RAM.
Everything installs under `envs/`; no root access needed.

## Methods

- **imago 0.2.0** (github.com/telatin/imago, commit d8de75a, Nim 2.0.8, release build).
  Experiment A: `imago run yeast_chr.fa -d 12 -u {0,2,4} -s double -a 100 --outFmt tsv`
  (self-scoring, abundance metric). Called regions: threshold at the 95th percentile of
  genome-wide scores, merge gaps ≤100 bp, min length 50 bp.
- **RepeatModeler 2.0.9** (bioconda) with RepeatMasker 4.1.5 masking
  (`-xsmall -pa 8 -gff`). The `-LTRStruct` module is attempted for parity but is
  broken in this build (see patches).
- **EDTA 2.3.5** (bioconda): `EDTA.pl --genome yeast_chr.fa --species others
  --step all --threads 8 --anno 1 --repeatmasker <RepeatMasker 4.1.5 dir>`,
  resumed across module failures by linking TEsorter2 outputs (see Patches).

### Evaluation

- Base level: predicted bases inside any ground-truth element (precision) / ground-truth
  bases covered (recall). imago additionally gets a precision–recall curve from its
  continuous scores (base-level AUPRC 0.381 at 12/4 vs 0.034 random).
- Element level: an element counts as detected if ≥50% of its length is covered.
- Ground truth: Carr et al. S2, mapped to R64 (verified: 48/51 full-length elements
  overlap the RefSeq annotation ≥90%, boundary offsets ≤8 bp).

### Results reproduced by this package

| Tool | Wall time | Peak RSS | Base prec/rec | Element recall | Full recall |
|---|---|---|---|---|---|
| imago (12/4, q0.95) | 21 s | 865 MB | 44.0% / 64.6% | 196/483 (40.6%) | 44/51 |
| RepeatModeler2 + RepeatMasker | 425 s + 34 s | 1.05 GB | 22.6% / 5.2% | 46/483 (9.5%) | 2/51 |
| EDTA | ~20 min | 2.4 GB | 74.7% / 91.1% | 331/483 (68.5%) | 50/51 |

imago learned Ty1 models (Experiments B/C, `01_run_imago.sh --full`): Ty1-base AUPRC
0.869 (prevalence) / 0.861 (log-ratio); all 5 held-out chrIV full Ty1 elements detected
at ~20× background.

## Patches applied to dependencies (all in 00_setup_envs.sh / 03_run_edta.sh)

| ID | Problem | Fix |
|---|---|---|
| P1 | TEsorter2 HMM database has trailing `;` on GA/TC/NC lines; nhmmer rejects it | strip trailing semicolons from `tesorter2/database/*.hmm` |
| P2 | TEsorter2 partition planner emits empty partitions; pyfastx rejects empty FASTA | skip zero-size partitions in `tesorter2/partition.py` |
| P3 | EDTA 2.3.5 expects `<fa>.rexdb.cls.tsv`; TEsorter2 writes `<fa>.TEsorter2.rexdb.cls.tsv` (and un-prefixed variants) | symlink between modules, resume EDTA with `--overwrite 0` |
| P4 | RepeatMasker 4.2.6 requires a FamDB h5 even for `-lib` runs | use RepeatMasker 4.1.5 for custom-library masking; pass `--repeatmasker` to EDTA |
| P5 | LTR_retriever 3.0.8 silently fails parsing LTRharvest candidates in RM2 2.0.9 | **unfixed** — RM2's `-LTRStruct` module therefore produced no LTR families; default-configuration RM2 is what the benchmark reports |

## Known limitations

- EDTA's final statistics file (`.fa.stat`) fails; the annotation GFF3 is complete and is
  what is evaluated.
- EDTA wall time is the sum of module runs across resumes; a clean single run on this
  genome is ~15–20 min.
- imago's de novo threshold (95th percentile) was calibrated from the score distribution;
  the evaluation script exposes it as `--q` for sensitivity analysis.
- imago 0.2.0's `compare` subcommand writes float log-ratios bit-cast into uint32 matrix
  slots; log-ratio results here are computed from the built matrices in Python (see
  01_run_imago.sh note).
