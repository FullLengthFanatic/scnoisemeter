# Changelog

Metric definitions are versioned deliberately: a change in how a flag is
detected can move a reported value by orders of magnitude, so `cohort` refuses
to pool result sets silently across versions. Any release that alters a
reported number says so here.

## Unreleased

### Fixed

- A run no longer stops when the FANTOM5 CAGE peak atlas cannot be downloaded.
  With the default `--tss-db fantom5` and an empty cache, a server that did not
  answer ended the run with an error; the RIKEN server did not answer on 18
  and 19 December 2026. The run now shows a warning and continues without
  the TSS metrics, as with `--tss-db none`. `--offline` with an empty cache
  still stops, as before.

- An annotation cache that cannot be loaded is rebuilt. The cache next to the
  GTF is a pickle, and one written by another environment could fail to load
  (it asked for a package that the current environment did not have), which
  stopped the run. No reported value changes.

### Docs

- The README states the system requirements (Linux, the Python versions of the
  automatic tests, the packages with their minimal versions, install time and
  memory) and has a Demo section that points to `tests/benchmark/`, with its
  expected result, run time and memory as measured with 0.11.0. The run time in
  `tests/benchmark/README.md` is corrected to the measured one. No reported
  value changes.

- The README screenshots and the white paper's example table come from a
  0.11.0 run of the same Kinnex sample, with the same arguments. They were
  from 0.10.0. Only the internal-priming values differ: `polya_priming_frac`
  reads 55.34% instead of 2.31%, because the default `--priming-criterion
  count` flags the reads labelled templated, and the table gains
  `priming_templated_frac` (65.18%). Every other value is unchanged. Two
  previews also show the 0.11.0 report wording for intergenic hotspots.

## 0.11.0 - 2026-11-25

### Reported values that change

The values below come from whole-library runs of two libraries, under 0.10.0
and under the 0.11.0 defaults. A check on sub-regions of chr21 and chr22 of
the same libraries gave the same pattern.

- **The internal-priming flag takes the definition of flight-polyafilter-bench
  by default.** Under the new default `--priming-criterion count`,
  `n_polya_priming` and `polya_priming_frac` count the reads whose priming
  site was observed and labelled templated: 8 or more adenines in the 20 nt of
  reference downstream of the site. Through 0.10.0 they counted the reads with
  6 or more consecutive adenines in the 20 bp past the alignment end on `+`
  (T's before it on `-`), tested on every read. `--priming-criterion a_run`
  reproduces 0.10.0, and a run that named any criterion gets the values it
  got before.
  - 10x 3' v4, retinal organoid cells (1179), whole library, 573,890,175
    reads: `n_polya_priming` 11,447,261 to 717,246, `polya_priming_frac`
    1.995% to 0.125%. Under `a_run` every read was tested at its alignment
    end. Under `count` only the 1,479,475 reads with an observed site can be
    flagged.
  - PacBio Kinnex long reads of a FLIGHT-seq library from the same cell pool
    (BD67), whole library, 61,074,922 reads: `n_polya_priming` 992,854 to
    22,392,047, `polya_priming_frac` 1.626% to 36.663%. The aligner often
    aligns the templated adenines, so the alignment end, and the old window
    with it, lies past them. `count` starts the window where the terminal A
    run starts.
  - Everything built from the same per-read flag moves with it: the per-cell
    `n_polya` of `cell_metrics.tsv` (1179: 174,707 of its 307,675 barcodes,
    those with 10 or more classified reads, change; column sum 11,032,681 to
    702,541), `median_polya_rate` of `cluster_metrics.tsv`, `n_polya_priming`
    of `per_well_metrics.tsv`, the "Internal polyA priming" bar of the HTML
    report and the `cohort` tables.
- **`three_prime_anchored_frac` moves only with
  `--anchor-veto-internal-priming`.** The veto drops the reads flagged for
  internal priming from the 3' anchor. Under `count` those are the reads
  labelled templated, never a read without an observed site.
  `both_ends_anchored_frac` and `full_length_read_frac` move with it.
  `three_prime_at_pas_site_frac` does not, because the veto does not apply to
  the PAS-restricted subset. Without the veto, the default, no anchoring
  fraction moves.
- **New counts: the priming label of each read with an observed site.** The
  site is the benchmark's, chosen by the new `--priming-site-rule`. `clip`
  (short reads) is the alignment end of a read whose `pa` tag, or without one
  its 3' soft clip, counts 20 or more adenines (in the clip also 90% of its
  bases). `a_run` (long reads) is where the terminal A run starts, aligned
  adenines included: 10 or more, one non-adenine allowed. `auto`, the
  default, picks by platform, and `run_pipeline` called without a rule
  resolves it the same way. The label reads the 20 nt of reference
  downstream of the site: 8 or more adenines templated, 4 or fewer
  non-templated, 5 to 7 ambiguous. Every criterion computes it.
  - `read_metrics.tsv` and `per_well_metrics.tsv` gain
    `n_priming_site_observed`, `n_priming_templated`,
    `n_priming_nontemplated` and `n_priming_ambiguous`, empty without
    `--reference`. `read_metrics.tsv` gains `priming_templated_frac`,
    `priming_nontemplated_frac` and `priming_ambiguous_frac`, each label's
    share of the reads with a site, written as `not observable` without
    `--reference` or when no read has a site. The MultiQC JSON carries
    `n_priming_site_observed` and the three shares, left out without
    `--reference` and null when no read has a site.
  - 1179, whole library: 1,479,475 reads with a site,
    `priming_templated_frac` 48.48% (non-templated 28.25%, ambiguous
    23.27%). The benchmark's per-read share over the `pa`-tagged reads is
    48.85%. The gap is 12,479 reads with a poly(A) soft clip and no `pa` tag,
    which `clip` counts and the benchmark's 10x tables leave out. The
    benchmark reports 10x shares per molecule, at MAPQ 255 and in called
    cells: 48.40% for this library. Duplicates, MAPQ and cell calling make
    the step from its per-read share.
  - BD67, whole library: 54,002,545 reads with a site,
    `priming_templated_frac` 41.46% (non-templated 35.89%, ambiguous
    22.65%). The benchmark's long-read sites cover chr1-22 and chrX. There
    scNoiseMeter finds 51,197,024 reads with a site, 40.95% templated,
    against 41.17% over the benchmark's long-read sites
    (`long_read_sites.parquet`, weighted by accepted reads). That share is
    computed here, not one the benchmark reports: its BD67 share, 19.4%, is
    over short-read molecules. The benchmark counts only reads at MAPQ
    20 or more with 30 nt of bead sequence after the run; with those filters
    on the same reads the two shares are equal. The other 2,805,521 reads
    with a site lie on chrM and chrY, 50.90% templated.
- **`run_info.json` records the site rule and the label definition.** Its
  `priming` block gains `site_rule` (the rule in use, after `auto` resolves),
  `definition_source` (`flight-polyafilter-bench 1.2.0`), `templated_min`,
  `nontemplated_max` and `label_window`. `cohort` now also compares the site
  rule where it overrides the one `auto` gives the sample's platform, and the
  label definition under `count`. A cohort that pools 0.10.0 results with
  0.11.0 defaults gets the "different polyA settings" warning next to the
  version warning.
- **Two new `qc.json` checks**, both errors: `priming_labels_sum_to_site_reads`
  (the three label counts sum to `n_priming_site_observed`) and
  `priming_site_reads_not_above_classified` (`n_priming_site_observed` does
  not exceed `n_reads_classified`). Neither runs without `--reference`, so
  `n_checks` grows by two with a reference and stays as it was without.
- **What does not move.** The read and base fractions of every category,
  `intergenic_hotspot` (a locus signature: its A-run rule is the same under
  every `--priming-criterion`), `n_polya_tail` and `polya_tail_frac` (reads
  whose 3' soft clip starts with 8 or more adenines), and the anchoring
  fractions without the veto. On both whole libraries, the values 0.10.0
  wrote to `read_metrics.tsv`, the MultiQC JSON, `qc.json` and
  `cell_metrics.tsv` are identical under the defaults apart from the values
  named here and `n_checks`. Under `--priming-criterion a_run` they are
  identical apart from `n_checks` on the chr21-22 sub-regions of both
  libraries and on the test fixtures.

### Removed

- Four constants nothing used: `POLYA_HEXAMERS`, `POLYA_HEXAMERS_STRICT`,
  `POLYA_HEXAMER_MIN_DIST` and `POLYA_HEXAMER_MAX_DIST`. The hexamer evidence
  comes from column 11 of the PolyASite atlas, not from a motif scan.

### Corrected

- The module docstrings of `classifier.py`, `constants.py` and
  `annotation.py` described the pre-0.7 classifier: a one-base overlap rule,
  a single shared-gene set, and a three-minute annotation build with a 75 MB
  cache. They now describe the gates, the base order, the two shared sets,
  and the measured build (about six minutes for GENCODE v45, 18 MB cache).

## 0.10.0 - 2026-11-13

### Reported values that change

- **A base in a sense intron counts as intronic, even inside an antisense
  exon.** An exon on the other strand used to outrank an intron on the read's
  own strand. A read inside an intron of one gene that lay on an exon of a
  gene on the opposite strand was `exonic_antisense`. Unspliced RNA of the
  host gene explains such a read without an artifact, so the sense intron now
  ranks first. `exonic_antisense` is left with exons that have no gene on the
  read's strand.
  - Kinnex example (37.4 M reads, whole cells): `exonic_antisense` goes from
    0.743% to 0.507% of reads and from 0.969% to 0.589% of bases.
    `intronic_pure` 13.81% to 13.96%, `intronic_boundary` 3.47% to 3.55%,
    `intronic_jxnspan` 3.02% to 3.06%, `strand_concordance` 98.87% to 99.22%.
    `exonic_sense` 64.80% to 64.77%: in a few reads the exonic bases were
    the largest share only while the intronic bases were split over two labels.
  - chr21 of that sample: 19,847 of 505,649 reads move. 96% of them fall in
    five 2 kb windows at the rDNA arrays (8.21, 8.39 and 8.44 Mb, beside the
    5.8S genes), on lncRNA exons annotated on the other strand.
  - chr21 of a 10x 3' v4 single-nucleus library (human retina): 7,626 of
    724,507 reads move, almost all unspliced reads inside host genes such as
    PCBP3, GET1-SH3BGR and MCM3AP. `exonic_antisense` 3.32% to 2.27%.
  - The alternative was tested. If these bases were strand-flipped copies of
    the nested gene's transcripts, their ratio to that gene's sense bases
    would match the library's own antisense:sense ratio in exons with nothing
    on the other strand (1.1% in the cells, 6.7% in the nuclei). That ratio
    accounts for 0.7% of the observed bases in the cells and 23% in the
    nuclei.
  - **This is not what Cell Ranger does.** In the nuclei BAM, Cell Ranger
    9.0.1 tags 88% of the moved reads as antisense (`RE:E`, `AN` present, no
    `GX`). That is an observation on one BAM, not a statement from the Cell
    Ranger documentation. Expect `exonic_antisense` below Cell Ranger's
    antisense share, most of all in nuclei.
  - The end-anchoring fractions shift without a change in definition. They
    are estimated from 5,000 sampled `exonic_sense` reads, and the rule changes
    which reads are drawn. Kinnex example: `three_prime_anchored_frac` 95.94%
    to 95.68%, `three_prime_at_pas_site_frac` 71.72% to 69.48%,
    `five_prime_anchored_frac` 84.22% to 84.30%, `both_ends_anchored_frac`
    81.36% in both.
  - Synthetic benchmark: antisense reads are now placed only in exons with no
    gene on the read's strand. Before that change 23 of the 200 lay inside an
    intron of a gene on their own strand, where they are now intronic. Mean
    per-category accuracy is 0.989, lowest 0.925.
- **Without `--reference`, the genome-dependent checks are blank, not 0.**
  Internal priming, non-canonical junctions, RT-switch repeats and the
  intergenic hotspot call all read the genome sequence. Without a reference
  they never ran, and 0 read as "measured, none found". `n_polya_priming`,
  `n_noncanon_junction` and `n_rt_switch_repeat` are now blank in
  `read_metrics.tsv` and `per_well_metrics.tsv`. `polya_priming_frac`,
  `rt_switch_repeat_frac` and the `intergenic_hotspot` fractions are left out
  of `read_metrics.tsv` and `multiqc.json`. The per-cell columns `n_polya`,
  `n_noncanon` and `*_frac_intergenic_hotspot` are empty, `compare` writes no
  hotspot share, and the report labels the two flag bars as not measured. A
  FASTA that cannot be opened is treated the same way. Runs with a reference
  are unchanged, and `cohort` already read a blank as absent.

### Changed

- **`compare`, `discover` and `run-plate` run the pre-write checks.** Only
  `run` checked the barcode gate and the result invariants. `compare` with a
  whitelist that matched no barcode finished with empty tables. All three now
  run both checks and write `qc.json`: `compare` per label, `run-plate` per
  plate. `discover` reports a failing BAM as failed, carries on with the
  rest, and gains `--no-strict`.

### Corrected

- The category legend in the HTML report said `exonic_sense` and
  `exonic_antisense` need "≥1 aligned base" in an exon. A read takes the
  category holding most of its aligned bases, and the legend now says so.

### Docs

- The README screenshots and the white paper's example table come from a
  0.10.0 run of the same Kinnex sample. They were from 0.8.0. Against 0.8.0,
  `three_prime_anchored_frac` reads 95.68% instead of 99.62% because the
  polyA atlas is filtered at 25% support by default since 0.9.1, and the
  chimeric share reads 3.89% instead of 3.70% after the 0.9.1 minus-strand
  fix.

### Tests

- `tests/test_sense_intron_precedence.py` classifies reads on a gene nested
  in an intron of a gene on the other strand, on both strands.
- `tests/test_cli_other_commands.py` runs `compare`, `discover` and
  `run-plate` through the real command line. Before, only `run` was.
- `tests/test_reference_dependent_blanks.py` covers the blank values in every
  output, with and without a reference.

## 0.9.1 - 2026-11-12

### Fixed

- **`run` stopped on almost every barcode-aware BAM.** The 0.9.0 invariant
  check read NaN as a value outside [0, 1]. A category that no cell has reads
  in has no UMI diversity, which is NaN: `multimapper` on any `minimap2` or
  `pbmm2` BAM, `unassigned` without a whitelist. The run ended with
  "structural invariant(s) of this result set do not hold" and wrote only
  `qc.json`. NaN is now treated as an unmeasured value, like a missing one.
  The same applied to `strand_concordance` in a sample with no exonic reads.
  A new test runs `scnoisemeter run` through the real command line, which
  nothing did before.
- **`--cell-barcodes` matching nothing finished with all-zero outputs.** The
  guard compared a counter that includes filtered reads, so it never fired.
  The run now stops with the intended message.
- **`three_prime_at_pas_site_frac` could go missing without a message.**
  `discover` and parallel `run-plate` workers loaded the polyA atlas without
  its hexamer subset and cached the result, and every later `run` was served
  that cache. The subset is now always collected and old caches are ignored.
- **`run-plate` accepted settings it did not apply.** With
  `--parallel-wells`, `--priming-criterion` fell back to `a_run` and the
  workers loaded the atlas unfiltered; `--anchor-veto-internal-priming` and the
  PAS-restricted anchoring were ignored on both paths. `run_info.json` recorded
  all of them as applied.
- `n_polya_tail`, `n_rt_switch_repeat` and `three_prime_at_pas_site_frac` were
  computed but never written to `read_metrics.tsv`.
- `run_info.json` did not contain the `priming` block that 0.9.0 documented,
  and `cohort` did not compare it. Both now happen, and `run_info.json` also
  records `intergenic_reclassification_sampled`.
- `discover` declared `--tss-sites` twice, which printed a warning on every
  call.
- The report footer and the download User-Agent named a repository URL that is
  not this project's.
- The repository had no `LICENSE` file although it is declared MIT. Added.
- Tests wrote site-atlas caches into the real `~/.cache/scnoisemeter`;
  `tests/test_integration.py` failed to import once a dependency shipped a
  top-level `tests` package; the benchmark runner used whichever `python3` was
  first on `PATH`, and one of its ground-truth labels predated 0.7.

### Reported values that change

- **`--polya-min-support` defaults to 25.** Through 0.9.0 the polyA atlas was
  loaded whole, which puts 37.4% of the genome within 50 bp of a site. In the
  synthetic benchmark that setting reported 6 of 10 internal-priming loci as
  `intergenic_novel`; with 25 all 10 are `intergenic_hotspot`. Expect
  `intergenic_hotspot` to rise, `intergenic_novel` and
  `three_prime_anchored_frac` to fall. Pass `--polya-min-support 0` to
  reproduce earlier results. An atlas without a support column is unaffected.
- **Chimeric calls on the minus strand.** For a split alignment on the same
  contig and strand, the query-order test assumed read orientation while both
  CIGARs are written in reference orientation. On the minus strand a colinear
  split (a long intron the aligner broke in two) was called `chimeric` and an
  order-inverted one was not. Verified against `minimap2` output. On chr21 of
  the Kinnex example, 591 minus-strand reads lose the call and 1,076 gain it
  (of 7,744 with an `SA` tag); the plus strand is unchanged, and the chimeric
  share of that contig moves from 3.49% to 3.58%. `chimeric_read_frac` and
  `artifact_candidate_*` move accordingly.
- **TSO poly-G shortcut on reverse alignments.** A reverse alignment stores
  the read reverse-complemented, so its poly-G is a poly-C in the clip. The
  shortcut looked for G on both strands. `n_tso_invasion` changes for
  reverse-strand reads wherever the shortcut is on (the built-in 10x motif).
- **`strand_asymmetry_pvalue` is two-sided.** The dominant strand is chosen
  after counting, so the one-sided tail reported in 0.9.0 was half the correct
  value: 3 of 4 reads is p = 0.625, not 0.31. The column still gates nothing.
- **Artifact-flag rates in `multiqc.json`** keep eight decimals. Four decimals
  wrote a measured 4.5e-05 (1,593 reads) as 0.0.

### Corrected

Numbers quoted in the 0.9.0 documentation, help text and the entry below,
re-derived from the PolyASite 3.0 GENCODE 42 atlas and GRCh38:

- Share of the genome within 50 bp of an atlas site: 37.4% unfiltered, 6.3% at
  `--polya-min-support 25`, 2.4% at 50 (was 38.6%, 7.6%, 3.0%). These are the
  values the tool itself measures and logs.
- Median A-content of the 20 bp downstream of a site: 30% at annotated polyA
  sites and 30% at random genomic positions (was 25% and 25%).
- `a_run` and `perc_a` agree on 97% of random genomic windows and 95% of
  atlas sites (was "~97%").
- PolyASite 3.0 holds 18.4 M records; the `--polya-db` help said ~569 k.
- The README described the report screenshots as a six-contig subset. They
  show the whole sample (37.4 M reads), run with 0.8.0.
- White paper: the worked read is 940 bp long and spans 1,240 bp; removing its
  `N` leaves it `exonic_sense` because a read takes the category holding most
  of its aligned bases, which the category table now says instead of
  "≥1 aligned base"; `exonic_sense` in the example run is 64.76%.

## 0.9.0 - 2026-09-10

Two settings
below change reported values; both default to 0.8.1 behaviour, so installing
this release changes no number until a flag is passed. One correction is not
behind a flag and does move numbers -- see "Reported values that change".

### Added -- new intergenic columns, promotion unchanged

- `n_molecules` per intergenic window: distinct `(cell barcode, UMI)` pairs.
  `n_reads` counts PCR copies, so a single over-amplified molecule can look
  like broad support. Counted exactly, with no mismatch collapsing -- whether
  a 1-mismatch neighbour is a sequencing error or a distinct molecule depends
  on UMI length and the library error rate, which are properties of the
  chemistry rather than of this code, so the exact count is an upper bound and
  error correction could only lower it. `-1` when no UMIs were tracked, which
  is not the same claim as zero molecules.
- `strand_asymmetry_pvalue` per intergenic window: the binomial tail
  `P(X >= dominant | n, 0.5)`. `strand_fraction` alone is depth-blind -- 3 of 4
  reads and 75 of 100 are both 0.75, and the existing consistency threshold
  accepts them equally, though the first is what a coin produces one time in
  three. `NaN` for unstranded libraries, where reads divide near 50/50 by
  design and the test would measure the protocol rather than the locus.

Neither column gates promotion in this release. Both change the same
quantities as each other and as the open question about the significance
procedure, so they ship as evidence first: the choice between the global
Poisson model and the alternatives is better made from these columns measured
on real samples than from argument.

### Not shipped, and why

- A wrong-strand **decoy null** for intergenic enrichment was implemented and
  rejected on measurement. Within any window the minority-strand count cannot
  exceed the dominant one, so a decoy distribution built from minority counts
  sits below the target distribution even under pure noise; on simulated
  windows that were entirely background the estimator returned an "FDR" of
  0.51. A biased number that looks calibrated is worse than no number.
  `strand_asymmetry_pvalue` answers the part of that question that has an
  exact null. A regression test records the property that makes the decoy
  unsound, so it is not reintroduced.

### Added — new evidence, off by default where it changes a number

Transferred from `irinakhven/flightcollapse` after a side-by-side screening of
both tools' 3'-end handling. Every setting that moves a previously reported
value defaults to 0.8.1 behaviour, so installing this changes nothing until a
flag is passed. All of them are recorded under a `priming` key in
`run_info.json` so `cohort` can refuse to pool runs that disagree.

- `--polya-min-support` filters the polyA atlas on its own per-site support
  column. Measured against PolyASite 3.0: 18,432,135 records put **38.6% of
  the primary genome** within the 50 bp proximity window, which makes
  "near an annotated polyA site" close to a constant. It vetoes
  `intergenic_hotspot` across a third of the genome and satisfies one of the
  two `intergenic_novel` evidence routes for free. 25 gives 7.6%, 50 gives
  3.0%. Every run now measures and reports the density of the atlas it loaded.
- `polya_tail_frac` — an untemplated A-run in the read's own 3' **soft** clip.
  Per-molecule evidence, where the existing internal-priming flag is a
  property of the locus: median downstream A-content is 25% both at annotated
  polyA sites and at random genomic positions. A read carrying both flags is a
  real cleavage site in A-rich context.
- `three_prime_at_pas_site_frac` — anchoring restricted to atlas records
  carrying a polyA signal hexamer, read from column 11 of a PolyASite BED.
- `rt_switch_repeat_frac` — direct repeat shared by an intron's two ends, the
  reverse-transcriptase template-switching signature. Independent of splice
  canonicality: an RT artifact can sit on a GT-AG boundary.
- `local_read_share` on every intergenic window — its share of intergenic read
  mass within 10 kb, separating an isolated locus from one window of a
  diffusely covered neighbourhood.
- `--priming-criterion {a_run,perc_a,either}`. `perc_a` is the SQANTI3/pigeon
  `perc_A_downstream_TTS` convention (>=60% A over 20 bp). The two criteria
  agree on ~97% of windows, so this is for comparability with isoform-QC
  numbers and is explicitly not a correction.
- `--anchor-veto-internal-priming` requires the absence of an internal-priming
  signature for a read to count towards 3'-end anchoring, which lowers
  `three_prime_anchored_frac`.

### Reported values that change

- **The Bonferroni denominator for the intergenic enrichment screen counted
  windows that were never tested.** `n_test_windows` was every 500 bp window of
  every non-mitochondrial contig (~6.18 M on GRCh38), but the screen only ever
  tests the intergenic complement — roughly 2.2–2.8 M windows depending on the
  annotation release. That is a 2.2–2.9x overcorrection, and it suppressed real
  promotions. The denominator is now derived from the same intergenic base
  total already computed for the background rate.

  This raises `intergenic_hotspot`, `intergenic_novel`, `intergenic_repeat` and
  `intergenic_enriched` counts, lowers `intergenic_sparse`, and therefore moves
  `broad_noncanonical_*` and `artifact_candidate_*`. It is a correction rather
  than a policy change — the previous value corrected for tests that were not
  performed — so it is not behind a flag. Result sets from earlier versions are
  not comparable in these categories, which `cohort` already flags by version.

### Added — runtime invariant checks

- Every run now checks the structural properties of its own result set and
  writes `<sample>.qc.json`: each composition sums to one, every fraction lies
  in [0, 1], `artifact_candidate_*` cannot exceed `broad_noncanonical_*`,
  `both_ends_anchored_frac` cannot exceed either single-end fraction, no
  artifact-flag count exceeds `n_reads_classified`, UMI diversity ratios stay
  in [0, 1], and `n_cells` matches the per-cell table. Observed values are
  recorded, not just verdicts. A violation stops the run; `--no-strict` writes
  the outputs and records it. Reservoir-estimated reclassification downgrades
  the conservation checks to warnings, because scaled totals are not expected
  to conserve exactly.

### Changed — runs can now stop instead of reporting a configuration error

- A barcode gate that leaves more than half of classified reads unassigned now
  **stops the run** and prints the observed counts, cell count and header-scan
  tag fraction. Previously the run completed and the failure arrived as a
  result: a sample with a handful of cells and an unremarkable composition.
  `--no-strict` downgrades this to a warning. Barcode-free BAMs are exempt,
  where 100% unassigned is the design.
- A site atlas whose coordinates fall beyond the end of their contigs is
  discarded above 20% out-of-range and warned about above 1%. Contig-name
  agreement is not assembly agreement: an hg19 atlas against an hg38 BAM
  shares every contig name, so the existing naming guard passes while every
  coordinate is shifted and every proximity test silently fails.

### Corrected

- The v0.8.1 commit `c6f50a4` and its source comment stated that PolyASite 3.0
  ships Ensembl-named contigs and that therefore "every lookup missed" for a
  UCSC-named BAM, making the endpoint-anchoring metrics and
  `intergenic_hotspot` wrong for the tool's default configuration. **That was
  incorrect.** `annotation_fetcher` requests PolyASite 3.0 in its GENCODE
  flavour (`atlas.clusters.3.0.GRCh38.GENCODE_NN.bed.gz`), whose contigs are
  `chr`-prefixed, as is the FANTOM5 CAGE atlas. The default auto-download path
  therefore matched a UCSC-named BAM directly and reported correct anchoring
  fractions; the committed report screenshots, from a UCSC-named BAM with both
  atlases auto-downloaded, show 99.62% 3'-end and 84.02% 5'-end anchoring and
  corroborate this.

  The claim was traced to a misreading of a docstring example in
  `annotation_fetcher.extract_polyasite_version_from_filename`, where
  `atlas.clusters.2.0.GRCh38.96.bed.gz -> None (Ensembl, not GENCODE)`
  documents that the *older 2.0 file* yields no GENCODE version number. It does
  not describe what the tool downloads.

  What was genuinely broken, and what the 0.8.1 change actually fixes, is
  narrower:

  - a **user-supplied Ensembl-named BED** (`--polya-sites` / `--tss-sites`) against
    a UCSC-named BAM. The old helper only ever stripped a `chr` prefix, so
    nothing rewrote in that direction and every lookup missed while the dict
    stayed non-empty — the silent-zero failure, but confined to users supplying
    their own atlas;
  - the **mitochondrion under an Ensembl-named BAM**, where stripping turned the
    atlas's `chrM` into `M` while the BAM says `MT`, silently dropping
    mitochondrial polyA/TSS proximity. Fixed in the follow-up commit.

  No reported value changes for the default auto-download path as a result of
  the 0.8.1 atlas work. `_check_site_contig_overlap` remains worthwhile as a
  guard: it turns a non-matching atlas into an absent metric plus a loud error
  rather than a measured zero.

## 0.8.1

### Reported values that change

- `unmapped_read_frac`, `low_mapq_read_frac`, `per_cell_noise_median` and
  `per_cell_noise_iqr` are now **absent** rather than `0.0` when their
  denominator does not exist — no BAM-index counters, no classified
  alignments, or a barcode-free BAM with no cells to summarise. They are
  written as blank in `<sample>.read_metrics.tsv` and omitted from
  `<sample>.multiqc.json`; `cohort` already reads a blank as a gap. A
  genuine measured zero is still reported as `0.0`.

  This is the same principle already applied to endpoint anchoring and `NM`
  summaries: reporting `0.0` for a metric that was never measurable reads as
  "measured, and there were none". Cohort figures built from 0.8.0 output will
  show these as zeros for barcode-free samples where 0.8.1 shows a gap.

No other reported value changes in this release.

### Fixed

- **Annotation index build was ~23x slower than necessary.**
  `_extract_splice_junctions` grouped by `["Chromosome", "Strand",
  "transcript_id"]` with `observed=False`. `pr.read_gtf` returns Chromosome and
  Strand as Categoricals, so that iterated the full category cartesian product:
  2,634,150 groups instead of 35,122 on chr1 alone. A full GENCODE v47 build
  went from 3551 s to 155 s, with identical output (526,926 junctions,
  1,358,754 splice sites, and unchanged interval counts and base extents).
  `_extract_splice_sites` was also converted from `iterrows` (~102k rows/s) to
  grouped set construction.

- **Repeat-overlap scoring re-normalised the whole contig interval list per
  read.** `_repeat_overlap_fraction` called `sorted()` inside the per-record
  loop on a list the caller had already merged and sorted, then scanned from
  index 0, so a read late on a chromosome walked every preceding interval. At
  hg38 chr1 RepeatMasker scale (470k intervals) a single 5-read locus took
  200 ms, which is hours across the 20k-130k windows a real sample produces.
  The union is now merged once per run by `merge_repeat_intervals()` and each
  locus binary-searches it. Verified identical on randomised disjoint,
  overlapping and unsorted inputs.

- **`requires-python` claimed 3.9, which cannot import the package.**
  `classifier.ReadResult` uses `@dataclass(slots=True)` (3.10+). Minimum is now
  3.10 and CI tests 3.10-3.13 instead of 3.9 and 3.12.

- **CI ran an unpinned `ruff`,** so an upstream default-rule change turned the
  lint job red on untouched commits. `ruff` is pinned in the `dev` extra and
  `[tool.ruff.lint]` now selects an explicit rule set (E4/E7/E9/F plus import
  ordering). Cosmetic modernisation rules are deliberately not enabled.

### Changed

- The annotation index is passed to the worker pool once through a `Pool`
  initializer instead of travelling inside every per-contig task dict. It is
  ~75 MB pickled on GENCODE v47 without a repeats BED, so a 25-contig run was
  serialising and re-parsing roughly 1.9 GB. The `pipeline` module docstring
  claimed the index was shared read-only after fork; it was not.
- Removed a `[tool.setuptools.package-data]` entry for a `scnoisemeter.data`
  package that does not exist in the tree.

### Documentation

- README and `methods_annotated.md` now state that `minimap2` and `pbmm2` do
  not emit `NH`, so the `multimapper` category is empty by construction on most
  long-read BAMs and those alignments are counted under their genomic category
  instead. `multimapper_read_frac` is therefore not comparable between a
  long-read and a STAR-derived sample. This is a **documentation-only** change;
  detection is unchanged in 0.8.1.
- README now states that the intergenic Poisson test itself runs on the
  reservoir sample, not only the totals derived from it, so promotion to
  `intergenic_hotspot` / `intergenic_novel` is depth-dependent; and that the
  Bonferroni denominator counts every 500 bp window of every non-mitochondrial
  contig, which is larger than the number of windows actually tested.
- README documents that duplicate- and QC-fail-flagged records are still
  classified, so composition from a `MarkDuplicates` BAM is duplicate-weighted.
- The `annotation` module docstring no longer claims a sub-60-second build.
