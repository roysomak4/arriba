# Interactive fusion viewer (prototype)

A possible replacement for `draw_fusions.R`. The output is a single standalone
HTML file per run that you can open in any browser.

- `build_viewer.py` is the computation layer. It reads the same inputs as
  `draw_fusions.R`, chooses transcripts, computes the retained protein domains
  in cDNA coordinates, bins the coverage, and embeds the results as JSON.
- `viewer_template.html` is the viewer. It does all layout and drawing in the
  browser from that JSON.
- `BCR_ABL1_demo.html` is the output for `test/fusions.tsv`.

## Build the demo

The references are the hg19 files used by the test case: GENCODE 19, plus
`database/` from the Arriba 2.5.1 release tarball.

```bash
python3 prototype/fusion_viewer/build_viewer.py \
    --fusions=test/fusions.tsv \
    --annotation=gencode.v19.annotation.gtf.gz \
    --proteinDomains=database/protein_domains_hg19_hs37d5_GRCh37_v2.5.1.gff3 \
    --cytobands=database/cytobands_hg19_hs37d5_GRCh37_v2.5.1.tsv \
    --simulateCoverage --sampleName="Arriba test sample" \
    --output=prototype/fusion_viewer/BCR_ABL1_demo.html
```

The builder needs only the Python standard library. `--alignments=sample.bam`
also needs `pysam`.

## Viewer features

- A fusion index with gene search and a confidence filter.
- A transcript structure panel. Each gene can be zoomed and panned on its own
  (drag; Ctrl/⌘ + scroll; double-click to reset). Exon numbers appear only where
  they fit. You can switch between squished introns and genomic scale. A
  per-gene transcript picker marks the transcript Arriba reported and the ones
  with an exon boundary at the breakpoint.
- Tooltips on exons, coverage, cytobands, protein domains and circos links.
- Retained protein domains are nested the same way `draw_fusions.R` does it.
  Labels are in a list linked to the plot by hover instead of being drawn over
  it.
- Circos plot, supporting-read metrics, the annotated fusion transcript and
  peptide, copy buttons, and SVG export of the structure panel.
- Light and dark themes.

## Prototype limitations

- **The demo coverage is simulated.** `test/` has no BAM. The page shows a
  banner when coverage is simulated.
- `--alignments` support (pysam, counting M/D/=/X like
  `GenomicAlignments::coverage()`) is written but **not yet tested** on a real
  BAM.
- Only Arriba `fusions.tsv` input is supported (no STAR-Fusion yet).
- Transcript selection is a simplified `findExons()`: the reported transcript
  first, then a splice-site match, then APPRIS/CCDS, then the longest CDS.
  There is no coverage-based choice and no `canonical` mode.
- `--showIntergenicVicinity`, `--fixedScale`, `--coverageRange` and the colour
  and font options are not implemented.
- The Google Fonts link falls back to system fonts when offline. To be fully
  self-contained, inline the fonts.

## Note on the test data

The retained-domain percentages come from the `--proteinDomains` file. With the
2.5.1 hg19 file, BCR's C2 domain is 21% retained at this breakpoint (46 of 213
domain bases lie 5′ of 22:23,632,600). `annotate_protein_domains.cpp` produces
the same number. The `retained_protein_domains` column in `test/fusions.tsv`
says 100%, so that file was generated with a different domain annotation.
