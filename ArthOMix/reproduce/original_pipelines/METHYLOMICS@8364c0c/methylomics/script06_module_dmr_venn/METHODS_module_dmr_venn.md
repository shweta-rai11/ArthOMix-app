# 2.DD Module-DMR Convergence Check (Venn Overlap)

## 2.DD.1 Rationale

Section 2.CC.4 tested whether each stratum's genome-wide-significant WGCNA modules were statistically enriched for the DMP/DMR biomarker panel, via Fisher's exact test against the 20,000-probe network background. This section asks a related but narrower, descriptive question for each stratum's single most significant module only: how many of that module's constituent CpGs physically fall inside a genome-wide-significant DMR (Section 2.BB), and how many do not. It is a convergence check between two independently derived lines of evidence (network-based module membership versus region-level differential methylation), displayed as a two-set Venn diagram and reported as plain overlap counts.

This section is **not** a feature-selection procedure: no ranking rule, ratio, or inclusion/exclusion threshold is applied here to produce a final candidate-CpG list for downstream modelling. It identifies which CpGs carry convergent evidence and reports how many there are; deciding whether, and how, to use that overlap (e.g. as a candidate panel, as one input among several, or not at all) is a separate decision for whatever downstream analysis follows.

The general strategy of deriving co-methylation modules and differential-methylation results independently and then cross-referencing them for convergent candidates follows the same logic already documented and cited in Section 2.CC.4 (Wang et al., 2021).

## 2.DD.2 Methods

For each stratum independently, the most significant module was identified first: the post-hoc-consolidated module set (Section 2.CC.6/2.CC.7) was filtered to real (non-grey) modules and sorted by module-trait FDR ascending, and the top-ranked module was carried forward (female: black, FDR = 6.5x10^-11; male: cyan, FDR = 0.029). Significant DMRs were then defined as those from Section 2.BB reaching genome-wide FDR < 0.05.

A DMR is a genomic region rather than a CpG identifier, so module CpGs could not be intersected against it by identifier as in a DMP comparison. Instead, each CpG's chromosome and base-pair position was tested for falling inside any significant DMR's interval on the same chromosome, using a standard genomic-interval overlap test. Probes lacking a resolved chromosome or position were excluded from this step (array-wide: 485,512 of 486,428 total manifest probes retained).

A valid two-set Venn diagram requires two comparable CpG sets. The module side is drawn only from the 20,000-probe WGCNA network (Section 2.CC.2); the DMR side was therefore computed array-wide, across every one of the 485,512 position-resolved probes rather than only the 20,000 in the network, so that the DMR circle had its own independent, correctly sized background rather than being artificially restricted to the network's 20,000 probes. Consequently the two circles are not nested subsets of one shared universe: a CpG in "DMR-only" may be outside the WGCNA network entirely, or inside the network but in a different, non-top module -- a difference in background, not disagreement between the methods.

Venn diagrams were rendered schematically rather than area-proportionally, with external leader-line callouts disabled. An initial proportional rendering of the male comparison produced an overlap slice (557 CpGs, 5.7% of the smaller circle) too thin to hold its own count, causing a callout number to float outside the circles -- not acceptable for a thesis figure. The schematic setting was applied to both sexes for a consistent, correctly labelled appearance; the true counts are given as plain numbers regardless of circle size, so this does not misrepresent the result.

---

## 2.DD.3 Results

**Table 2.DD.1.** Most significant module vs. significant DMR CpGs, by sex.

| Stratum | Module | Module FDR | Module CpGs | Significant DMRs | DMR CpGs (array-wide) | Overlap | Overlap (% of module) |
|---|---|---|---|---|---|---|---|
| Female | `black` | 6.5x10^-11 | 8,447 | 3,792 / 4,657 tested | 25,285 | 1,490 | 17.6% |
| Male | `cyan` | 0.029 | 9,776 | 2,182 / 3,414 tested | 13,481 | 557 | 5.7% |

Female shows substantially stronger convergence between the two methods than male, both in absolute overlap (1,490 vs 557 CpGs) and as a fraction of the module (17.6% vs 5.7%) -- consistent with the female stratum's stronger signal throughout this chapter (more significant DMPs, more significant DMRs, a lower-FDR top module). For the female overlap, the strongest joint hits by DMR significance include the MHC class I antigen-processing genes `TAPSAR1`/`PSMB9`/`PSMB8`/`TAP1` (DMR FDR = 7.2x10^-4) and `CALCB`/`CALCA` (DMR FDR = 6.1x10^-4) -- both biologically plausible in an autoimmune/RA context. The male overlap's strongest hits (`C7orf50`, DMR FDR = 0.011; `C15orf26`, DMR FDR = 0.017) do not have as immediately clear an RA connection.

<!-- Provenance note, not thesis text: figures/tables correspond to script06_module_dmr_venn/figures/venn_{female_black,male_cyan}_module_vs_dmr.png and script06_module_dmr_venn/tables/{black,cyan}_module_x_dmr_common_probes_{female,male}.csv, produced by 06_venn_module_vs_dmr_female.R and 06b_venn_module_vs_dmr_male.R respectively. An earlier iteration of this stage additionally cross-referenced DMP (not DMR) results at the single-CpG level (female: 18 significant DMPs, only 2 of which fell inside the 20,000-probe WGCNA network at all, both within the `black` module) -- that comparison was superseded by the DMR-based one above (far larger, more informative overlap) and its intermediate scripts/tables were removed; the DMP-vs-module finding is not reproduced in this document but is noted here for provenance. Table number 2.DD.1 is a placeholder pending final chapter numbering. -->

---

## References

Wang, W., Li, W., Wu, Y., Tian, X., Duan, H., Li, S., Tan, Q., & Zhang, D. (2021). Genome-wide DNA methylation and gene expression analyses in monozygotic twins identify potential biomarkers of depression. *Translational Psychiatry*, 11, 416.

---
