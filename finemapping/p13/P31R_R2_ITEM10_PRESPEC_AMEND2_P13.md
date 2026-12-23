# Item 10, Amendment 2 (p13 step 1): the second-signal comparison in outcome data not used for selection (N1), the selection simulation, and the PAM instrument position (N2)

Written 22 December 2026, before any estimate it governs was computed or read. Governing work order: `reposition_2026-11-22/cowriter/in/S2_DRAFTS_2026-12-22_P13_STEP1_WORKORDER.md` (md5 7c3c5823ee2899a31a0bc07bb3f89d24), sections 2 and 3. Parent plan: `P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md` (md5 d363f7a16738d248b13ba983a3f77623) and Amendment 1 (`P31R_R2_ITEM10_PRESPEC_AMEND1.md`, md5 8ae0b21edfc541faa61ea8f97e2db6a8). The USER lifted the evidence freeze for these analyses only (work order, top).

## 0. What had been seen when this was written

- The external estimates at the lead instruments (Table S14).
- The signal-level external results for TGFB1-CAD and ARG1-T2D.
- Every discovery-data value in Table S18 (`V3/R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS_TableS18.tsv`, md5 b84a5305).
- Regional external colocalization for PAM-T2D (DIAMANTE) and PCSK9-CAD (CARDIoGRAMplusC4D) (`S1R1_R2_03_extcoloc`). This is a regional colocalization, not a signal-level estimate.
- The 1000 Genomes r2 of the PAM-T2D European signal A lead with p.Asp563Gly (0.946, 503 panel), as printed in the supplement.
- Not yet computed: any signal-level external estimate for any other pair; any r2 involving rs6867062.

## 1. N1: pairs, data, fit

- **Pairs.** Every compared (analysis-set) pair of Table S18 whose outcome is T2D or CAD. There are 12: PAM, MINDY1, MSRA and LY96 with T2D, and SLC16A1 with CAD, are "differ" (5); PCSK9-CAD, FN1-CAD, RTBDN, PRSS27, GRP, IL17RB and NUMB with T2D are "inconclusive" (7). All are run and all are reported. The five pairs examined earlier stay outside the counts.
- **Outcome data.** T2D: DIAMANTE 2018 European, without UK Biobank (Mahajan 2018), RESOURCES id `OUT_DIAMANTE2018_noUKB_EUR_chrpos`, md5 9dda9efd. CAD: CARDIoGRAMplusC4D 1000 Genomes (Nikpay 2015), IEU `ieu-a-7`, md5 f5544eda. Both are GRCh37. N for s: the N_eff already in RESOURCES (193,440; 162,973). Both may share participants with FinnGen; CARDIoGRAMplusC4D is of mixed ancestry. Both caveats are printed beside every row.
- **Fit.** These are reused unchanged from the discovery run (`work/<pair>/`):
  - the SNP rows;
  - the 503 and 489 dosages;
  - the signal table;
  - section 4 (protein data only).

  The script is a copy of `i10_02_analyse.R` with only the work directory changed and the outcome N taken from this section. The analysis therefore retains the same signals, A and B, and the same joint fit. Only `bY`, `sY` and the outcome N change.
- **Join (a departure, stated).** The discovery join was by rsID. DIAMANTE carries no rsID, so its join is by GRCh37 chromosome, position and allele pair. ieu-a-7 is joined by rsID, with the GRCh37 position checked. Alignment follows the discovery rules: the effect allele is aligned to `a1`; the strand complement is allowed for non-palindromic SNVs; palindromic index variants match by direct allele only. A row is dropped as not joined if it fails any of these:
  - the allele pair matches;
  - Beta and SE are numeric, with SE > 0;
  - exactly one external row per variant.
- **Set rows absent externally** leave the s and colocalization set (`in_set` set to 0). They are counted and printed.
- **Precision (stated).** DIAMANTE publishes Beta to 2 significant figures. The primary analysis uses the published Beta and SE. As a sensitivity analysis it also uses z recovered from the published p value, with Beta's sign and SE = |Beta| / |z|. This is applied only where both are finite and p > 0; elsewhere the published values stay. Both are reported, and the primary decides.

## 2. N1: usable pair and classes

- **Usable.** A pair is usable when both of these hold:
  - every retained signal's variant (index or proxy) joins externally;
  - the external outcome data meet the reference-fit rule, s_proxy = max(s_outcome_503, s_outcome_489) < 0.10.

  Otherwise it is "not testable externally", with the reason.
- **Estimates.** These are taken on the 503 panel, covariance-aware, second-order SE (the discovery primary): the external kA, kB and d = kA - kB, each with a 95% CI, and p for d and for kB.
- **Classes, per pair.**
  - *difference replicated*: external d has the discovery sign of d with two-sided p < 0.05.
  - *second signal reproduced*: external kB has kA's discovery sign with two-sided p < 0.05.
  - *neither*: otherwise.

  A pair is in both of the first two classes only when the data put it there.
- **Also reported:**
  - Benjamini-Hochberg q of the external d across the usable pairs;
  - the 489-panel result;
  - the LD-robustness of the external class under the existing rule: the same class on the 489 panel and in at least 90% of 5,000 bootstrap draws of the 503 panel, with the discovery bootstrap code and seeds.
- **Reading, fixed in advance (from the work order, unchanged).**
  - If more than half of the testable "differ" pairs are *difference replicated*, the text may say the dependence on the signal held in outcome data not used for selection.
  - If half or fewer are, the text says the differences were not reproduced in independent outcome data, and the headline softens.
  - PCSK9-CAD is read on its own: *second signal reproduced* or not.
- **Added descriptive row (Code's proposal; it does not change the reading).** This is the expected number of "difference replicated" pairs among the testable "differ" pairs. It is the sum over pairs of the probability that an external d with the external SE, centered on the discovery d, has the discovery sign with p < 0.05. Because the discovery d is inflated by selection, this expectation is an upper bound. It is reported beside the observed count, so that "not reproduced" can be told apart from "could not have been reproduced".

## 3. Selection simulation (companion; all 33 compared pairs)

- **Null.** At each pair one common protein-scaled effect, theta, at both signals. Draws of (kA, kB) are bivariate normal around (theta, theta). They use the pair's discovery seA and seB, and cov(kA, kB) = (seA^2 + seB^2 - se_d^2) / 2, from Table S18 (503 panel, aware, second order).
- **theta.** Two settings:
  - (i) the null maximum-likelihood common value, the generalized-least-squares average of the observed kA and kB under that covariance;
  - (ii) as the work order asks, the observed kA replaced by its 95% bound nearer zero (kA - sign(kA) * 1.96 seA), with theta then set as in (i) from that value and kB.
- **Selection (stand-in, stated).** The map selected each pair on its single-instrument association in the screen and then on colocalization. Neither is reproducible from summary data inside a simulation. The stand-in conditions each draw on |kA / seA| >= 3.452, the |z| of the largest screen p among the 81 map pairs other than DPEP1-AF (5.56e-4, ABO-Stroke; DPEP1-AF entered at p 0.0136 and is the map's only pair outside the FDR). A sensitivity analysis uses the study-wide threshold, |z| >= 4.657 (p 3.21e-6). Draws failing the condition are redrawn (rejection sampling).
- **Count.** In each replicate, d / se_d is computed at every pair, Benjamini-Hochberg q is taken across the 33, and the replicate's count is the number of pairs with q < 0.05 (the existing "differ" rule; the power clause does not enter "differ"). There are 10,000 replicates, seed 20261222. The output is the mean count and its 2.5-97.5% range against the observed 11, for each theta setting and each threshold.
- **Limits, stated in advance.** The stand-in selects on the joint kA, not on the single-instrument screen statistic, and ignores colocalization. Between pairs the draws are independent, although pairs that share a protein, such as PCSK9-CAD and PCSK9-AF, are not.

## 4. N2: where the East Asian PAM instrument sits

- **Variants.** rs6867062, the East Asian PAM-T2D instrument, is compared with:
  - p.Asp563Gly;
  - p.Ser539Trp;
  - European signal A's lead rs149802978;
  - European signal B's lead rs11742506.

  The two coding rsIDs are taken from SM12 and reference 39 as printed in the p12e supplement, not from memory.
- **Panels.** 1000 Genomes phase 3:
  - East Asian: `CKM papers/lhcmr_eas_refs/1000G_Phase3_EAS_plinkfiles/1000G.EAS.QC.5.*`; if a variant is absent there, the full phase 3 EAS samples if held locally, otherwise "absent from the panel";
  - European: the 503-person panel of the discovery run.

  Report r2, the sign of r (allele-coded) and each allele's frequency in both panels.
- **Classes, fixed in advance (work order).**
  - r2 < 0.1 with both coding alleles in the East Asian panel: *independent of the coding alleles*;
  - r2 >= 0.8 with either: *tags a coding allele*;
  - otherwise: *partial*.

  If a coding allele is monomorphic in the East Asian panel, its r2 is undefined, and the class is read from the other allele with the monomorphism stated.
- **Outcome without CKB.** Report the PAM-T2D estimate at rs6867062 from the Biobank Japan value already in Table S11. A larger CKB-free East Asian T2D set is added only if one is already held.

## 5. Not covered

N4 (kidney markers) and the section 5 numbers are post hoc or regenerations. Their methods are stated where they are reported.
