# Item 10, Amendment 3 (p13, work order N3): external outcome checks for AF, HF, stroke, eGFR and CKD, and the second-signal comparison in those data

Written 22 December 2026, before any row of the five resources below was read at any map variant (only file headers were read, to name the columns). Governing work order: `reposition_2026-11-22/cowriter/in/S2_DRAFTS_2026-12-22_P13_N3_WORKORDER.md` (md5 7b9cfd9614ccd30042ed0389f6cf517e). The USER lifted the evidence freeze for the analyses that work order names and nothing else. Parent rules: SM7 and `R2_rewrite/posthoc/P31R_POSTHOC_SPEC.md` (with its erratum) for part 2; `P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md` (md5 d363f7a1), Amendment 1 (8ae0b21e) and Amendment 2 (`P31R_R2_ITEM10_PRESPEC_AMEND2_P13.md`, md5 332fe0993f735fda8e7255758b60989c) for part 3, unchanged.

## 0. What had been seen when this was written

- Every discovery estimate (screen, colocalization, tiers; Table S18 for the second signals).
- The T2D and CAD external results: the single-instrument checks of all 28 pairs (Table S14) and the signal-level N1 results (`N1_RESULTS.tsv`), with the selection simulation.
- The cystatin-C results for the kidney pairs (Table S9) and the post hoc creatinine-against-cystatin-C contrast (N4).
- The East Asian results (Tables S10, S11), the second-platform results and the coverage matrix of the release (`FigureS8__coverage_81.csv`).
- Published FinnGen estimates for some map proteins with FinnGen stroke endpoints, read in other papers' supplements during the earlier-report tally (`item2_tally_2026-11-26/scan/HITS.tsv`; for example PCSK9 and INHBC with I9_STR). These are other authors' estimates from other FinnGen releases, not this project's extraction.
- Not seen: any row of the five resources below at any map variant, and any signal-level estimate for any pair in them.

## 1. Resources (one per outcome; chosen under the work order's four priorities, in order)

| Outcome | Resource | Ancestry | Cases / controls or N | Contains the discovery resource? | Shares participants with the discovery resource | UK Biobank |
|---|---|---|---|---|---|---|
| AF | Nielsen et al. 2018, Nat Genet (PMID 30061737), full meta-analysis: deCODE, HUNT, MGI, DiscovEHR, UK Biobank, AFGen | European | 60,620 / 970,216 | No (discovery: FinnGen R10) | Not settled. The main texts name no Finnish cohort; AFGen's per-study table (Roselli 2018, Supplementary Table 17) was not read. FinnGen includes legacy Finnish cohorts (FINRISK, Health 2000-2011, Botnia, Corogene and others), so any of these inside AFGen would be shared. | Yes: UK Biobank is one of the six studies, and shares participants with the protein data (tolerated, priority 3). |
| HF | HERMES 2020 without UK Biobank (Shah et al. 2020, Nat Commun, PMID 31919418), the consortium's own no-UKB file | European | 40,805 / 542,362, derived: the full 47,309 / 930,014 minus the paper's UK Biobank counts 6,504 / 387,652 (the file states no N) | No (discovery: FinnGen R10) | Not settled. The 26 studies are described in the paper's Supplementary Notes 2-3, not read. | No |
| Stroke | FinnGen R12, endpoint I9_STR "Stroke, excluding SAH" | Finnish | 34,110 / 450,023 (R12 manifest) | No (discovery: MEGASTROKE 2018, which predates FinnGen) | Not settled. MEGASTROKE's 29 studies are listed in its Supplementary Tables 1-2, not read; a Finnish cohort there that FinnGen also holds would be shared. | No |
| CKD | FinnGen R12, endpoint N14_CHRONKIDNEYDIS "Chronic kidney disease" (registry diagnosis; the discovery CKD is eGFR below 60) | Finnish | 12,787 / 480,448 (R12 manifest) | No (discovery: CKDGen 2019 European, without UK Biobank) | Not settled, as for stroke (CKDGen cohort list not read). | No |
| eGFR | Pan-UK Biobank, phenotype eGFR (serum creatinine, CKD-EPI), inverse-rank-normalized, European column | European (UK Biobank) | 401,867 (Pan-UKBB manifest) | No | None: CKDGen 2019 European was used without UK Biobank (Table S1). | Yes: the whole resource is UK Biobank, the protein data's cohort (tolerated, priority 3). |

Choices made, with reasons:
- **AF: the full Nielsen file, not the "UKB left-out" file on the same page.** The left-out file has no documented sample size, genome build or allele frequencies, so palindromic instruments could not be checked against frequency; the full file documents all three (GRCh37 in its column name). The cost is UK Biobank overlap with the protein data, which the work order tolerates and which is stated.
- **eGFR: Pan-UKBB, not Stanzick 2021 or the Regensburg file.** Those combine CKDGen with UK Biobank and so contain the discovery data (priority 1). Pan-UKBB's eGFR is creatinine-based, like the discovery, but inverse-rank-normalized, not ln(eGFR): it is compared by sign only, and no slope is fitted (work order).
- **FinnGen R12, not R10, for stroke and CKD.** R12 is the current public release; the discovery for these outcomes is not FinnGen, so the release does not touch priority 1.
- **Finnish cohorts.** Whether AFGen, HERMES, MEGASTROKE or CKDGen hold Finnish studies that FinnGen also holds could not be settled from the main papers. It is stated as unknown; any shared participants correlate the two estimates, which makes the test of a difference conservative and agreement less informative (as in SM7).

Machine-readable block, read by the scripts (paths and md5 recorded at freezing; a changed md5 stops the run):

<!-- RESOURCE-TSV -->
```
outcome	label	path	md5	build	join	sep	cols	sign	ptrans	lowconf	n_for_s
AF	Nielsen 2018 AF full	<external>/data/p13_n3/nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics.tbl.gz	48f00733f264133438a8147deea0ddf4	GRCh37	position	tab	rsid=rs_dbSNP147,chr=CHR,pos=POS_GRCh37,ea=A2,oa=A1,eaf=Freq_A2,beta=Effect_A2,se=StdErr,p=Pvalue	1	none	none	228221
HF	HERMES 2020 without UK Biobank	<external>/data/EUR_new_outcome/HERMES_noUKB/HFmeta2020_without_UKB_nstudies50per_with_rsid_toshare.tsv.gz	ad921998ece5f731fe5b7308d8124d24	GRCh37	position	tab	rsid=final_rsid,chr=CHR,pos=BP,ea=Allele1,oa=Allele2,eaf=Freq1,beta=Effect,se=StdErr,p=P.value	1	none	none	151799
Stroke	FinnGen R12 I9_STR	<external>/data/p13_n3/finngen_R12_I9_STR.gz	a75d8b1e93567fa02b9e8d0ced744a67	GRCh38	position	tab	rsid=rsids,chr=chrom,pos=pos,ea=alt,oa=ref,eaf=af_alt,beta=beta,se=sebeta,p=pval	1	none	none	126827
CKD	FinnGen R12 N14_CHRONKIDNEYDIS	<external>/data/p13_n3/finngen_R12_N14_CHRONKIDNEYDIS.gz	976bb66afaab4d732c2bd8e0eb1f6664	GRCh38	position	tab	rsid=rsids,chr=chrom,pos=pos,ea=alt,oa=ref,eaf=af_alt,beta=beta,se=sebeta,p=pval	1	none	none	49822
eGFR	Pan-UKBB eGFR irnt EUR	<external>/data/p13_n3/continuous-eGFR-both_sexes-irnt.tsv.bgz	e263dec9e4afb93316e6613e8896d3f6	GRCh37	position	tab	chr=chr,pos=pos,ea=alt,oa=ref,eaf=af_EUR,beta=beta_EUR,se=se_EUR,p=neglog10_pval_EUR,lowconf=low_confidence_EUR	1	neglog10	lowconf	401867
```
<!-- RESOURCE-TSV -->

N for the reference-fit statistic s (part 3) is the effective N of a binary outcome, 4 / (1/cases + 1/controls), as N1 used for DIAMANTE and CARDIoGRAMplusC4D, and the European N for eGFR. Column meanings: effect allele `ea`; Pan-UKBB's effect allele is `alt` and its p is read as 10^(−neglog10_pval_EUR); a Pan-UKBB row with `low_confidence_EUR` true is treated as absent.

## 2. Part 2: the external outcome check (all 52 colocalization-supported AF, HF, stroke, eGFR and CKD pairs)

- **Pairs.** All 52: AF 14, HF 8, stroke 7, eGFR 16, CKD 7 (`table_s_pair_evidence_tiered.csv`, md5 b7f678ee). All are run and all are reported.
- **Instrument and harmonization.** As SM7 and the post hoc extension, unchanged: the discovery lead variant, no proxies; joined by chromosome, position in the resource's build and allele pair (the rsID, where printed, is kept beside it); alignment to the protein-raising allele by label, with the strand complement allowed for non-palindromic SNVs; palindromes with minor-allele frequency up to 0.42 checked against the resource's frequency (|ΔEAF| > 0.10 flagged), above 0.42 a forward-strand assumption; exactly one matching row, otherwise "not evaluable" with the reason. A palindrome whose resource prints no frequency is flagged as such.
- **Estimate.** Wald ratio with first-order SE; the class uses each resource's own p for the instrument (SM7, erratum 2).
- **Classes (existing rule).** Agree: the discovery sign with p < 0.05. Differ: the opposite sign with p < 0.05. Otherwise inconclusive. Sign agreement alone is reported beside the classes, with heterogeneity against discovery (z-test treating the two as independent).
- **Reported per outcome and overall:** evaluable; direction kept; agree; differ; passing a Bonferroni correction for the number of evaluable pairs in N3 (post hoc, as 5.10); and the through-origin inverse-variance-weighted slope of external on discovery estimates (weights 1/external SE², SE fixed and with overdispersion, as P13S5.5.9) for AF, HF, stroke and CKD separately and pooled across these four (all log-odds). eGFR: by sign only, no slope (scales differ). Also overall with the 28 T2D and CAD pairs of Table S14, for the counts only.
- **Coverage, recomputed.** The new class enters the coverage matrix's `external_outcome` column for these 52 pairs (now "not applicable"; "not evaluable" becomes "not testable"). Recomputed under the existing rules (`ext_r2_pathA.py`, L608, L609; old values asserted first): pairs with no resolved (agree or differ) result over all seven columns (old 10); over the five outcome-reading columns, pairs with no resolved result (old 36) and with two or more (old 18). Old and new side by side.
- **Third table, recomputed** under its rule (two or more agree and none differ among the four outcome-side checks `external_outcome`, `kidney_marker`, `eas_outcome`, `eas_matched`; tier Convergent or Supported), old 9 rows asserted first. Pairs entering or leaving are named, and Flagged pairs that otherwise meet the rule are listed for the footnote.

## 3. Part 3: the second-signal comparison in these external data

- **Pairs.** The compared (analysis-set) pairs of Table S18 whose outcome is AF, HF, stroke, eGFR or CKD: 20 pairs, listed below. Six were "differ" in discovery (DTX3-AF, SDCCAG8-CKD, SDCCAG8-eGFR, DNER-eGFR, ACP1-eGFR, ADAM15-eGFR); 14 "inconclusive". Pairs examined earlier (FGF5-eGFR, SPON1-AF) stay outside, as in N1. APOE-NAFLD is outside (outcome not named).

<!-- PART3-PAIRS -->
```
DTX3-AF DPEP1-AF FGF5-AF COL15A1-AF ADM-AF PCSK9-AF SDCCAG8-CKD FGF5-CKD PLAU-CKD FGR-HF APOE-HF VASN-HF CCL27-HF CD40-Stroke TMPRSS5-Stroke SDCCAG8-eGFR DNER-eGFR ACP1-eGFR ADAM15-eGFR GSTA3-eGFR
```
<!-- PART3-PAIRS -->

- **Fit, usability, classes and robustness: Amendment 2, sections 1-2, unchanged.** The same discovery rows, dosages, retained signals, joint fit and panels (503 primary, 489 beside); only `bY`, `sY` and the outcome N change. Usable when every retained signal's variant joins and s_proxy = max(s_outcome_503, s_outcome_489) < 0.10. Classes: *difference replicated* (external d has the discovery sign of d, p < 0.05); *second signal reproduced* (external kB has kA's discovery sign, p < 0.05); *neither*. Benjamini-Hochberg q across the usable pairs of this part; 489-panel class; LD robustness by 5,000 bootstrap draws of the 503 panel with the discovery code and seeds; the descriptive expected number of replications.
- **Join (as N1's DIAMANTE join).** By chromosome, position in the resource's build and allele pair, with N1's alignment rules. No p-recovered sensitivity tree: Beta and SE in all five resources are printed to at least three significant figures (this is checked and printed at run time; if a resource prints fewer, the N1 sensitivity tree is added for it and the departure stated).
- **eGFR scale.** The irnt scale changes the size of d but not its sign or its p; the classes are read as above.
- **Reading (from the work order).** The Amendment 2 reading is applied to all testable "differ" pairs together, T2D and CAD (5) with those of this part: if more than half are *difference replicated*, the text may say the dependence on the signal held in independent outcome data; if half or fewer, it may not. The count for this part alone is reported beside it.
- **Combined summary.** Across T2D, CAD and the new outcomes: testable "differ" pairs, difference replicated, direction of d kept, and the range of external over discovery d. For eGFR pairs the ratio of sizes is not computed (scale differs); they enter the direction count only.

## 4. Stops (work order)

Stop and report, without continuing, if a resource turns out to contain the discovery data, if a rule here cannot be applied as written, or if downloads would exceed about two days.
