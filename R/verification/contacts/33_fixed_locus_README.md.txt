# Fig 4 robustness: fixed-locus A→B & deep-B buffering shared-measurement check

Two reviewer-style critiques of Figure 4, tested empirically. **Exploratory / holding — not wired into the paper.**
PC1 = HOMER 25 kb, 3 ctrl + 3 mut animal reps, both ages (`/data2/rs_256/hic/Homer_ref/{P13,adult}_compartments.txt`, += A).

---

## Critique 1 — age-specific group membership ≠ same-region A→B movement
Fig 4 compares mark-defined groups whose membership changes with age (K27me3-only: ~12,770 peaks P13 vs
~8,340 adult). A leftward shift in the group PC1 distribution could be membership turnover, not loci sliding A→B.
**Test:** fixed 25 kb grid, paired P13→adult. (`scripts/fixed_locus_AtoB.py`)

> **Unit note:** the Fig 4 panel counts *peaks* (age-specific calls). Fixed-locus tracking needs a *fixed grid*,
> so we use 25 kb bins (strict me3-only: K27me3 peak, no K119ub, no K27ac). Bin counts (2,216 P13 / 3,233 adult)
> differ from the figure's peak counts — that unit mismatch is *itself* the point: you cannot track age-specific
> peak calls, you must track fixed loci.

**Findings:**
- **Same-region movement is real but modest.** Fixed me3-only@P13 bins: PC1 +0.67→+0.25 (dPC1 −0.24, Wilcoxon
  p≈1e-122); **18% cross A→B** (vs 4.3% B→A). Not a global drift (all-bins dPC1 +0.01, symmetric 7%/7%). So the
  same regions do shift toward B — but mostly as graded A-weakening (A% 72→58), only ~1 in 5 actually switches.
- **Most of the adult group's B-character is turnover, not movement.** The adult me3-only group = 878 stable
  (me3-only both ages) + 2,355 newcomers. Newcomers were **already more-B at P13** (PC1 −0.15 vs stable +0.36,
  MWU p≈2e-25) and sit at −0.75 / 18% A as adults. The stable set only reaches −0.26 / 42% A. So the group-level
  "A→B shift" substantially **overstates same-region movement**.
- **K119ub co-mark tethers to A.** Fixed me3-only@P13 bins that gain K119ub (→cPcG) stay 74% A at adult; those
  that stay me3-only fall to 42% A (dPC1 −0.39); gain-K27ac →98% A.

**Verdict:** the critique is correct — support the A→B claim with the fixed-locus framing. Honest statement:
*the same K27me3-only regions shift measurably toward B developmentally (−0.24, 18% flip), but the adult group's
strong B-character is driven more by membership turnover (newcomers already B-leaning); K119ub co-marking holds
regions in A.*

---

## Critique 2 — deep-B "buffering" vs shared-measurement coupling
Fig 4G stratifies/colors adult KO ΔPC1 by adult-**ctrl** PC1. But ΔPC1 = mean(mut) − mean(adult ctrl), so the
stratifier is *also subtracted* → regression-to-the-mean could manufacture the "shallow-B reverses / deep-B
buffered" gradient. **Test:** break the coupling with held-out reps. (`scripts/buffering_heldout_controls.py`)

Schemes: **naive** (stratvar = mean ctrl₁₋₃; Δ = mut − mean ctrl₁₋₃, shared); **held-out** (stratvar = mean of two
ctrl reps; Δ = mut − the *third* ctrl rep, independent noise; rotated); **indep-timepoint** (stratvar = P13 WT PC1);
**RTM null** (pseudo-mut = one ctrl rep, baseline = another, no genotype effect).

**Findings (within WT K27me3 peaks, n=9,293):**
| scheme | slope of ΔPC1 vs B-depth, within B |
|---|---|
| naive (shared) | +0.170 |
| **held-out (de-biased)** | **+0.168** |
| indep-timepoint (P13 PC1) | +0.063 |
| RTM null (single-rep) | +0.055 |

- **The shared-measurement artifact is empirically negligible:** naive − held-out = **+0.002**. HOMER PC1 is
  reproducible across the 3 animal reps, so the RTM inflation the critique worried about barely occurs at 3-rep
  depth (mean-of-3 has little noise). Stratum means are nearly identical naive vs held-out (deep B +0.064/+0.062;
  shallow B +0.196/+0.207).
- **The buffering gradient is real and survives de-biasing:** within K27me3 peaks, shallow-B bins move +0.21 toward
  A under KO vs deep-B only +0.06 — a genuine +0.17 slope, unchanged by held-out controls.
- **But it is specific and relative:** genome-wide (not restricted to K27me3) there is **no** buffering gradient
  (slope +0.035). And every K27me3 stratum has *positive* ΔPC1 (a global KO→A shift within Polycomb), so deep-B is
  buffered *relative* to shallow-B, not unchanged.
- indep-timepoint slope is weaker (+0.063) — regression *dilution* from using P13 PC1 as a proxy for adult B-depth
  (compartments change with age), a conservative underestimate, **not** evidence of artifact.

**Verdict:** the concern is methodologically valid but, tested directly, the deep-B buffering is **not** a
shared-measurement artifact here — it holds under held-out controls. The honest caveats to add are (a) the effect is
specific to K27me3 peaks, not genome-wide, and (b) it is a *relative* attenuation on top of a uniform KO→A shift.

---

## Critique 2b — test the age difference in the genotype effect DIRECTLY
Rather than stratifying adult-only ΔPC1 by adult-ctrl PC1, measure the KO effect **separately at each age**
(independent experiments) and test the genotype×age interaction. (`scripts/age_genotype_interaction.py`)
KO effect @ age = mean(mut) − mean(ctrl); DiD = KO_adult − KO_P13. Significance uses the **3 animals/group as
replicates** (per-animal class mean → 2×2×3 → Welch interaction contrast; no pseudoreplication). Compartment
classes defined with independent/held-out controls.

**Findings (animals as replicates):**
| class | n | KO eff @P13 | KO eff @adult | DiD | p |
|---|---|---|---|---|---|
| all K27me3 | 9,293 | +0.082 | +0.119 | +0.037 | 0.024 |
| **A@P13→B@adult switchers** | 1,859 | +0.208 | +0.190 | **−0.019** | **0.48 (ns)** |
| deep-B@adult (K27me3) | 2,775 | +0.122 | +0.064 | −0.059 | 0.060 |
| shallow-B@adult (K27me3) | 793 | +0.118 | +0.194 | +0.076 | 0.013 |
| stable-A (K27me3) | 3,440 | +0.022 | +0.121 | +0.099 | 5e-04 |

- KO always pushes toward A (all effects +, both ages).
- The reversible/committed dichotomy appears as a **gradient across B-depth**: shallow-B KO effect GROWS with age
  (adult-dominant reversal, p=0.013); deep-B SHRINKS with age (P13-dominant / buffered at adult, p=0.060 borderline).
- **But for the exact switch loci the figure highlights (A@P13→B@adult), the age difference is NS** (DiD −0.02,
  p=0.48) — the opposing shallow/deep contributions cancel. The dichotomy is a within-depth gradient, not a
  property of switchers.
- Strongest interaction is actually **stable-A** (KO pushes A-regions more A at adult, p=5e-4) — not the switch story.

**Verdict:** this is the cleaner way to make the point (no shared-measurement trap, animals as replicates). It
*partly* supports the reversible/committed framing (shallow-B adult-dominant, deep-B trends P13-dominant) but the
switch-loci claim as drawn isn't supported directly, deep-B is only borderline, and effects are small (DiD ≤ 0.1).
Consistent with the buffering result (deep-B KO effect fades by adult = "buffered").

### Files
- `scripts/fixed_locus_AtoB.py` → `results/fixed_locus_{table,paired_stats,fate}.csv`, `figures/fixed_locus_AtoB.*`
- `scripts/buffering_heldout_controls.py` → `results/buffering_{slopes,strata}.csv`, `figures/buffering_heldout.*`
- `scripts/age_genotype_interaction.py` → `results/age_geno_{table,interaction}.csv`, `figures/age_geno_interaction.*`

### Open items (for when we decide how to address)
- Reconcile the peak-vs-bin unit for Critique 1 at the figure's exact resolution (optional peak-level fixed-locus pass).
- If buffering goes into the paper, stratify by held-out ctrl in the actual panel and state the two caveats.

## Metric check — contact-based A-association vs ΔPC1 (25 kb)
`scripts/contact_compartment_score.py` → `results/contact_compartment_{score,byclass}_25kb.csv`.
Score(i)=log2(mean trans contact to stable-A anchors / to stable-B anchors), per age×genotype (merged coolers,
point estimates). KO effect = score(mut)−score(ctrl).

- **PC1 is a good proxy:** per-bin KO effect agrees with ΔPC1 at ρ=+0.69 genome-wide, **+0.84 within K27me3**.
  The compartment effect PC1 reports is mirrored in actual trans contacts — PC1 isn't misleading for magnitude/direction.
- **KO→A at both ages on contacts too** (all classes positive), consistent with the PC1 story.
- **The subtle age-interaction is metric-dependent and small.** On contacts, the KO effect is *larger at adult* for
  every class (switch DiD +0.074, shallow-B +0.110, stable-A +0.190), i.e. mildly adult-dominant — whereas PC1 had
  switchers flat/slightly P13-dominant and deep-B P13-dominant. So the "reversible(adult)/committed(P13)" age-skew
  does NOT survive a metric swap; it's at the noise level and flips sign depending on eigenvector vs contacts.
  Both metrics agree only on the extremes: **stable-A strongly adult-dominant; deep-B relatively buffered (smallest DiD +0.025).**

**Verdict on "is ΔPC1 the right metric":** fine for *whether/how much* a region changes compartment association
(contacts confirm it, ρ 0.84 at Polycomb). NOT reliable for the *which-age-dominates* fine structure — that claim is
metric-dependent and shouldn't be leaned on. (Caveat: contact metric is pooled, no per-animal CI; chr10 locus not re-checked on contacts.)

## K27me3 KO effect: P13 vs adult — DiffBind + 3D (the real story)
Scripts: `k27me3_change_p13_vs_adult.py` (bigwig, SUPERSEDED for direction), `k27me3_three_followups.py`
(DiffBind, trustworthy), `k27me3_why_and_3d.py`, `h2aub_compaction_link.py`. Figures: `dev_crossover.png`,
`h2aub_compaction_link.png`.

**⚠ bigwig vs DiffBind:** the quick depth-centered bigwig pass got the GEOGRAPHY right (KO strips K27me3 from
canonical Polycomb, adds ectopically at K27ac sites — both ages) but the AGE-DIRECTION wrong. DiffBind
(replicate FDR) is authoritative.

**(a) significance (DiffBind):** canonical-Pc K27me3 LOSS is biggest at **P13** (medFold −0.20, 1298 sig-down)
and FADES by adult (−0.06); ectopic (K27ac) GAIN present early, CONSOLIDATES by adult (A +0.05→+0.24).
Not the "deepens at adult / B-gains" I first said from bigwig.
**(b) gene classes (adult):** K27me3 lost in A = promoter-proximal (~20kb) poised neuro/dev genes (Dscam, Plxna4,
Lmx1b, Cdh4); gained in B = distal (~81kb) gene-desert near big neuronal genes (Cntnap2, Robo1). Both dev-TF
DEPLETED (2–3% vs 4.6% bg) — not targeting dev-TF promoters.
**(c) switch loci:** A@P13→B@adult bins are NOT where K27me3 is re-deposited (1.5% overlap gain vs 3.0% other =
DEPLETED). Compartment switch and K27me3 change happen at DIFFERENT places → decoupled.

**WHY the loss fades:** at P13 KO loss scales with WT K27me3 level (ρ −0.49) = mark broadly BAP1-dependent;
at adult that link vanishes (ρ −0.03) = K27me3 maintained BAP1-independently (locked in). WT canonical-Pc K27me3
also declines P13→adult (bigwig 5.5→5.1, semi-quant).

**3D — the crossover:** KO STRENGTHENS Polycomb loops (logFC +0.05 P13 → **+0.22 adult**, p 1e-17/1e-158) and TADs
(IR +0.06→+0.11, p 1e-31/1e-87), GROWING into adult — mirror-image of the fading mark loss. So the KO phenotype
shifts **mark-loss (young) → 3D over-compaction (old)**, the two decoupled in time.

**H2Aub link:** Polycomb-loop strengthening correlates with anchor ΔH2Aub (ρ +0.32 P13 / +0.19 adult), partial|ΔK27me3
+0.19/**+0.32** (K27me3-independent, stronger at adult). CAVEAT: anchor ΔH2Aub is mostly NEGATIVE (H2Aub drops at
canonical-Pc) — so it's H2Aub RETENTION, not excess, that tracks loop gain; modest (ρ~0.2–0.3), correlational.

## FIRM-UP (replicate/animal-level) — corrections to the crossover
`firm_up_crossover.py` + `firm_up_figure.py` → `crossover_replicate.png`, `crossover_replicate_stats.csv`.
Animals (3 ctrl + 3 mut) as the replicate unit; per-animal mean over the Polycomb set → genotype×age interaction (Welch).

- **LOOP crossover HOLDS:** Polycomb-loop CPM KO−WT = +0.055 P13 (p=0.031), +0.290 adult (p=0.0028);
  **crossover interaction p=0.0014.** Real and animal-significant.
- **TAD crossover DOES NOT hold:** IR KO−WT = +0.063 P13 (p=0.28, n.s.), +0.126 adult (p=0.0097);
  **crossover interaction p=0.32 (n.s.).** The earlier p=1e-31/1e-87 were TAD-level pseudoreplication. Demote to
  "TADs strengthen at adult" only; drop the TAD developmental-crossover claim.
- **"locked in / BAP1-independent" RETRACTED:** that rested on the unreliable bigwig Δ (adult ρ −0.03). DiffBind says
  adult canonical-Pc loss still scales with WT abundance (ρ −0.37, vs −0.50 P13) — milder but NOT decoupled. Honest
  statement: KO strips less K27me3 at adult, still BAP1-sensitive.

**Defensible crossover = mark-loss early (DiffBind) + Polycomb-LOOP over-compaction late (interaction p=0.0014), decoupled.**

## CONSOLIDATED STATE (post-retraction, fullpeak canonical) — 2026-11-13
After the "show me the data / both-ages / distributions" round, most age-specific claims collapsed.
**SURVIVES:** K27me3 broadly stripped from canonical Polycomb BOTH ages (deeptools); the two rules
(abundance-coupling ρ≈−0.35, H2Aub-direction-following ρ≈+0.2–0.3) IDENTICAL both ages (not age-specific);
ectopic K27me3-at-K27ac gain real both ages, bigger adult; LOOP over-compaction crossover animal-sig
(p=0.0014) + B-biased (p=0.023); A-recovers/B-persists modest (site-level sig, per-animal n.s.).
**RETRACTED:** age-specific organizing principle; K27ac-signal gain at adult (K27ac ~unchanged — was
K27me3@K27ac mislabeled); distal-specific loss (promoters lose too); balanced adult gains/losses
(loss-dominated 2:1); TAD crossover; "locked-in".
**INTEGRATIVE:** KO Polycomb-loop over-compaction scales with compartment strength (steeper deep-B;
adult ρ=−0.23 vs P13 −0.11; higher at adult) — biggest where/when compartments are strongest
(`integrate_compartment_strength.py`), tying to the paper's stronger-at-adult compartmentalization.
**Figures:** p1_depth_breadth + deeptools/ (K27me3@K27me3 loss, K27me3@K27ac gain, both ages);
p2_redo (A/B deficit per age, no 'density'/'recovery'); p3_organizing_principles (rules same both ages);
loci/k27me3_recovery/*dtracks* (plotgardener format: Pearson+PC1+ΔPC1+marks WT/KO/KO−WT; Hoxc13 A-recover,
Clstn2 B-persist); integrate_compartment_strength.
**Engine:** `pg_comp_recovery_engine.R` (⚠ locus window coords MUST be multiples of 100kb map res or
Pearson map blanks).

## COMPARTMENT-RIDE + ESCAPERS (2026-11-13)
Survey (survey_compartment_scaling.py, intuitive_slopegraph.py): nearly every KO effect becomes more
B-concentrated at adult — K119ub gain, Polycomb loop + TAD over-compaction, K27me3 loss all consolidate
repression in deep B as compartments strengthen. (⚠ the z-scored "B-minus-A" overlay figure was NOT
intuitive; prefer per-feature effect-vs-PC1 lines or the slopegraph.)
**ESCAPERS** (escaper_atac.py / escaper_rna.R / escaper_summary.py → results/escapers_annotated.csv):
deep-B (PC1<−0.5) K27ac sign-flips loss→gain P13→adult (−0.14→+0.49; 53% sig-gain, n=113). These are DE NOVO
(low WT K27ac) and undergo COORDINATED derepression in the adult KO: K27me3 −0.87, K27ac +0.86, ATAC +4.2
(91% gain, p=2e-50), RNA +0.33 (78% up, 42% sig-up, p=1e-14). They are NEURONAL genes (Epha5, Cntnap5a,
Lrrtm4, Chrm3, Unc5d, Fat3, Lrrc7, Csmd1) — functional escape of silenced neuronal genes from the maturing
B compartment. This is the activating counterpoint to the otherwise repression-consolidating phenotype.
