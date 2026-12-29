# verification/rna/check_97ex1113.R
# Rscript verification/rna/check_97ex1113.R from research/R in mariner_env
# Use exact keys, membership, counts, tie ranks and decisions. Mean
# reductions and track logs admit 2e-12, date contrasts 1e-13. Allow
# 1e-10 on correlations and deletion estimates, 1e-9 on contact changes
# as in 85r08 and 39i. Keep the 13-place response-rank print error
# (5.01e-13 relative) separate from this arithmetic tolerance.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("shared/retained_file.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
folder <- "97_explanations/tables"
d <- "../investigations/discordance/results"
review <- "../reviews/synthesis_region_check/results"
contacts <- "../reviews/synthesis_contacts"
ub <- "../investigations/ub_composition"
read <- function(f) read.delim(file.path(folder,paste0(f,".tsv")))
tests <- list()
region <- read.delim(file.path(folder,"regional_data.tsv.gz"))
fields <- c("chrom","start","end","exact_n","valid","emseq_CC","emseq_CAC","wgbs_CC","wgbs_CAC",
    "all_CAC_diff","P13_change","adult_change","adult_ub_response","adult_ub_raw","adult_T","adult_share")
q <- read_parquet(local_object(file.path(d,"regional.parquet")),
      columns=c(fields,paste0(rep(c("M","H","T"),each=4),c(8,9,12,13))))
q$F_T <- (q$T12+q$T13-q$T8-q$T9)/2
q$F_share <- with(q,50*(H12/(M12+H12)+H13/(M13+H13)-H8/(M8+H8)-H9/(M9+H9)))
q$pilot <- with(q,valid & is.finite(emseq_CC+emseq_CAC+wgbs_CC+wgbs_CAC))
fields <- c(fields,"F_T","F_share","pilot")
key <- c("chrom","start","end")
tests$regional <- compare_tables(region[fields],q[fields],"25 kb inputs",key,
       c("F_T","F_share","adult_T","adult_share","adult_ub_raw"),2e-12)
# Requiring every actual rank is stronger than agreement of the correlations.
for (name in c("adult_T","adult_share","adult_ub_response","adult_ub_raw","adult_change","all_CAC_diff"))
  stopifnot(identical(rank(region[[name]][region$valid]),rank(q[[name]][q$valid])))
correlations <- read("regional_correlations")
spearman <- read.delim(file.path(d,"map_rho.tsv")) %>%
  filter(unit=="25kb",outcome %in% c("adult_T","adult_share"),
       predictor %in% c("adult_ub_response","adult_ub_raw","adult_change","all_CAC_diff")) %>%
  transmute(regions=n,predictor,outcome,correlation=rho)
tests$rank <- compare_tables(subset(correlations,method=="Spearman")[names(spearman)],spearman,
      "rank comparisons",c("predictor","outcome"),"correlation",1e-10)
prior <- function(name) {
  read.delim(file.path(review,paste0(name,".tsv"))) %>% filter(population=="all",female_CG=="F",
      predictor1=="emseq_CAC",predictor2=="P13_change",second_outcome=="share")
}
fit <- prior("response_rank")
stopifnot(nrow(fit)==1L)
linear <- data.frame(regions=fit$bins,predictor=c(fit$predictor1,fit$predictor2),outcome=rep(c("F_T","F_share"),each=2),
       correlation=c(fit$r1_total,fit$r2_total,fit$r1_second,fit$r2_second))
tests$linear <- compare_tables(subset(correlations,method=="Pearson")[names(linear)],linear,
      "linear comparisons",c("predictor","outcome"),"correlation",1e-10,5.01e-13)
by_chr <- prior("response_rank_chrom") %>% transmute(chrom,bins=n_chrom,same=this_chrom_det,omitted=other_chrom_det,
      estimate=fit$det,lo=fit$genome_lo,hi=fit$genome_hi)
tests$det <- compare_tables(read("regional_determinants"),by_chr,"determinant","chrom",
         c("same","omitted","estimate","lo","hi"),1e-10,5.01e-13)

# 2. The panel was selected before restricting the multimodal support.
grid <- read_tsv(file.path(contacts,"data/grid.tsv.gz"))
hubs <- filter(grid,hub) %>% transmute(chrom,start,end,percentile=adult_me3_percent,eligible_bins=sum(grid$valid))
bins <- read("contact_windows")
tests$windows <- compare_tables(bins[names(hubs)],hubs,"control H3K27me3 windows",key,"percentile",2e-14)
eligible <- inner_join(hubs,filter(q,valid),by=key,relationship="one-to-one")
want <- c(key,"adult_T","adult_share")
tests$eligible <- compare_tables(filter(bins,reason=="eligible")[want],eligible[want],
        "shared DNA panel",key,c("adult_T","adult_share"),2e-12)
current <- read("contact_changes")
dna <- subset(read.delim(file.path(d,"contact_dna.tsv")),panel=="hub")
expected <- data.frame(selected=nrow(hubs),measured=dna$n[dna$field=="adult_T"],
           positive=dna$positive[dna$field=="adult_T"],total=dna$mean[dna$field=="adult_T"],
           share=dna$mean[dna$field=="adult_share"])
tests$DNA <- compare_tables(current,expected,"contact window DNA",NULL,c("total","share"),1e-10)
measure <- read.delim(file.path(contacts,"results/by_library.tsv")) %>%
      filter(panel=="hub",band %in% c("long","trans"),scheme=="balanced",omit=="none")
ref <- measure %>% group_by(age,band) %>% summarise(controls=sum(genotype=="ctrl"),mutants=sum(genotype=="mut"),
       pairs=unique(n_pairs),lowest_control=min(2^preference[genotype=="ctrl"]),
       highest_mutant=max(2^preference[genotype=="mut"]),separated=highest_mutant<lowest_control,.groups="drop")
original <- read.delim(file.path(contacts,"results/contrasts.tsv")) %>%
    filter(panel=="hub",metric=="preference",scheme=="balanced",comparison %in% ref$age,band %in% ref$band) %>%
    transmute(age=comparison,band,ctrl_log2,mut_log2,pct)
ref <- inner_join(ref,original,by=c("age","band"),relationship="one-to-one")
tests$preference <- compare_tables(read("contact_preferences"),ref,"per library contact separation",c("age","band"),
       c("lowest_control","highest_mutant","ctrl_log2","mut_log2","pct"),1e-9)

# 3. Use original class counts and measured library scaling, keeping
# the released end-point overlays out of the disjoint class comparison.
a <- read.delim(file.path(ub,"results/library_shares.tsv")) %>% filter(mark=="H2AK119ubLate") %>%
   transmute(srr,public_name,date,genotype,readable_total,active=n_active,quiet=n_quiet_inter+n_quiet_genic,
             active_share=s_active,quiet_share=s_quiet)
tests$counts <- compare_tables(read("ub_libraries")[names(a)],a,"active and quiet counts","srr",
      c("active_share","quiet_share"),1e-13)
a <- read.delim(file.path(ub,"results/date_effects.tsv")) %>% filter(mark=="H2AK119ubLate") %>%
      transmute(date,controls=n_ctrl,mutants=n_mut,active,quiet,response=active-quiet)
scale <- read.delim(file.path(ub,"lab_trace/results/offset_summary.tsv")) %>%
     filter(date!="mean") %>% transmute(date,offset=lab_offset_log2_total_rnorm)
a <- inner_join(a,scale,by="date",relationship="one-to-one")
tests$dates <- compare_tables(read("ub_dates")[names(a)],a,"scale and date effects","date",
      c("active","quiet","response","offset"),1e-13)
strata <- read.delim("../investigations/temporal_order/results/level_strata.tsv") %>%
       filter(stratifier=="ctrl_ac_level_onedate") %>% group_by(q) %>%
       summarise(splits=n_distinct(split),early=mean(p12_ub),reserved=mean(ub_eff_heldout),.groups="drop")
curve <- inner_join(strata,read.delim(file.path(ub,"results/figure_panelD.tsv"))[c("q","ub")],by="q")
tests$curve <- compare_tables(read("ub_activity")[names(curve)],curve,"control activity strata","q",
      c("early","reserved","ub"),1e-13)
save_comparison(bind_rows(tests),"verification/rna/97ex1113.tsv")
