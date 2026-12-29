# Rscript verification/chromatin/isolate_21e.R from research/R
# Isolate the weight and bootstrap calculations on supplied per-center
# contrasts before comparing the complete regeneration in 21e.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/oriented_effects.R")
source("21_variant/arm_balance.R")
source("verification/chromatin/arm_reference.R")
record <- "../investigations/asymmetry/results"
input <- replayed
required <- c("id","chrom","reference","band","gc_L","gc_R","nref_L","nref_R","ncg_L","ncg_R",
              "atac_A","atac_B","e_mc","e_hmc","e_sum",all_marks,dna_ends,
              paste0("e_",rep(c("sum","hmc","ac","ub","me3"),each=2),"_ctrl",c("","mean")),
              paste0(rep(balance_marks,each=2),"_Bctrl",c("","mean")),
              as.vector(outer(dna_ends,paste0("_y",0:7),paste0)))
read_one <- function(chr) {
  x <- as.data.table(read_parquet(file.path(input,paste0(chr,".parquet")),unique(required)))
  x[reference == "lineage" & band == 0L]
}
d <- rbindlist(lapply(chromosomes_mm10,read_one))
selected <- d[abs(atac_A) >= quantile(abs(atac_A),.8) & atac_A != 0]
features <- balance_features(selected,"B",NULL)
print(system.time(fit <- overlap_weights(selected$atac_A,features)))
draws <- chromosome_draws()
z <- weighted_dna(selected,selected$atac_A,fit,"both",draws)
w <- data.table(id = selected$id, orientation = sign(selected$atac_A), baseline_both = fit$w)
expected <- read_parquet(file.path(input,"weights/0_atac_A.parquet"),names(w))
compare_arms("21e_isolated_weights",w,expected,"id","baseline_both",atol=2e-10)
previous <- fread(file.path(record,"balanced.tsv"))[band == 0 & chip_split == "A" & selector == "atac" & model == "baseline"]
compare_arms("21e_isolated_effects",z,previous[,names(z),with=FALSE],"outcome",setdiff(names(z),c("outcome","N")),
               atol=5e-8,rtol=1e-8)
cat("Iteration",fit$fit$iterations,"ESS",fit$ess,"\n")
