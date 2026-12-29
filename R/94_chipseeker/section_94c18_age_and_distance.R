# 94_chipseeker/section_94c18_age_and_distance.R
# Do the H3K27me3 comparison and the ATAC promoter result survive alternate definitions?
# Unit    A share or total variation distance in tested peaks on chr1–19 and X.
# Inputs  94c15 workbook labels and flags and 94c17 chromosome deletions.
# Outputs 94_chipseeker/tables/{workbook_age_shares.tsv,workbook_age_effects.tsv,
#         workbook_distances.tsv,wide_promoters.tsv,retained_atac.tsv,
#         wide_distances.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c18_age_and_distance.R

source("94_chipseeker/workbook_measures.R")
base <- readRDS(file.path(table_dir,"workbook_chromosomes.rds"))
adult <- "adult_H3K27me3"
early <- "P12_H3K27me3"
ub <- "adult_H2AK119ub"
atac <- "adult_ATAC"

# 1. Each conditional share has an independent genomic error estimate
# in the age comparison. Recover it on the same percentage-point scale.
age_share <- function(label,direction,feature) {
  values <- vapply(base[[label]]$share,function(z) 100*z[direction,feature],numeric(1))
  genomic_effect(label,paste(direction,feature),values)
}
age_effect <- function(a,b) {
  stopifnot(a$quantity==b$quantity)
  se_adult <- (a$hi-a$lo)/3.92
  se_early <- (b$hi-b$lo)/3.92
  delta <- a$est-b$est
  half <- 1.96*sqrt(se_adult^2+se_early^2)
  data.frame(label="H3K27me3",quantity=paste("cross-age adult-P12",a$quantity,"(pts)"),
      adult_pct=a$est,P12_pct=b$est,est=delta,lo=delta-half,hi=delta+half)
}
example <- age_effect(age_share(adult,"up","Promoter"),age_share(early,"up","Promoter"))
print(example)
shares <- effects <- list()
for (direction in classes) for (feature in c("Promoter","Distal","Intron")) {
  a <- age_share(adult,direction,feature)
  b <- age_share(early,direction,feature)
  id <- paste(direction,feature)
  shares[[id]] <- rbind(a,b)
  effects[[id]] <- age_effect(a,b)
}
age <- do.call(rbind,effects)
print(age[,c("quantity","adult_pct","P12_pct","est","lo","hi")])
write_precise(do.call(rbind,shares),file.path(table_dir,"workbook_age_shares.tsv"))
write_precise(age,file.path(table_dir,"workbook_age_effects.tsv"))

# 2. A second question concerns all four labels at once. Pair the same
# chromosome omission across ages. Read the comparison with adult
# below-threshold peaks alongside the comparison across ages.
a <- base[[adult]]$share
b <- base[[early]]$share
stopifnot(identical(names(a),names(b)))
paired <- function(direction,description) {
  values <- vapply(names(a),function(j) sum(abs(a[[j]][direction,]-b[[j]][direction,]))/2,numeric(1))
  genomic_effect("H3K27me3",description,values)
}
tv <- rbind(paired("down","TV adult down vs P12 down"),
            paired("up","TV adult up vs P12 up"),
            paired("unchanged","TV adult unch vs P12 unch"),
            genomic_effect("H3K27me3","TV adult down vs adult unch (same-age ref)",
                           composition_gap(a,"down","unchanged")))
print(tv[,1:5])
write_precise(tv,file.path(table_dir,"workbook_distances.tsv"))

# 3. Move every row with |distanceToTSS| <= 3,000 bp to Promoter.
# For the additional ATAC exclusion leave the promoter distance at 1 kb.
wide <- lapply(c(ub,atac,adult,early),function(label)
    feature_distributions(peak_sample(label,wider=TRUE)))
names(wide) <- c(ub,atac,adult,early)
retained <- peak_sample(atac,drop=TRUE)
full <- peak_sample(atac)
excluded <- full[!full$row %in% retained$row,]
kept <- feature_distributions(retained)
atac_counts <- data.frame(cls=classes,n=as.numeric(rowSums(kept$counts$full)),
          promoter=kept$counts$full[,"Promoter"],percent=100*kept$share$full[,"Promoter"],
          excluded=as.numeric(table(factor(excluded$cls,levels=classes))))
print(atac_counts)
write_precise(atac_counts,file.path(table_dir,"retained_atac.tsv"))
promoter <- function(label,direction) {
  p <- share_gap(wide[[label]]$share,"Promoter",direction,"unchanged")
  genomic_effect(label,paste0("+-3kb promoter ",direction,"-unchanged (pts)"),p)
}
tests <- rbind(promoter(ub,"down"),promoter(ub,"up"),promoter(atac,"up"),
       genomic_effect(atac,"after drop: promoter up-unchanged (pts)",
                      share_gap(kept$share,"Promoter","up","unchanged")))
print(tests[,1:5])
write_precise(tests,file.path(table_dir,"wide_promoters.tsv"))

# 4. A wider promoter can also change the relative intron and distal
# shares. Keep total variation on the fraction scale and intron excess
# in percentage points.
older <- wide[[adult]]$share
younger <- wide[[early]]$share
broader <- rbind(
  genomic_effect(ub,"1D +-3kb logOR down at promoter",
                 vapply(wide[[ub]]$counts,raw_log_odds,numeric(1),direction="down")),
  genomic_effect(adult,"3C adult +-3kb TV down vs unchanged",composition_gap(older,"down","unchanged")),
  genomic_effect(adult,"3C adult +-3kb intron down-unchanged",
                 share_gap(older,"Intron","down","unchanged")),
  genomic_effect(early,"3C P12 +-3kb TV down vs unchanged",composition_gap(younger,"down","unchanged")))
print(broader[,1:5])
write_precise(broader,file.path(table_dir,"wide_distances.tsv"))
cat("Saved",nrow(age),"independent age effects and",nrow(tv),"paired distances in",table_dir,"\n")
