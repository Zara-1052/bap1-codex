# 94_chipseeker/section_94c21_scope_of_comparison.R
# How far do conclusions about changes of specification extend?
# Unit    A named peak-class contrast linked to its source release and geometry.
# Inputs  94c06 shares, 94c07 contrasts, 94c10 GENCODE checks and 94c14 paired results.
# Outputs 94_chipseeker/tables/{atac_share_shifts.tsv,other_releases.tsv,
#         wider_comparison.tsv,opposite_intervals.tsv,ub_odds_range.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c21_scope_of_comparison.R

source("94_chipseeker/annotation_files.R")
coarse <- read_summary("fractions_coarse.tsv.gz")
fine <- read_summary("fractions_fine.tsv.gz")
results <- subset(read_summary("contrasts.tsv.gz"),bins=="coarse")
other <- read_summary("gencode_vM25_check.tsv")
within <- read_summary("all_alternatives.tsv")
reference <- subset(results,gen=="B" & geometry=="lab_summit" & tss==1000 & chromset=="chr1-19,X")
# Keep the two earlier P12 acetylation runs and adult H2AK119ub v2
# and v3 distinct. The labels identify different measured samples.
versions <- c(adult_H2AK119ub_v2="adult_H2AK119ub",adult_H2AK119ub_v3="adult_H2AK119ub",
              adult_H3K27ac="adult_H3K27ac",adult_H3K27me3="adult_H3K27me3",
              P12_H3K27ac_0805="P12_H3K27ac",P12_H3K27ac_0514="P12_H3K27ac",
              P12_H3K27me3_0805CT="P12_H3K27me3",P12_H2AK119ub_0805="P12_H2AK119ub")

# 1. The wording about a 1.2-point maximum concerned adult ATAC.
# Replacing flagged windows by midpoints retains their tests. Excluding
# the rows changes both the numerator and denominator.
check_share <- function(x,bins) {
  d <- subset(x,label=="adult_ATAC" & tss==1000 & chromset=="chr1-19,X")
  original <- subset(d,geometry=="lab_summit")
  changed <- subset(d,geometry %in% c("summit_1to1","lab_summit_excl_flagged"))
  key <- function(q) paste(q$cls,q$category)
  i <- match(key(changed),key(original))
  stopifnot(!anyNA(i),!anyDuplicated(key(original)))
  data.frame(bins,changed[c("cls","category","geometry")],
       reference_n=original$n[i],alternative_n=changed$n,
       original_pct=100*original$frac[i],alternative_pct=100*changed$frac,
       change_pp=100*(changed$frac-original$frac[i]))
}
shifts <- rbind(check_share(coarse,"coarse"),check_share(fine,"fine"))
print(head(shifts[order(-abs(shifts$change_pp)),],10))
write_precise(shifts,file.path(table_dir,"atac_share_shifts.tsv"))
ub <- subset(results,category=="Promoter" & grepl("^adult_H2AK119ub",label))
print(range(ub$logOR_down_in_cat))
write_precise(ub[c("gen","label","geometry","tss","chromset","n_down","k_down",
              "logOR_down_in_cat","logOR_down_in_cat_lo","logOR_down_in_cat_hi")],
              file.path(table_dir,"ub_odds_range.tsv"))

# 2. The coded comparison in 94c14 used only generation B inputs.
# The text discusses older runs and GENCODE too. Test that extension
# explicitly. Use only corresponding TSS and intergenic flags under
# GENCODE, where absence of priority makes these different estimands.
earlier <- subset(results,gen=="A")
earlier$target <- unname(versions[earlier$label])
earlier$source <- "earlier direct windows"
gencode <- subset(other,flag %in% c("tss1kb","intergenic"))
gencode$target <- ifelse(gencode$gen=="B",gencode$label,unname(versions[gencode$label]))
gencode$source <- ifelse(gencode$gen=="B","GENCODE on workbook","GENCODE on earlier run")
gencode$category <- ifelse(gencode$flag=="tss1kb","Promoter","Downstream/Intergenic")
gencode$geometry <- gencode$flag
gencode$tss <- 1000L
gencode$chromset <- "chr1-19,X"
names(gencode) <- sub("_invariant","_inv",names(gencode))
fields <- c("gen","label","target","source","category","geometry","tss","chromset")
stats <- c("down_minus_inv","up_minus_inv","down_minus_up")
measures <- c(fields,stats,paste0(stats,"_lo"),paste0(stats,"_hi"))
alternative <- rbind(earlier[measures],gencode[measures])
id <- paste(reference$label,reference$category)
i <- match(paste(alternative$target,alternative$category),id)
stopifnot(!anyNA(i),!anyDuplicated(id))

# 3. A missing loss class has no discrepancy to score. Show both a
# point sign change and the stricter reversal of two resolved contrasts.
pairs <- lapply(stats,function(stat) {
  lo <- paste0(stat,"_lo")
  hi <- paste0(stat,"_hi")
  d <- data.frame(alternative[fields],stat,lab=reference[[stat]][i],
       lab_lo=reference[[lo]][i],lab_hi=reference[[hi]][i],
       alt=alternative[[stat]],alt_lo=alternative[[lo]],alt_hi=alternative[[hi]])
  d$available <- complete.cases(d)
  d$resolved <- d$lab_lo>0 | d$lab_hi<0
  d$resolved_alt <- d$alt_lo>0 | d$alt_hi<0
  d$point_reversal <- d$lab*d$alt<0
  d$flip <- d$resolved & d$resolved_alt & d$point_reversal
  d$lost <- d$resolved & !d$resolved_alt
  d
})
outside <- do.call(rbind,pairs)
opposite <- subset(outside,available & flip)
print(opposite)
write_precise(outside,file.path(table_dir,"other_releases.tsv"))
write_precise(opposite,file.path(table_dir,"opposite_intervals.tsv"))
summary <- function(x) {
  d <- subset(x,available)
  data.frame(comparisons=nrow(x),missing=nrow(x)-nrow(d),point=sum(d$point_reversal),
       opposite_from_resolved=sum(d$resolved & d$point_reversal),lost=sum(d$lost),
       resolved_opposite=sum(d$flip))
}
groups <- c(list("workbook alternatives"=within),split(outside,outside$source))
overview <- do.call(rbind,lapply(names(groups),function(name)
                        data.frame(source=name,summary(groups[[name]]))))
print(overview)
write_precise(overview,file.path(table_dir,"wider_comparison.tsv"))
cat("Saved",nrow(outside),"explicit comparisons outside the original coded grid in",table_dir,"\n")
