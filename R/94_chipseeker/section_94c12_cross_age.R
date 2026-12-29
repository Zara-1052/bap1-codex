# 94_chipseeker/section_94c12_cross_age.R
# Is the H3K27me3 feature distribution more different across ages for gains or for losses?
# Unit    One category within a tested class at P12 and adult, then a four-category distance.
# Inputs  94c06 counts by chromosome and 94c07 category contrasts.
# Outputs 94_chipseeker/tables/{h3k27me3_cross_age.tsv,paired_age_distances.tsv,
#         paired_age_deletions.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c12_cross_age.R

source("94_chipseeker/population.R")
contrasts <- read_summary("contrasts.tsv.gz")
counts <- readRDS(file.path(table_dir,"chromosome_counts.rds"))
measure <- subset(contrasts,bins=="coarse" & chromset=="chr1-19,X" & grepl("H3K27me3",label))
fields <- c("share_up","share_down","share_inv")
class <- setNames(states,fields)
groups <- subset(specifications,filter=="primary" & label=="adult_H3K27me3" &
                        geometry %in% c("lab_summit","fullpeak","summit_1to1","window401"))

# 1. For a single category the earlier audit combined two independent
# genomic standard errors, using 3.92 as the two-sided interval width.
# These are different animals and different tested peak populations.
age_contrast <- function(a,b,field) {
  stopifnot(nrow(a)==1L,nrow(b)==1L,a$category==b$category)
  se <- function(d) (d[[paste0(field,"_hi")]]-d[[paste0(field,"_lo")]])/3.92
  half <- 1.96*sqrt(se(a)^2+se(b)^2)
  delta <- a[[field]]-b[[field]]
  data.frame(gen=a$gen,adult=a$label,p12=b$label,geometry=a$geometry,tss=a$tss,
       category=a$category,stat=field,adult_share=a[[field]],p12_share=b[[field]],
       adult_minus_p12=delta,lo=delta-half,hi=delta+half)
}
promoter <- subset(measure,geometry=="lab_summit" & tss==1000 & category=="Promoter")
print(age_contrast(subset(promoter,label=="adult_H3K27me3"),subset(promoter,label=="P12_H3K27me3"),"share_up"))

# 2. To compare all four categories directly, delete the same
# chromosome from both ages in each replicate. Half the absolute
# differences sum to total variation. No locus matching is implied.
tv <- function(a,b) sum(abs(a/sum(a)-b/sum(b)))/2
results <- paired <- deletions <- list()
for (k in seq_len(nrow(groups))) {
  adult <- groups[k,]
  p12 <- adult
  p12$label <- if (adult$gen=="B") "P12_H3K27me3" else "P12_H3K27me3_0805CT"
  current <- measure[measure$gen==adult$gen & measure$geometry==adult$geometry & measure$tss==adult$tss,]
  later <- counts[[comparison_id(adult)]]$coarse
  early <- counts[[comparison_id(p12)]]$coarse
  stopifnot(identical(dimnames(later),dimnames(early)))
  for (field in fields) {
    label <- paste(comparison_id(adult),field)
    for (category in coarse_levels) {
      a <- current[current$label==adult$label & current$category==category,]
      b <- current[current$label==p12$label & current$category==category,]
      results[[paste(label,category)]] <- age_contrast(a,b,field)
    }
    direction <- class[[field]]
    a <- later[direction,,]
    b <- early[direction,,]
    point <- tv(rowSums(a),rowSums(b))
    omitted <- vapply(colnames(a),function(ch)
                tv(rowSums(a)-a[,ch],rowSums(b)-b[,ch]),numeric(1))
    bounds <- chrom_interval(point,omitted)
    id <- data.frame(gen=adult$gen,geometry=adult$geometry,tss=adult$tss,direction)
    paired[[label]] <- data.frame(id,TV=point,lo=bounds[2],hi=bounds[3],row.names=NULL)
    deletions[[label]] <- data.frame(id,as.data.frame(t(omitted)),row.names=NULL)
  }
}
single <- do.call(rbind,results)
distances <- do.call(rbind,paired)
print(subset(single,geometry=="lab_summit" & tss==1000L & category=="Promoter"))
print(subset(distances,geometry=="lab_summit" & tss==1000L))
write_precise(single,file.path(table_dir,"h3k27me3_cross_age.tsv"))
write_precise(distances,file.path(table_dir,"paired_age_distances.tsv"))
write_precise(do.call(rbind,deletions),file.path(table_dir,"paired_age_deletions.tsv"))
cat("Saved",nrow(single),"age contrasts and",nrow(distances),"paired distances in",table_dir,"\n")
