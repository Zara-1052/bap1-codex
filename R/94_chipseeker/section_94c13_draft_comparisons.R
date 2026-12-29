# 94_chipseeker/section_94c13_draft_comparisons.R
# Which measured quantities distinguish the statements in the draft?
# Unit    One historical claim, release, annotation choice and chromosome population.
# Inputs  94c07 contrasts, grouped as in the original annotated panel review.
# Outputs 94_chipseeker/tables/{claims_table.tsv,claim_questions.tsv,combined_locations.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c13_draft_comparisons.R

source("94_chipseeker/population.R")
results <- read_summary("contrasts.tsv.gz")
x <- subset(results,bins=="coarse")
counts <- readRDS(file.path(table_dir,"chromosome_counts.rds"))
questions <- data.frame(
  panel=c(rep("1D",3L),rep("2D/S3D",3L),rep("3C",4L),rep("S6D",3L)),
  sentence=c("promoters more commonly depleted of H2Aub","H2Aub gains most common in introns",
      "H2Aub gains especially distal intergenic","H3K27ac losses more distal intergenic",
      "H3K27ac gains/invariant more promoter","H3K27ac gains/invariant more intron",
      "early H3K27me3 gains more promoter","early H3K27me3 losses more intronic",
      "early H3K27me3 losses more intergenic","adult H3K27me3 losses similar to invariant",
      "ATAC gains more promoter","ATAC losses more intronic","ATAC losses more intergenic"),
  feature=c("Promoter","Intron","Downstream/Intergenic","Downstream/Intergenic","Promoter",
     "Intron","Promoter","Intron","Downstream/Intergenic","all","Promoter","Intron","Downstream/Intergenic"))
ac <- c("adult_H3K27ac","P12_H3K27ac","P12_H3K27ac_0805","P12_H3K27ac_0514")
early_me3 <- c("P12_H3K27me3","P12_H3K27me3_0805CT")
questions$assays <- I(list("adult_H2AK119ub","adult_H2AK119ub","adult_H2AK119ub",
    ac,ac,ac,early_me3,early_me3,early_me3,"adult_H3K27me3","adult_ATAC","adult_ATAC","adult_ATAC"))

# 1. Retain the specific denominators attached to each claim. For
# example, "depleted" could describe the composition of the losses
# or the frequency of losing a promoter among all tested promoters.
gain <- c("share_up","share_inv","share_all","up_minus_inv","up_minus_all","logOR_up_in_cat")
location <- c("share_down","share_up","share_inv")
loss <- c(location,"down_minus_inv","down_minus_up")
joint <- c(location,"up_minus_inv","down_minus_inv","down_minus_up")
atac <- c(location,"down_minus_inv","down_minus_all","logOR_down_in_cat")
questions$statistics <- I(list(
   c(location,"share_all","down_minus_all","down_minus_up","p_down_given_cat",
                       "p_up_given_cat","logOR_down_in_cat","logOR_up_in_cat"),
   gain,gain,c(loss,"logOR_down_in_cat"),joint,joint,
   c(location,"up_minus_inv","down_minus_up","logOR_up_in_cat"),loss,loss,"down_minus_inv",
   c(location,"share_all","up_minus_inv","up_minus_all","logOR_up_in_cat"),atac,atac))
display <- questions
display$assays <- vapply(questions$assays,paste,collapse=",",character(1))
display$statistics <- vapply(questions$statistics,paste,collapse=",",character(1))
write_precise(display,file.path(table_dir,"claim_questions.tsv"))
print(display[1,])

# 2. The H2AK119ub claim table names only the later assay. Earlier
# H2AK119ub versions remain in the 94c07 contrast matrix and in the
# independent v2 recount. Identical labels in different generations
# are kept distinct by the generation and geometry columns.
link <- function(i) {
  question <- questions[i,]
  cat <- if (question$feature=="all") coarse_levels else question$feature
  fields <- unlist(lapply(question$statistics[[1]],function(s) paste0(s,c("","_lo","_hi"))))
  rows <- x[x$label %in% question$assays[[1]] & x$category %in% cat,]
  important <- c(comparison_fields,"category","n_up","n_down","n_inv","k_up","k_down","k_inv")
  data.frame(panel=question$panel,sentence=question$sentence,rows[c(important,fields)],row.names=NULL)
}
print(head(link(1)[c("geometry","tss","chromset","share_down","p_down_given_cat")]))
claims <- data.table::rbindlist(lapply(seq_len(nrow(questions)),link),use.names=TRUE,fill=TRUE)
write_precise(claims,file.path(table_dir,"claims_table.tsv"))

# 3. For H3K27ac the text also combines promoter and intron. The
# individual categories are mutually exclusive. Combine their
# original counts before taking the share or deleting chromosomes.
releases <- subset(specifications,label %in% ac)
combined <- list()
for (i in seq_len(nrow(releases))) {
  meta <- releases[i,]
  tab <- counts[[comparison_id(meta)]]$coarse
  for (direction in states) {
    d <- tab[direction,,]
    n <- sum(d)
    events <- d[c("Promoter","Intron"),]
    k <- sum(events)
    omitted <- (k-colSums(events))/(n-colSums(d))
    bounds <- chrom_interval(k/n,omitted)
    combined[[paste(i,direction)]] <- data.frame(meta[comparison_fields],direction,n,k,
                    frac=k/n,lo=bounds[2],hi=bounds[3],row.names=NULL)
  }
}
location <- do.call(rbind,combined)
print(subset(location,geometry=="lab_summit" & tss==1000L & chromset=="chr1-19,X"))
write_precise(location,file.path(table_dir,"combined_locations.tsv"))
cat("Saved",nrow(claims),"claim-specific rows and all combined H3K27ac memberships in",table_dir,"\n")
