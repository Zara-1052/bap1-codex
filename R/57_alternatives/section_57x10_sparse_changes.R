# 57_alternatives/section_57x10_sparse_changes.R
# Could very few CpGs produce the entire decrease of the signed gap?
# Unit: a dyad with a strong DNMT3A preference and complete measured strands.
# Inputs: 57a integer counts, 57c sequence preferences, 57x01 assignments.
# Outputs: 57_alternatives/tables/sparse.tsv, sparse_screens.tsv.gz, sparse_conflicts.tsv,
# sparse_omissions.rds, sparse_sites.rds and noise_sensitivity.tsv.
# Working directory: research/R
# Rscript 57_alternatives/section_57x10_sparse_changes.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/sparse_change.R")
em <- em_panel()
panel <- em$panel
x <- readRDS(file.path(em_tables,"design.rds"))
chrom <- match(panel$chrom,autosomes)
windows <- count_windows(panel)
scale <- c(gap=5,gap_lt_minus1=5,odds=30)
sensitivities <- data.frame(minimum=c(3L,5L,3L),selection=c("main","main","exclude_6_8_14"))

# 1. A gap change below -0.01 in fractions is a decrease greater than
# one percentage point. The odds determinant avoids single-site division
# by a zero count. Preserve the same orientation in both genotypes.
pair_moments <- function(i,j) {
  side <- sign(x[i,"A"])
  y <- oriented_calls(em$methylated,i,side,j,j+4L)
  n <- oriented_calls(em$depth,i,side,j,j+4L)
  change_moments(y/n,y*(y-1)/(n*(n-1)))
}
first <- readRDS(file.path(review_folder,"selected.rds"))[[1]]
example <- pair_moments(first,1L)
print(head(data.frame(panel[first,1:3],gap=example$gap,determinant=example$odds)))
print(fixed_bound(chrom[first],example$gap[,1],example$gap[,2],scale["gap"])[1,])

# 2. Keep the first and second moments of the male-female average
# separate from the moments of one pair. Each average is listed twice
# because there are two sexes in a batch. There are only two batches.
records <- summaries <- members <- list()
for (id in rownames(assignments)) {
  a <- assignments[id,]
  selected <- screen_sites(panel,a$screen)$gain & abs(x[,"A"])>=2
  for (r in seq_len(nrow(sensitivities))) {
    design <- sensitivities[r,]
    include <- selected & em$min_depth>=design$minimum
    if (design$selection!="main") include <- include & !chrom %in% c(6L,8L,14L)
    i <- which(include)
    meta <- data.frame(design,pair=a$pair,screen=a$screen,row.names=NULL)
    members[[length(members)+1L]] <- list(meta=meta,rows=i,reverse=x[i,"A"]<0)
    own <- pair_moments(i,a$j)
    other <- pair_moments(i,a$opp)
    for (endpoint in names(own)) {
      z <- own[[endpoint]]
      alt <- other[[endpoint]]
      product <- z[,1]*alt[,1]
      combined <- cbind((z[,1]+alt[,1])/2,(z[,2]+2*product+alt[,2])/4)
      # Signed estimates of mean squared sex differences can also be
      # negative when the observed discrepancy is smaller than read noise.
      sex <- site_means(chrom[i],cbind(sex_difference_square=z[,2]+alt[,2]-2*product))
      for (comparison in c("pair","sex_average")) {
        values <- if (comparison=="pair") z else combined
        b <- fixed_bound(chrom[i],values[,1],values[,2],scale[[endpoint]])
        result <- cbind(b,sex)
        summaries[[length(summaries)+1L]] <- result
        records[[length(records)+1L]] <- data.frame(meta,comparison,endpoint,sites=length(i),
                    windows=length(unique(windows[i])),t(result[1,]),row.names=NULL)
      }
    }
  }
  cat(id,length(records),"estimates so far\n")
}
detail <- bind_rows(records)
keys <- c("minimum","selection","comparison","endpoint","pair","screen")
summary <- combine_assignments(detail[keys],summaries)

# 3. Identify the failed positivity assumption including the omission.
# The revised analysis retains a negative estimate and does not use it
# as a denominator. The original stopped version has its own record.
issues <- bind_rows(lapply(seq_along(summaries),function(i) {
  z <- summaries[[i]]
  k <- which(z[,"signed_variance"]<=0)
  if (length(k)) data.frame(detail[i,keys],omit=k-1L,z[k,,drop=FALSE],row.names=NULL)
}))
print(issues)
print(filter(summary,minimum==3,selection=="main",comparison=="pair",
             metric %in% c("fixed_lower","raw_fixed_lower")))

# 4. If binomial subtraction overstates the read variance by 10%,
# add that fraction back to the corrected square and recalculate.
sensitivity <- detail %>% mutate(lambda=scale[endpoint],amount_subtracted=raw_second-second,
    lower_at_90_percent=fixed_lower-.10*lambda^2*amount_subtracted,
    shift_in_points=100*(lower_at_90_percent-fixed_lower)) %>%
    select(all_of(keys),lambda,amount_subtracted,fixed_lower,lower_at_90_percent,shift_in_points)
print(subset(sensitivity,minimum==3 & selection=="main" & comparison=="pair" & endpoint=="gap"))
write_precise(detail,file.path(review_folder,"sparse_screens.tsv.gz"))
write_precise(summary,file.path(review_folder,"sparse.tsv"))
write_precise(issues,file.path(review_folder,"sparse_conflicts.tsv"))
write_precise(sensitivity,file.path(review_folder,"noise_sensitivity.tsv"))
saveRDS(summaries,file.path(review_folder,"sparse_omissions.rds"))
saveRDS(members,file.path(review_folder,"sparse_sites.rds"))
cat(nrow(summary),"bounds and moment summaries in",review_folder,"\n")
