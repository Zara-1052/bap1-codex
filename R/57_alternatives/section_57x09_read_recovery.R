# 57_alternatives/section_57x09_read_recovery.R
# Would changing the recovery of only modified or only unmodified reads fit the depth shift?
# Unit: a strong-preference CpG in a normally gaining region and a matched adult pair.
# Inputs: 57a strand counts, 57c signed scores and 57x01 opposite-sex assignments.
# Outputs: 57_alternatives/tables/recovery.tsv, recovery_screens.tsv.gz, recovery_omissions.rds
# and recovery_sites.rds including exclusions and the observed population.
# Working directory: research/R
# Rscript 57_alternatives/section_57x09_read_recovery.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/recovery_products.R")
em <- em_panel()
x <- readRDS(file.path(em_tables,"design.rds"))
scores <- list(strong_A=x[,"A"],shift_A=x[,"shift_A"])
chrom <- match(em$panel$chrom,autosomes)
window <- count_windows(em$panel)
p <- em$percent/100
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Display the read-state discrepancy before any averaging. The two
# depth products compare how the affected side was recovered relative
# to its partner between the two genotypes.
a <- assignments[1,]
rows <- readRDS(file.path(review_folder,"selected.rds"))[[1]]
side <- sign(scores$strong_A[rows])
n <- oriented_calls(em$depth,rows,side,a$j,a$j+4L)
rate <- oriented_calls(p,rows,side,a$j,a$j+4L)
terms <- recovery_terms(rate,n[,2]*n[,3],n[,1]*n[,4])
print(head(data.frame(em$panel[rows,1:3],n,terms[,1:5])))
print(recovery_summary(chrom[rows],terms)[1,])

# 2. For the Poisson check estimate local coverage from the opposite
# sex in the test batch. Normalize by the median across sites and both
# strands in each library. The floor limits the influence of low depth.
measure_pair <- function(id) {
  a <- assignments[id,]
  j <- a$j
  control <- em$depth[,a$opp,]
  mutant <- em$depth[,a$opp+4L,]
  proxy <- (rowMeans(control/median(control))+rowMeans(mutant/median(mutant)))/2
  weight <- pmax(proxy,.75)
  adequate <- proxy>=.5 & proxy<=2 & pmin(control[,1],control[,2],mutant[,1],mutant[,2])>=3
  support <- list(all3=em$min_depth>=3,all1=em$min_depth>=1,
        excluded=!chrom %in% c(6,8,14) & em$min_depth>=3,
        poisson_other=adequate,poisson_all=rep(TRUE,length(chrom)))
  normal <- screen_sites(em$panel,a$screen)$gain
  records <- summaries <- members <- list()
  for (orientation in names(scores)) {
    score <- scores[[orientation]]
    group <- normal & abs(score)>=2
    for (name in names(support)) {
      if (orientation=="shift_A" && name!="all3") next
      eligible <- which(group & support[[name]])
      valid <- em$depth[eligible,c(j,j+4L),]
      use <- pmin(valid[,1,1],valid[,1,2],valid[,2,1],valid[,2,2])>0
      i <- eligible[use]
      poisson <- startsWith(name,"poisson")
      stopifnot(poisson || all(use))

      # 3. Test both choices of genotype and affected side. In the
      # Poisson version a missing strand gives zero product. A repeated
      # depth n contributes n(n-1) to the combined product.
      for (sample in c("mutant","control")) for (affected in c("favored","other")) {
        order <- c(j,j+4L)
        if (sample=="control") order <- rev(order)
        direction <- if (affected=="favored") sign(score[i]) else -sign(score[i])
        depth <- oriented_calls(em$depth,i,direction,order[1],order[2])
        fraction <- oriented_calls(p,i,direction,order[1],order[2])
        common <- if (poisson) Reduce("*",as.data.frame(depth))/weight[i]^6 else 1
        first <- common*(depth[,2]-poisson)*(depth[,3]-poisson)
        second <- common*(depth[,1]-poisson)*(depth[,4]-poisson)
        products <- recovery_terms(fraction,first,second)
        summary <- recovery_summary(chrom[i],products)
        key <- data.frame(orientation,affected,sample,support=name,pair=a$pair,screen=a$screen)
        records[[length(records)+1L]] <- data.frame(key,eligible=length(eligible),observed=length(i),
           windows=length(unique(window[eligible])),largest_weight=max(products[,"norm"])/sum(products[,"norm"]),
           t(summary[1,]),row.names=NULL)
        summaries[[length(summaries)+1L]] <- summary
        members[[length(members)+1L]] <- list(i=i,side=direction<0,missing=eligible[!use])
      }
    }
  }
  list(rows=bind_rows(records),values=summaries,members=members)
}
fits <- parallel::mclapply(rownames(assignments),measure_pair,mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop(fits[[bad[1]]])
rows <- bind_rows(lapply(fits,"[[","rows"))
values <- do.call(c,lapply(fits,"[[","values"))
members <- do.call(c,lapply(fits,"[[","members"))
keys <- c("orientation","affected","sample","support","pair","screen")
summary <- combine_assignments(rows[keys],values)
print(summary %>% filter(orientation=="strong_A",affected=="favored",sample=="mutant",support=="all3") %>%
             select(metric,value,chr_lo,chr_hi,M1,M2,F1,F2))
write_precise(summary,file.path(review_folder,"recovery.tsv"))
write_precise(rows,file.path(review_folder,"recovery_screens.tsv.gz"))
saveRDS(members,file.path(review_folder,"recovery_sites.rds"))
saveRDS(values,file.path(review_folder,"recovery_omissions.rds"))
cat(nrow(rows),"depth comparisons and",nrow(summary),"estimates saved in",review_folder,"\n")
