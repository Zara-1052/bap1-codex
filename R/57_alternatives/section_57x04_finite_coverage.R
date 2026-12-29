# 57_alternatives/section_57x04_finite_coverage.R
# Could one increasing transformation of amount keep strand differences constant?
# Unit: one strong-preference dyad with at least d observations on every tested side.
# Inputs: 57a integer calls, 57c scores, 57x01 assignments. No draws are simulated.
# Outputs: 57_alternatives/tables/bernstein{,_screens}.tsv.gz or .tsv,
# finite_sites.rds and bernstein_omissions.rds.
# Working directory: research/R
# Rscript 57_alternatives/section_57x04_finite_coverage.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/finite_depth.R")
em <- em_panel()
panel <- em$panel
window <- count_windows(panel)
chrom <- match(panel$chrom,autosomes)
scores <- readRDS(file.path(em_tables,"design.rds"))
draws <- c(5L,8L,12L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. In M1 use the held-out control and mutant together to decide
# coverage. Require at least eight reads in each of their four counts.
# Compute the probability of every possible draw, including no modified calls.
a <- assignments[1,]
strong <- abs(scores[,"A"])>=2
depth <- pmin(em$depth[,a$j,1],em$depth[,a$j,2],em$depth[,a$j+4,1],em$depth[,a$j+4,2])
i <- which(strong & screen_sites(panel,a$screen)$gain & depth>=8L)
direction <- sign(scores[i,"A"])
y <- oriented_calls(em$methylated,i,direction,a$j,a$j+4L)
n <- oriented_calls(em$depth,i,direction,a$j,a$j+4L)
distribution <- subsample_counts(y,n,8L)
print(head(data.frame(panel[i,1:3],modified=y[,1],total=n[,1],distribution[[1]]),4))
print(head(threshold_scores(distribution,FALSE)$control,4))

# 2. The monotone comparisons ask whether at least k of d draws
# are modified. The weighted version sets aside two draws to estimate
# intermediate methylation. The same four-side weight enters both groups.
# Threshold zero denotes the average over all thresholds, the identity.
link_estimates <- function(prob,proportion,ch,weighted) {
  result <- threshold_scores(prob,weighted)
  control <- result$control
  mutant <- result$mutant
  if (!weighted) {
    stopifnot(max(abs(rowMeans(control)-proportion[,1]+proportion[,2]))<1e-10,
              max(abs(rowMeans(mutant)-proportion[,3]+proportion[,4]))<1e-10)
  }
  d <- ncol(control)
  values <- lapply(0:d,function(k) {
    cg <- if (k==0) rowMeans(control) else control[,k]
    mg <- if (k==0) rowMeans(mutant) else mutant[,k]
    total <- em_sums(cbind(n=1,ctrl=cg,mut=mg,mass=result$mass),ch)
    stopifnot(min(total[,"mass"])>0)
    ctrl <- 100*total[,"ctrl"]/total[,"mass"]
    mut <- 100*total[,"mut"]/total[,"mass"]
    cbind(ctrl,mut,change=mut-ctrl,weight_fraction=total[,"mass"]/total[,"n"])
  })
  list(id=data.frame(weighted=as.integer(weighted),degree=d,threshold=0:d),values=values)
}

# 3. Only the eight-draw comparison also tests common support across
# all eight pools, stable sites and an orientation shifted by 21 bases.
fit_assignment <- function(id) {
  a <- assignments[id,]
  j <- a$j
  masks <- screen_sites(panel,a$screen)
  minimum <- pmin(em$depth[,j,1],em$depth[,j,2],em$depth[,j+4,1],em$depth[,j+4,2])
  selections <- summaries <- records <- list()
  for (d in draws) {
    cases <- data.frame(group="gain",orientation="strong_A",draws=d,support="pair")
    if (d==8L) cases <- bind_rows(cases,mutate(cases,support="all"),
                                 mutate(cases,group="stable"),mutate(cases,orientation="shift_A"))
    for (b in seq_len(nrow(cases))) {
      info <- cases[b,]
      value <- scores[,if (info$orientation=="shift_A") "shift_A" else "A"]
      eligible <- if (info$support=="all") em$min_depth>=d else minimum>=d
      rows <- which(masks[[info$group]] & abs(value)>=2 & eligible)
      stopifnot(length(rows)>300)
      side <- sign(value[rows])
      header <- data.frame(info,pair=a$pair,screen=a$screen)
      counts <- data.frame(sites=length(rows),windows=length(unique(window[rows])))
      selections[[length(selections)+1L]] <- list(id=header,counts=counts,rows=rows,side=side)
      y <- oriented_calls(em$methylated,rows,side,j,j+4L)
      n <- oriented_calls(em$depth,rows,side,j,j+4L)
      prob <- subsample_counts(y,n,d)
      for (weighted in c(FALSE,TRUE)) {
        z <- link_estimates(prob,y/n,chrom[rows],weighted)
        records[[length(records)+1L]] <- data.frame(header[rep(1,nrow(z$id)),],z$id,
               counts[rep(1,nrow(z$id)),],do.call(rbind,lapply(z$values,function(m) m[1,])),row.names=NULL)
        summaries <- c(summaries,z$values)
      }
    }
  }
  cat(id,length(selections),"selections and",length(summaries),"threshold tests\n")
  list(selections=selections,records=bind_rows(records),values=summaries)
}
runs <- parallel::mclapply(rownames(assignments),fit_assignment,mc.cores=workers)
bad <- which(!vapply(runs,is.list,TRUE))
if (length(bad)) stop(runs[[bad[1]]])
sites <- do.call(c,lapply(runs,"[[","selections"))
individual <- bind_rows(lapply(runs,"[[","records"))
results <- do.call(c,lapply(runs,"[[","values"))
keys <- c("group","orientation","draws","support","weighted","degree","threshold","pair","screen")
summary <- combine_assignments(individual[keys],results)
print(summary %>% filter(metric=="change",group=="gain",support=="pair",
           orientation=="strong_A",draws==8) %>% select(weighted,degree,threshold,value,chr_lo,chr_hi))
write_precise(individual,file.path(review_folder,"bernstein_screens.tsv.gz"))
write_precise(summary,file.path(review_folder,"bernstein.tsv"))
saveRDS(sites,file.path(review_folder,"finite_sites.rds"))
saveRDS(results,file.path(review_folder,"bernstein_omissions.rds"))
cat(nrow(summary),"probability and weight summaries saved in",review_folder,"\n")
