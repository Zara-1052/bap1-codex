# 57_alternatives/section_57x02_local_dilution.R
# Can one local change of scale describe both a strand gap and a between-site difference?
# Unit: a pair of sampled CpGs in the same 500 bp window, viewed from either endpoint.
# Inputs: 57a paired EM measurements, 57c design matrix and the control assignments in 57x01.
# Outputs: 57_alternatives/tables/local.tsv, local_screens.tsv.gz, local_pairs.rds and local_omissions.rds.
# Working directory: research/R
# Rscript 57_alternatives/section_57x02_local_dilution.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/adjacent_sites.R")
data <- em_panel()
p <- data$percent/100
panel <- data$panel
window <- count_windows(panel)
chrom <- match(panel$chrom,autosomes)
x <- readRDS(file.path(em_tables,"design.rds"))
depths <- c(1L,3L,5L)

# 1. First choose the observed pair order using the regional labels.
# In the first assignment the other control of the same batch is F1.
# The studied M1 control and mutant do not choose which side is higher.
a <- assignments[1,]
pairs <- directed_pairs(panel,screen_sites(panel,a$screen)$gain)
keep <- pmin(data$min_depth[pairs$i],data$min_depth[pairs$k])>=3
i <- pairs$i[keep]
k <- pairs$k[keep]
other_gap <- 100*(p[i,a$opp,1]-p[i,a$opp,2])
other_between <- 100*(rowMeans(p[i,a$opp,])-rowMeans(p[k,a$opp,]))
print(head(data.frame(panel[i,1:3],neighbor=panel$pos0[k],other_gap,other_between)))
cat("Directions before removing ties",length(i),"\n")

# 2. Resolve the two signs independently. If either is tied at nine
# decimals exclude the direction. A pair can supply two anchors. In
# the sequence comparison only the anchor needs a strong preference.
compare_neighbors <- function(pair,screen,group,minimum,separation,indices,assignment) {
  i <- indices$i
  k <- indices$k
  gap <- function(j) 100*(p[i,j,1]-p[i,j,2])
  between <- function(j) 100*(rowMeans(p[i,j,])-rowMeans(p[k,j,]))
  alt_gap <- sign(round(gap(assignment$opp),9))
  alt_mean <- sign(round(between(assignment$opp),9))
  directions <- list(other_sex=alt_gap)
  if (group=="gain" && separation=="all")
      directions$sequence <- sign(x[i,"A"])*(abs(x[i,"A"])>=2)
  stopifnot(all(window[i]==window[k]))
  lapply(names(directions),function(orientation) {
    g <- directions[[orientation]]
    use <- which(g!=0 & alt_mean!=0)
    stopifnot(length(use)>100L)
    d <- gap(assignment$j)[use]*g[use]
    e <- gap(assignment$j+4L)[use]*g[use]
    b <- between(assignment$j)[use]*alt_mean[use]
    h <- between(assignment$j+4L)[use]*alt_mean[use]
    z <- local_products(chrom[i[use]],d,e,b,h)
    values <- cbind(z,gap_ratio=z[,"gap_M"]/z[,"gap_C"],
                   neighbor_ratio=z[,"neighbor_M"]/z[,"neighbor_C"],
                   ratio_of_products=z[,"Mc_times_Cn"]/z[,"Cc_times_Mn"])
    ids <- data.frame(group,minimum,separation,orientation,pair,screen)
    support <- data.frame(after_depth=length(i)/2,directions=length(use),anchors=length(unique(i[use])),
        distinct_pairs=length(unique(pmin(i[use],k[use]))),windows=length(unique(window[i[use]])))
    selected <- cbind(anchor=i[use],neighbor=k[use],gap_sign=g[use],mean_sign=alt_mean[use])
    list(id=ids,support=support,values=values,selected=selected)
  })
}

# 3. Repeat at different depths and distances. A 10 bp pair cannot
# contribute to the 11–30 bp category. The full category includes both.
records <- list()
for (id in rownames(assignments)) {
  a <- assignments[id,]
  for (group in c("gain","loss")) {
    neighbors <- directed_pairs(panel,screen_sites(panel,a$screen)[[group]])
    d <- neighbors$separation
    strata <- list(all=rep(TRUE,length(d)),"2_10"=d<=10,"11_30"=d>10 & d<=30,
                   "31_100"=d>30 & d<=100,"101_499"=d>100)
    for (limit in depths) for (name in names(strata)) {
      if (name!="all" && (group!="gain" || limit!=3L)) next
      covered <- data$min_depth[neighbors$i]>=limit & data$min_depth[neighbors$k]>=limit
      use <- neighbors[strata[[name]] & covered,]
      results <- compare_neighbors(a$pair,a$screen,group,limit,name,use,a)
      for (z in results) {
        z$support$adjacent_pairs <- length(d)/2
        records[[length(records)+1L]] <- z
      }
    }
  }
}
keys <- bind_rows(lapply(records,"[[","id"))
values <- lapply(records,"[[","values")
counts <- bind_rows(lapply(records,"[[","support"))
screen_table <- cbind(keys,counts,do.call(rbind,lapply(values,function(v) v[1,])))
summary <- combine_assignments(keys,values)
print(filter(summary,group=="gain",minimum==3,separation=="all",orientation=="other_sex"))
write_precise(screen_table,file.path(review_folder,"local_screens.tsv.gz"))
write_precise(summary,file.path(review_folder,"local.tsv"))
saveRDS(lapply(records,"[[","selected"),file.path(review_folder,"local_pairs.rds"))
saveRDS(values,file.path(review_folder,"local_omissions.rds"))
cat(nrow(summary),"local comparisons saved in",review_folder,"\n")
