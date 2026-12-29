# 97_contact_discussion/section_97d03_partner_choices.R
# Does adult DNA change track the gene when P13 Hi-C favors another partner?
# Slide 9 and HTML 19. Unit is a focal 5 kb bin and two equidistant partners.
# Inputs from 38n, 38v and 39f are control and common map scores, DNA
# indices, batch contrasts and matched-gene omission estimates.
# Outputs under 97_contact_discussion/tables are partner_ids.rds,
# partner_ranks.tsv, partner_example.tsv and matched_partners.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d03_partner_choices.R

source("38_gene_contacts/ordered_partners.R")
source("38_gene_contacts/contact_statistics.R")
tables <- "97_contact_discussion/tables"
input <- "38_gene_contacts/tables"
control <- readRDS(file.path(input,"synthesis/control_coordinates.rds"))
early <- readRDS(file.path(input,"triples.rds"))
all_maps <- readRDS(file.path(input,"shared_grid.rds"))
matched <- readRDS("39_contact_reviews/tables/reranked_omissions.rds")$strong_lag
keys <- c("chrom","center","same","other","focal","partner")
threshold <- 1.5
triplets <- control$triplets

# 1. Preserve zero-based 5 kb bin numbers. A comparison crosses the
# focal and partner DNA batches, always comparing positions on the same
# chromosome. One, two and three below index center, same gene and other.
for(field in keys) {
  if(any(early[[field]]!=triplets[[field]])) stop("Control map order changed at ",field)
  if(any(all_maps[[field]]!=triplets[[field]][all_maps$id+1L])) stop("Shared map key changed at ",field)
}
stopifnot(all(triplets$same+triplets$other==2*triplets$center),
          all(triplets$focal!=triplets$partner))
score <- map_totals(early,"P13","ctrl")
other <- which(score$other>score$same)
i <- other[1]
print(triplets[i])
print(score[i]/3)
index <- control$index[i, ]
example <- data.table(chrom=triplets$chrom[i],arm=c("focal","same","other"),
                      start=5000*unlist(triplets[i,.(center,same,other)]),
                      F_1=control$changes$F[index,1],F_2=control$changes$F[index,2],
                      T_1=control$changes$T[index,1],T_2=control$changes$T[index,2])
print(example)
write_precise(example,file.path(tables,"partner_example.tsv"))

# 2. The six ranges in the graph form a partition. The displayed
# correlations pool the first three ranges, recomputing the ranks.
# Averaging three plotted gaps would change the estimand.
band <- fcase(score$other>=2*score$same,0L,score$other>=1.5*score$same,1L,
              score$other>score$same,2L,score$same<1.5*score$other,3L,
              score$same<2*score$other,4L,default=5L)
sets <- setNames(lapply(0:5,function(k) which(band==k)),paste0("range",0:5))
stopifnot(identical(which(band<3),other))
sets$other <- other

# 3. The stricter subset requires positions usable in all twelve maps.
# Use the three-library means in each of four age and genotype groups.
# The other-gene choice must exceed 1.5-fold in every group mean.
passed <- list()
for(age in c("P13","adult")) for(group in c("ctrl","mut")) {
  means <- map_totals(all_maps,age,group)
  passed[[paste(age,group)]] <- means$other>threshold*means$same
}
sets$all_four <- all_maps$id[Reduce("&",passed)]+1L
saveRDS(sets,file.path(tables,"partner_ids.rds"))
print(vapply(sets,length,0L))

# 4. Each focal gene contributes weight one. Tied rank values share the
# midpoint of their combined weight. Give half credit when the absolute
# errors tie. Average both assignments of adult batch to the focal bin.
compare_partners <- function(rows,target) {
  index <- control$index[rows, ]
  ids <- triplets$focal[rows]
  ranks <- measure_partners(index,ids,control$changes[[target]])
  data.table(target,rows=length(rows),genes=uniqueN(ids),assignment=rownames(ranks),
             ranks,percent_closer=100*ranks[,"closer"])
}
print(compare_partners(other,"F"))
ranks <- rbindlist(lapply(sets,function(rows)
  rbind(compare_partners(rows,"F"),compare_partners(rows,"T"))),idcol="group")
print(ranks[group %in% c("other","all_four") & assignment=="pooled"])
write_precise(ranks,file.path(tables,"partner_ranks.tsv"))

# 5. The matched study allows the preferred side to switch. It fixes
# the two genes and distance, with no requirement that the focal bin be
# identical. Compare the gaps within each same chromosome omission.
contrast <- function(y) y$F-y$T
difference <- list(F=matched$same$F-matched$other$F,T=matched$same$T-matched$other$T,
                   FminusT=contrast(matched$same)-contrast(matched$other))
limits <- rbindlist(lapply(c(matched[c("same","other")],list(difference=difference)),function(x) {
  v <- sapply(x[c("F","T","FminusT")],genomic_interval)
  data.table(target=colnames(v),estimate=v[1, ],lower=v[2, ],upper=v[3, ])
}),idcol="favored")
print(limits[favored=="difference"])
write_precise(limits,file.path(tables,"matched_partners.tsv"))
cat("Saved P13 preference groups and the stricter assignments in",tables,"\n")
