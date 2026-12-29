# 38_gene_contacts/section_38v1_equal_distance.R
# Does the adult DNA change follow stronger contacts or the same gene?
# Unit  a control-map focal bin and two equidistant 5 kb partners
# Inputs  38c DNA grid, 38n2 control contact scores at two ages
# Outputs  tables/synthesis/control_{coordinates,sets}.rds and
#          control_{agreement,boundaries}.tsv
# Working directory  research/R
# Rscript 38_gene_contacts/section_38v1_equal_distance.R

source("38_gene_contacts/ordered_partners.R")
folder <- "38_gene_contacts/tables"
out <- file.path(folder,"synthesis")
dir.create(out,showWarnings=FALSE)
grid <- readRDS(file.path(folder,"grid.rds"))
triplets <- readRDS(file.path(folder,"triples.rds"))
keys <- c("chrom","center","same","other","focal","partner")
tags <- c("center","same","other")
bin_width <- 5000L

# 38v1.1  Assign the three exact positions before calculating any effect ---
# Partner coordinates in the source are zero-based bin numbers. The
# map lookup uses the corresponding mm10 bin start on the same chromosome.
stopifnot(!anyDuplicated(grid,by=c("chrom","start")), min(grid$n)>=10L,
          all(triplets$same+triplets$other==2L*triplets$center))
locate <- function(arm) {
    requested <- data.table(chrom=triplets$chrom,start=triplets[[arm]]*bin_width)
    i <- grid[requested,on=.(chrom,start),which=TRUE]
    if (anyNA(i)) {print(requested[which(is.na(i))[1]]);stop("No matching DNA bin")}
    i
}
index <- vapply(tags,locate,integer(nrow(triplets)))
stopifnot(all(grid$gene[index[,"center"]]==triplets$focal),
          all(grid$gene[index[,"same"]]==triplets$focal),
          all(grid$gene[index[,"other"]]==triplets$partner), all(triplets$focal!=triplets$partner))
coordinates <- triplets[, ..keys]
coordinates[, row := .I]
coordinates[, distance_bp := abs(center-same)*bin_width]
dna <- bin_chemistry(grid)
changes <- lapply(dna[c("F","T")],adult_batches)
stopifnot(all(is.finite(changes$F)))
print(coordinates[1])
print(cbind(grid[index[1,],.(chrom,start,gene,n)], as.data.table(changes$F[index[1,],])))
saveRDS(list(triplets=coordinates,index=index,changes=changes),file.path(out,"control_coordinates.rds"))

# 38v1.2  Compare the two contact sums directly ----------------------------
# There are three Hi-C libraries on each side, so comparison of sums
# is equivalent to comparison of means. A preference need not hold in
# every library individually. The ranges run from other to same gene.
early <- map_totals(triplets,"P13","ctrl")
adult <- map_totals(triplets,"adult","ctrl")
x <- early$same
y <- early$other
breaks <- c(.5, 1/1.5, 1, 1.5, 2)
boundaries <- rbindlist(lapply(breaks,function(k) {
    data.table(other_over_same=k, ties=sum(y==k*x), minimum_margin=min(abs(y-k*x)))
}))
print(boundaries)
category <- fcase(y>=2*x,0L, y>=1.5*x,1L, y>x,2L, x<1.5*y,3L, x<2*y,4L, default=5L)
choices <- list(all=rep(TRUE,length(x)),same=x>y,other=y>x,
    both_other=y>x & adult$other>adult$same,P13_other15=y>1.5*x,
    both_other15=y>1.5*x & adult$other>1.5*adult$same)
for (j in 0:5) choices[[paste0("range",j)]] <- category==j
stopifnot(all(rowSums(as.data.frame(choices[paste0("range",0:5)]))==1L))
print(table(category))
write_precise(boundaries,file.path(out,"control_boundaries.tsv"))
saveRDS(choices,file.path(out,"control_sets.rds"))

# 38v1.3  Cross DNA batches before comparing the two partners --------------
# One DNA batch supplies the focal change, the other supplies both
# partner changes. First inspect a control choice favoring the other gene
# at both ages. Rerank independently after each subset is defined.
take <- choices$both_other15
example <- measure_partners(index[take,],triplets$focal[take],changes$F)
print(example)
summary <- list()
for (group in names(choices)) {
    take <- choices[[group]]
    for (mark in names(changes)) {
        estimates <- measure_partners(index[take,],triplets$focal[take],changes[[mark]])
        summary[[paste(group,mark)]] <- cbind(data.table(group,target=mark,
            rows=sum(take),genes=uniqueN(triplets$focal[take]),assignment=rownames(estimates)),as.data.table(estimates))
    }
}
results <- rbindlist(summary)
print(results[assignment=="pooled",.(group,target,rows,genes,rho_gap,closer)])
write_precise(results,file.path(out,"control_agreement.tsv"))
cat("Saved exact memberships and both directions of every comparison in",out,"\n")
