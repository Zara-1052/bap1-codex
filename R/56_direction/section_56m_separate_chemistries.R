# 56_direction/section_56m_separate_chemistries.R
# Does the T gap come from hydroxymethylation, methylation or both?
# Unit: an oriented CpG in a mouse with both WGBS and TAB, optionally shared with nanopore.
# Inputs: 56h counts and 53d scores. T and H use assay-specific denominators.
# Outputs: 56_direction/tables/channel_sums.tsv.gz and channel_sites.rds.
# Working directory: research/R
# Rscript 56_direction/section_56m_separate_chemistries.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/chemical_channels.R")
panel <- paired_panel()
wgbs <- study_animals(panel,"WGBS")
tab <- study_animals(panel,"TAB")
nano <- paired_calls("nano")
nano_total <- nano_percent(nano,"T")
nano_h <- nano_percent(nano,"H")
classes <- sequence_groups(panel)[channel_rules]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(identical(wgbs$eligible,tab$eligible),
          !any((nano_total-nano_h)[panel$nano_main,,]< -1e-7))

# 1. Total modification T and 5hmC H in He come from different
# reactions. Even at a common coordinate H can exceed T. Retain the
# signed residual and count these cases instead of truncating at zero.
low <- pmin(minimum_count(wgbs$depth),minimum_count(tab$depth))
base <- panel$exact & low>=1
higher <- which(base & classes$both$keep & tab$rate[,1,1]>wgbs$rate[,1,1]+1e-10)
print(head(data.frame(chrom=panel$chrom[higher],pos=panel$pos[higher],
     T=100*wgbs$rate[higher,1,1],H=100*tab$rate[higher,1,1],
     n_T=wgbs$depth[higher,1,1],n_H=tab$depth[higher,1,1])))
cat(length(higher),"such plus-strand cases in the first young mouse\n")

# 2. Require both assays on both strands in every He mouse. The
# narrower subset additionally requires the two nanopore mice and at
# least two well-covered CpGs in their original window.
supports <- list(primary=base,common_nano=base & panel$nano_main,
           high=base & low>=3,common_deep=base & low>=3 & panel$nano_main)
measure_class <- function(class_name) {
  rule <- classes[[class_name]]
  selected <- summaries <- list()
  for (support in names(supports)) {
    if (!class_name %in% c("both","opposed") && !support %in% c("primary","common_nano")) next
    i <- which(supports[[support]] & rule$keep)
    flip <- rule$sign[i]<0
    selected[[paste(support,class_name)]] <- list(i=i,flip=flip)
    mice <- lapply(1:4,function(j) animal_channels(100*wgbs$rate[i,j,],100*tab$rate[i,j,],
                                                    wgbs$depth[i,j,],tab$depth[i,j,],flip))
    if (startsWith(support,"common")) for (j in 1:2)
       mice[[4+j]] <- animal_channels(nano_total[i,j,],nano_h[i,j,],nano$n[i,j,],nano$n[i,j,],flip)
    for (j in seq_along(mice)) colnames(mice[[j]]) <- paste(channel_mice[j],colnames(mice[[j]]),sep="_")
    all <- do.call(cbind,mice)
    # Keep all 19 rows. A chromosome without observations contributes
    # zero, whereas a mouse outside this comparison remains missing.
    for (screen in age_screens) for (group in channel_groups) {
      use <- which(panel_mask(panel,group,screen)[i])
      ch <- panel$chrom[i[use]]
      block <- all[use,,drop=FALSE]
      sums <- matrix(0,19L,ncol(block),dimnames=list(NULL,colnames(block)))
      if (length(use)) {
        total <- rowsum(block,ch)
        sums[as.integer(rownames(total)),] <- total
      }
      stopifnot(max(abs(colSums(sums)-colSums(block)))<1e-7)
      summaries[[length(summaries)+1L]] <- data.frame(support,class_name,group,screen,
                 chrom=autosomes,n=tabulate(ch,19L),sums,check.names=FALSE)
    }
    cat(class_name,support,length(i),"common sites\n")
  }
  list(data=bind_rows(summaries),sites=selected)
}
measurements <- parallel::mclapply(names(classes),measure_class,mc.cores=workers)
bad <- which(!vapply(measurements,is.list,TRUE))
if (length(bad)) stop(measurements[[bad[1]]])
table <- bind_rows(lapply(measurements,"[[","data"))
sites <- do.call(c,lapply(measurements,"[[","sites"))
print(head(table[,c(channel_keys,"screen","chrom","n","W7_1_H_above_T_favored","N8_1_H_above_T_favored")]))
write_precise(table,file.path(direction_tables,"channel_sums.tsv.gz"))
saveRDS(sites,file.path(direction_tables,"channel_sites.rds"))
cat(nrow(table),"chromosome sums in",direction_tables,"\n")
