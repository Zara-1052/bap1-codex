# 29_takei/section_29t01a_alignment_checks.R
# Where do the authors' region labels, coordinates and cell labels disagree?
# Unit is a probe location, cell or input label before any response analysis.
# Inputs are the original cell, annotation, median, edge and fraction files.
# Outputs are tables/probe_preview.tsv, roster_preview.tsv and table_alignment.tsv.
# Working directory is research/R
# Rscript 29_takei/section_29t01a_alignment_checks.R

library(data.table)
source("29_takei/spatial_inputs.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
out <- "29_takei/tables"
bins <- readRDS(file.path(out,"bins.rds"))
cell <- takei_csv(file.path(study,"clustering.csv"))
annotation <- takei_csv(file.path(study,"annotation.csv"))
label <- "200kb name"

# 29t01a.1  Test coordinate assumptions before relying on a 200 kb label ----
columns <- c("name","200kb name","100kb name","paint","200kb bin")
print(annotation[,lapply(.SD,uniqueN),.SDcols=columns])
print(annotation[, .N,by=.(width=end-start)])
print(annotation[,.N,by=label][,.(regions=.N),by=N][order(N)])
bad <- annotation[start%/%200000L!=get("200kb bin")]
cat("Inconsistent floor assignments",nrow(bad),"\n")
if (nrow(bad)) print(head(bad))
bounds <- annotation[,.(start=min(start),stop=max(end)),by=chrom]
write_precise(bounds,file.path(out,"probe_preview.tsv"))
print(bounds)
print(bins[, .(start_conflict=sum(source_start!=observed_start),
               end_conflict=sum(source_end!=observed_end),regions=.N),by=n_loci])
print(head(bins[source_start!=observed_start | source_end!=observed_end],4L))
print(cell[,.(n=.N,fields=uniqueN(fov)),by=.(rep,doublet)])
print(cell[,.(fields=paste(sort(unique(fov)),collapse=",")),by=rep])
roster <- cell[, .(n=.N),by=.(leiden,doublet,rep)]
write_precise(roster,file.path(out,"roster_preview.tsv"))
cat("Duplicate full cell keys",sum(duplicated(cell,by=identity_fields)),"\n")

# 29t01a.2  Compare file order before aligning by name ----
summary <- rbindlist(lapply(names(ensemble),function(cluster) {
  name <- tolower(ensemble[[cluster]])
  z <- takei_csv(file.path(study,paste0("leiden_",cluster,".csv")))
  f <- takei_csv(file.path(study,paste0(name,".csv")))
  e <- takei_csv(file.path(study,paste0("edge_",name,".csv")))
  extra <- setdiff(f[[label]],z[[label]])
  absent <- setdiff(z[[label]],f[[label]])
  if (cluster==names(ensemble)[1L]) {
    print(names(z))
    print(colSums(is.na(z))[colSums(is.na(z))>0L])
  }
  cat(name,"examples of fraction-only labels",head(extra,5L),"median-only",head(absent,5L),"\n")
  data.table(cell_type=ensemble[[cluster]],median_rows=nrow(z),distinct_labels=uniqueN(z[[label]]),
             label_order=identical(z[[label]],bins$bin_id),fraction_rows=nrow(f),edge_rows=nrow(e),
             fraction_only=length(extra),median_only=length(absent),same_edge_order=identical(e[[label]],z[[label]]),
             same_edge_start=identical(e$start,z$start),start_mismatches=sum(z$start!=bins$source_start),
             missing_trans=sum(is.na(z$trans_score)))
}))
print(summary)
write_precise(summary,file.path(out,"table_alignment.tsv"))
cat("Saved original input diagnostics in",out,"\n")

