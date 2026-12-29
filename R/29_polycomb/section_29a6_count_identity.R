# 29_polycomb/section_29a6_count_identity.R
# Which plotting tracks resemble the independent paired-end coverage?
# Unit    A sample-track comparison over the eligible H2AK119ub summit cohort.
# Inputs  29c11 local midpoint counts, 29c09 library labels, 03b local 4 kb signals.
# Outputs 29_polycomb/tables/bam/ individual correlations, earlier two-library release and best matches.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a6_count_identity.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/bam"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
coding <- "29_coding/tables"
windows <- fread(file.path(coding,"count_sites.tsv.gz"))
library_key <- fread(file.path(coding,"libraries.tsv"))
local <- as.data.table(read_panel("ub","local"))
assays <- c(early="me3",adult="me3",ring="ring",me1="k27me1",ac="ac",k4="k4",ub="ub")

# 29a6.1  Align the same windows in all signal files ----
# The first 40,562 rows are the eligible assay sites. Reindex by
# original row rather than assuming every measured peak qualified.
take <- which(startsWith(windows$landmark,"ub_"))
i <- match(windows$landmark[take],paste0("ub_",local$row))
stopifnot(!anyNA(i),all(local$center[i]==windows$center[take]),!anyDuplicated(i))
print(head(windows[take,.(landmark,chrom,center)]))

# 29a6.2  Compare counts against every control and mutant plot ----
# A high correlation can reflect a shared peak profile. Track the
# whole matrix so disagreements between names remain inspectable.
# Keep the original binary32 transform of the plotted column.
np <- reticulate::import("numpy",convert=FALSE)
plot_log <- function(x) as.numeric(reticulate::py_to_r(np$log1p(np$asarray(x,dtype="float32"))))
profiles <- list()
for (panel in names(assays)) {
  mark <- assays[[panel]]
  age <- if (panel=="early") "P12" else "adult"
  tracks <- c(primary_tracks(mark,"ctrl",age),primary_tracks(mark,"mut",age))
  s <- library_key[assay==panel][order(rep,condition)]
  if (!length(tracks)) next
  values <- as.matrix(local[i,..tracks])
  observed <- vapply(s$key,function(id) {
    r <- readRDS(file.path(coding,"counts",paste0(id,".rds")))
    stopifnot(identical(r$sample$key,id))
    r$values$sites[take,"map30_local"]
  },integer(length(take)))
  rho <- cor(observed,values,method="spearman")
  log_r <- cor(log1p(observed),apply(values,2L,plot_log))
  index <- which(matrix(TRUE,nrow(s),length(tracks)),arr.ind=TRUE)
  r <- index[,1L]
  c <- index[,2L]
  comparison <- data.table(label=s$label[r],expected=s$condition[r],role=s$role[r],
        track=tracks[c],rho=rho[index],log_pearson=log_r[index])
  comparison[,key:=s$key[r]]
  profiles[[panel]] <- comparison
  print(comparison[order(-rho),.SD[1L],by=key][,.(key,track,rho)])
}
result <- rbindlist(profiles,idcol="assay")
best <- result[order(-rho),.SD[1L],by=key]
partial <- result[assay=="adult" & label %in% c("H3K27me3LateCtrl1","H3K27me3LateMut1")]
write_precise(result,file.path(out,"fragment_identity.tsv"))
write_precise(best,file.path(out,"best_identity.tsv"))
write_precise(partial[,!"assay"],file.path(out,"fragment_identity_adult_partial.tsv"))
cat("Saved complete and initial pair comparisons in",out,"\n")
