# From research/R in mariner_env   Rscript verification/rna/check_61ad.R
source("verification/rna/state_tables.R")
source("61_state_mixture/states.R")
suppressPackageStartupMessages(library(Matrix))
cells <- read61("cell_contributions_model.tsv.gz")
metadata <- read61("cell_profiles.tsv")
profiles <- read61("cell_profiles.rds")
where <- which(cells$state %in% c("P04diff","P07diff","P14diff"))
anchor <- read61("anchor_order.tsv")$order+1L
sparse <- read61("differentiating.rds")
quarters <- read61("pseudotime.tsv")
fine <- read61("fine.rds")
assigned <- read61("quarter_cells.tsv.gz")
checks <- list(check61("cell_profiles.tsv"),check61("anchor_counts.tsv"))
for (part in c("diff_indptr.i4","diff_row.i4","diff_values.u1")) {
  actual <- switch(part,diff_indptr.i4=sparse@p,diff_row.i4=sparse@i,diff_values.u1=sparse@x)
  size <- if (endsWith(part,"u1")) 1L else 4L
  original <- readBin(file.path(stored_profiles,part),integer(),length(actual),size=size,
                      endian="little",signed=(size!=1L))
  stopifnot(length(original)==length(actual),all(actual==original))
  cat(part,length(actual),"identical entries\n")
}

# The retained differentiating matrix also permits an independent P14
# quarter check that was impossible from the full-state count margins alone.
for (j in which(quarters$level=="P14diff")) {
  ids <- assigned$Cell[assigned$id==quarters$key_id[j] & assigned$quarter==quarters$quarter[j]]
  found <- match(ids,cells$Cell[where])
  stopifnot(!anyNA(found),length(found)==quarters$n[j])
  reconstructed <- Matrix::rowSums(sparse[,found,drop=FALSE])
  label <- paste(quarters$key_id[j],quarters$quarter[j])
  checks[[label]] <- check61(label,data.frame(value=reconstructed),data.frame(value=fine[anchor,j]))
}
write_checks(do.call(rbind,checks),"verification/rna/61ad.tsv")

# Track actually regenerated profile entries separately from copied values.
source <- file(file.path(stored_profiles,"cell_profiles.f8"),open="rb")
totals <- list()
available <- file.exists(file.path(atlas_files,"Mouse_Cereb_ATAC_CREs_SE.rds"))
for (j in seq_len(nrow(metadata))) {
  baseline <- readBin(source,numeric(),nrow(profiles),size=8L,endian="little")
  renewed <- rep(available,nrow(profiles))
  if (metadata$level[j] %in% c("P04diff","P07diff","P14diff")) renewed[anchor] <- TRUE
  delta <- abs(profiles[,j]-baseline)
  totals[[j]] <- data.frame(metadata[j,c("key_id","rule")],reconstructed=sum(renewed),supplied=sum(!renewed),
    unequal=sum(delta>0),max_abs=max(delta),largest=if (max(delta)>0) which.max(delta)-1L else NA_integer_,
    outside=sum(delta>1e-12+1e-12*abs(baseline)))
}
close(source)
totals <- do.call(rbind,totals)
write.table(totals,"verification/rna/61ad_profiles.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(colSums(totals[c("reconstructed","supplied","unequal","outside")]))
stopifnot(sum(totals$outside)==0L)
