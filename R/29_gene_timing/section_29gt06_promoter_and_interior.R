# 29_gene_timing/section_29gt06_promoter_and_interior.R
# Which genes support a separate comparison at the summit, promoter and interior?
# Unit    one expressed gene with a chosen gain summit and up to four chromatin profiles
# Inputs  29gt02 genes, 29c07 promoter eligibility, 03b panels, 29b9 disjoint means and 29gt05 additional pair
# Outputs 29_gene_timing/tables/ gene_location_sites.tsv.gz, position_profiles.rds and excluded genes
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt06_promoter_and_interior.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/gene_positions.R")
out <- gene_root
inputs <- gene_age_input()
eligible <- inputs$sites$baseMean>=100
d <- inputs$sites[eligible]
counts <- inputs$counts[eligible,]
positions <- fread("29_coding/tables/promoter_eligibility.tsv.gz")
local <- as.data.table(read_panel("ub","local"))
tss <- as.data.table(read_panel("genes","tss"))
whole <- as.data.table(read_panel("genes","body"))
interior <- readRDS("29_polycomb/tables/interior/interior.rds")[definition=="disjoint"]
extra <- as.data.table(tsv_decimal(file.path(out,"gene_interiors_k36_9g.tsv.gz")))
tracks <- unlist(gene_tracks,use.names=FALSE)

# 29gt06.1  Align all four assays before filtering by availability ----
# The control and mutant signals use the same coordinates. A
# promoter overlapping the selected summit cannot measure a
# separate response. Five disjoint 1 kb tiles are needed inside.
stopifnot(identical(positions$landmark,d$landmark),identical(positions$id10,d$id10),
          !anyDuplicated(d$ensembl),!anyDuplicated(tss$ensembl),!anyDuplicated(whole$ensembl),
          !anyDuplicated(interior$ensembl),!anyDuplicated(extra$ensembl))
local <- local[match(d$row,row)]
tss <- tss[match(d$ensembl,ensembl)]
whole <- whole[match(d$ensembl,ensembl)]
interior <- interior[match(d$ensembl,ensembl)]
extra <- extra[match(d$ensembl,ensembl)]
stopifnot(identical(d$chrom,local$chrom),all(local$start==d$center-2000L),
          identical(d$chrom,tss$chrom),all(tss$end-tss$start==2000L),identical(d$id25,tss$gene_id),
          identical(d$chrom,whole$chrom),identical(positions$tss25,tss$tss),
          all(!positions$promoter_ok | tss$start>=local$end | tss$end<=local$start),
          isTRUE(all.equal(interior$tiles,extra$tiles)),isTRUE(all.equal(interior$tiles,positions$interior_tiles)))
missing <- setdiff(k36_ids,names(interior))
stopifnot(identical(missing,k36_ids[c(4L,10L)]))
interior[,(missing):=extra[,missing,with=FALSE]]
panels <- list(local=local,tss=tss,interior=interior,whole=whole)
profiles <- lapply(panels,function(q) {
  y <- as.matrix(q[,..tracks])
  rownames(y) <- d$landmark
  y
})
masks <- list(local=rep(TRUE,nrow(d)),tss=positions$promoter_ok,interior=positions$interior_ok,
              whole=positions$body_ok)
fields <- c("tss25","promoter_ok","interior_ok","body_ok","interior_tiles")
d[,(fields):=positions[,fields,with=FALSE]]
common <- masks$tss & masks$interior
print(vapply(masks,sum,0))
cat(sum(common),"genes contribute to the same three locations\n")
write_precise(d[!common,.(landmark,ensembl,name,tss25,promoter_ok,interior_tiles,interior_ok)],
              file.path(out,"incomplete_locations.tsv"))

# 29gt06.2  Expose individual adjustment signals by region ----
# Only early control nuclear RNA sets the initial expression value.
# Adult chromatin starts and changes are means on log2(1 + signal).
# For K36me2 the six-pair mean can differ from the older five-pair
# summary stored for this same summit.
early <- inputs$meta$stage=="p12" & inputs$meta$condition=="ctrl"
d[,early_start:=ordered_mean(signal_log(counts[,early]))]
for (area in c("local","tss","interior")) for (mark in change_marks) {
  y <- signal_log(profiles[[area]][,gene_tracks$adult[[mark]]])
  n <- ncol(y)%/%2L
  control <- y[,seq_len(n)]
  mutant <- y[,n+seq_len(n)]
  covariates <- paste(area,mark,c("start","change"),sep="_")
  d[,(covariates):=list(ordered_mean(control),ordered_mean(mutant-control))]
}
labels <- c("landmark","chrom","center","id10","id25","name","ensembl","tss25","promoter_ok",
            "interior_ok","body_ok","interior_tiles","early_start")
columns <- unique(c(labels,grep("^(tss_|local_|interior_)",names(d),value=TRUE)))
print(d[1:4,.(name,center,tss25,interior_tiles,local_me3_change,tss_me3_change,interior_me3_change)])
write_precise(d[,..columns],file.path(out,"gene_location_sites.tsv.gz"))
saveRDS(list(sites=d,profiles=profiles,masks=masks,meta=inputs$meta,design=inputs$design,counts=counts),
        file.path(out,"position_profiles.rds"))
cat("Saved profiles for",nrow(d),"genes in",out,"\n")
