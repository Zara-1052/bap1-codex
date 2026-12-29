# 29_polycomb/section_29m1_methylation_keys.R
# Which sites and gene assignments carry the pooled four-group weights?
# Unit: one adult H2AK119ub landmark and a centered 4,001 bp interval.
# Inputs: joint sites, timing annotations, the one-gene subset and the
# pooled and split-specific weights. The original published weights are
# used for a separate reconstruction of the original DNA analysis.
# Outputs: tables/methyl/ methyl_keys_main.tsv and methyl_keys_genes.tsv.
# The retained-input refit and connected fit have separate output folders.
# Working directory: research/R
# Rscript 29_polycomb/section_29m1_methylation_keys.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source_dir <- Sys.getenv("BAP1_POLYCOMB_KEY_INPUT","../investigations/polycomb/results")
out <- "29_polycomb/tables/methyl"
if (nzchar(Sys.getenv("BAP1_POLYCOMB_KEY_INPUT"))) {
  fit <- if (nzchar(Sys.getenv("BAP1_POLYCOMB_PANEL"))) "connected" else "refit"
  out <- file.path(out,fit)
}
dir.create(out,recursive=TRUE,showWarnings=FALSE)
arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
file_hash <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)
roles <- c("joint_sites_all.tsv.gz","methyl_disjoint_genes.tsv","timing_genes.tsv.gz",
           "methyl_disjoint_main_weights.tsv.gz","methyl_disjoint_genes_weights.tsv.gz")
source_files <- file.path(source_dir,roles)
# A refit from the released design inputs still uses the earlier
# coordinates and timing annotations. Supply their regenerated directory
# with BAP1_POLYCOMB_TIMING for the connected landmark reconstruction.
timing_dir <- Sys.getenv("BAP1_POLYCOMB_TIMING","../investigations/polycomb/results")
source_files[c(1L,3L)] <- file.path(timing_dir,roles[c(1L,3L)])
receipts <- data.table(file=roles,sha256=vapply(source_files,file_hash,""))
regions <- fread(source_files[1L],select=c("landmark","chrom","center"))
genes <- fread(source_files[2L],select=c("landmark","ensembl","id10","name"))
timing <- fread(source_files[3L],select=c("landmark","chrom","center","ensembl","id10"))

# 29m1.1  Establish the one-to-one gene assignments ----
# Gene membership is a second selection at these marks. A main-analysis
# site outside the defined gene set has missing gene labels by design.
stopifnot(!anyDuplicated(regions$landmark),!anyDuplicated(genes$landmark),!anyDuplicated(genes$ensembl))
unassigned <- regions[!genes,on="landmark"]
orphan <- genes[!regions,on="landmark"]
annotated <- merge(genes,timing,by="landmark",all.x=TRUE,suffixes=c("","_timing"))
annotated <- merge(annotated,regions,by="landmark",all.x=TRUE,suffixes=c("","_site"))
disagree <- annotated[is.na(ensembl_timing) | ensembl!=ensembl_timing | id10!=id10_timing |
                      chrom!=chrom_site | center!=center_site]
fwrite(unassigned,file.path(out,"outside_gene_set.tsv"),sep="\t")
fwrite(disagree,file.path(out,"assignment_discrepancies.tsv"),sep="\t")
if(nrow(disagree) || nrow(orphan) || nrow(annotated)!=nrow(genes)) {
  print(head(disagree))
  print(head(orphan))
  stop("Check landmark or gene multiplicity before joining model weights")
}
cat(nrow(regions),"sites,",nrow(genes),"assigned genes and",nrow(unassigned),"without this assignment\n")

# 29m1.2  Retain the original decimal tokens through the pooled join ----
# Split −1 is the pooled result. There are eight additional split rows
# per site. Include an original zero in an arm even when another arm
# assigns positive weight to that same site.
records <- summary <- list()
for (population in c("main","genes")) {
  universe <- if(population=="main") regions$landmark else genes$landmark
  weight_file <- file.path(source_dir,paste0("methyl_disjoint_",population,"_weights.tsv.gz"))
  weights <- fread(weight_file,colClasses=list(character=arms))
  stopifnot(!anyDuplicated(weights,by=c("landmark","split")),all(weights[, .N,by=landmark]$N==9L))
  pooled <- weights[split== -1L]
  if (!setequal(pooled$landmark,universe) || !all(pooled$used==288L)) {
    print(head(pooled[!landmark %in% universe | used!=288L]))
    stop("Pooled table and selected sites disagree")
  }
  site <- regions[match(pooled$landmark,landmark)]
  assigned <- genes[match(pooled$landmark,landmark)]
  # Zero-based [center-2000,center+2001) includes the central base.
  comparison <- site[,.(landmark,chrom,start=center-2000L,end=center+2001L,center)]
  comparison[,in_760:=as.integer(!is.na(assigned$landmark))]
  comparison[,`:=`(ensembl=assigned$ensembl,id10=assigned$id10,gene=assigned$name,assignments=pooled$used)]
  comparison <- cbind(comparison,pooled[,..arms])
  file <- file.path(out,paste0("methyl_keys_",population,".tsv"))
  fwrite(comparison,file,sep="\t",quote=FALSE,na="NA")
  back <- fread(file,colClasses=list(character=arms))
  stopifnot(identical(pooled$landmark,back$landmark))
  for (arm in arms) {
    stopifnot(identical(pooled[[arm]],back[[arm]]))
    w <- as.numeric(back[[arm]])
    stopifnot(all(w>=0),abs(sum(w)-1)<1e-10)
    summary[[paste(population,arm)]] <- data.table(population,arm,n=nrow(back),positive=sum(w>0),
                  total=sum(w),effective=1/sum(w^2),autosomes=uniqueN(back$chrom))
  }
  records[[population]] <- data.table(file=basename(file),sha256=file_hash(file))
}
effects <- rbindlist(summary)
print(effects)
write_precise(effects,file.path(out,"effective_sites.tsv"))
write_precise(rbind(receipts,rbindlist(records)),file.path(out,"methyl_keys_sources.tsv"))

# 29m1.3  Recreate the missed joins to 25 kb RNA bins ----
# The earlier paste() operation sometimes used scientific notation for
# starts stored as doubles. Keep integer coordinates in the actual join.
sites <- fread(file.path(out,"methyl_keys_main.tsv"))
rna <- fread("34_regional/tables/rna_bin_logcpm.tsv.gz",select=c("chrom","start","end"))
stopifnot(!anyDuplicated(rna,by=c("chrom","start")))
x <- 25000*(sites$center%/%25000)
old_key <- paste(sites$chrom,x)
target <- paste(rna$chrom,rna$start)
original <- match(old_key,target)
bin_row <- rna[sites[,.(chrom,start=as.integer(x))],on=c("chrom","start"),which=TRUE]
stopifnot(length(bin_row)==nrow(sites),!anyNA(bin_row),all(sites$chrom==rna$chrom[bin_row]),
          all(x==rna$start[bin_row]),all(sites$center<rna$end[bin_row]))
keys <- data.table(landmark=sites$landmark,old_key,old_row=original,bin_row,
                   start=as.integer(x),corrected=target[bin_row])
print(head(keys[is.na(old_row)]))
cat(sum(is.na(original)),"unmatched character keys,",sum(is.na(bin_row)),"unmatched integer keys\n")
fwrite(keys,file.path(out,"rna_bin_keys.tsv"),sep="\t",na="NA")
cat("Saved pooled weights and coordinates in",out,"\n")
