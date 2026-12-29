# 29_coding/section_29c29_whole_gene_groups.R
# Do whole-gene count differences persist for fixed Brd and Etv groups or the selected summit genes?
# Unit    one high-versus-low gene comparison within one library and count definition
# Inputs  19 long-gene weights, 29gt08 projected assignments, 29c07 rosters and 29c12 gene-region counts
# Outputs 29_coding/tables/ coding group weights, sample contrasts, model matrices, group estimates and ub extension
# From research/R in mariner_env run
# Rscript 29_coding/section_29c29_whole_gene_groups.R

library(data.table)
setDTthreads(1L)
source("29_coding/library_contrasts.R")
out <- study_tables
assignments <- fread("29_gene_timing/tables/gene_cross_weights.tsv.gz")[scheme=="projection"]
genes <- fread(file.path(out,"coding_genes.tsv.gz"))[in_701==TRUE]
methods <- c("map30","unique","mono","all")
panels <- c("early","adult","me1","normal","ac","k4","ub")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29c29.1  Restore the signed weights of six long-gene comparisons ----
# Positive weights denote Brd-family genes and negative ones denote
# Etv genes. Retain the original panel-specific zero exclusions.
groups <- list()
for (panel in c("lab100","lab25")) {
  x <- as.data.table(tsv_decimal(file.path("19_long_genes/tables",paste0(panel,"_weights.tsv.gz"))))
  stopifnot(!anyDuplicated(x$gid))
  for (spec in c("primary","external","external_states")) {
    i <- which(x[[spec]]!=0)
    weight <- x[[spec]][i]
    stopifnot(all(x$panel[i[weight>0]]=="Brd"),all(x$panel[i[weight<0]]=="Etv"))
    groups[[paste(panel,spec,sep="_")]] <- data.table(id=x$gid[i],chrom=x$chrom[i],
                   region="long",h=pmax(weight,0),l=pmax(-weight,0))
  }
}

# 29c29.2  Link the same stable genes by versioned RNA ID before restricting ----
# The primary coding-span set removes genes failing its coverage
# rules. The sensitivity keeps any gene with retained coding bases.
i <- match(assignments$id10,genes$id10)
stopifnot(!anyNA(i),!anyDuplicated(i),length(i)==701L)
linked <- genes[i]
eligible <- list(projection=linked$eligible,retained=linked$retained_bp>0L)
for (spec in names(eligible)) {
  keep <- eligible[[spec]]
  h <- assignments$high[keep]
  l <- assignments$low[keep]
  cat(spec,sum(keep),"genes, mass before normalization",sum(h),sum(l),"\n")
  groups[[paste0("genes_",spec)]] <- data.table(id=linked$id[keep],chrom=linked$chrom[keep],
                        region="coding",h=h/sum(h),l=l/sum(l))
}
print(rbindlist(groups,idcol="panel")[,.(n=.N,upper=sum(h),lower=sum(l)),by=panel])
write_precise(rbindlist(groups,idcol="panel"),file.path(out,"coding_group_weights.tsv.gz"))

# 29c29.3  Measure a common 1 kb exposure at each library's total depth ----
# A log ratio of pooled means cancels the common scale factor. The
# mean log difference uses 0.025 fragments per kb per million as
# its offset. H3K4me3 keeps all seven mapped libraries in this model.
compare_assay <- function(assay) {
  folder <- if (assay=="ub") file.path(out,"extension") else out
  prefix <- file.path(folder,paste0("coding_",assay,"_"))
  counts <- fread(paste0(prefix,"counts.tsv.gz"))
  meta <- fread(paste0(prefix,"libraries.tsv"))
  model <- assay_model(meta)
  stopifnot(!anyDuplicated(counts,by=c("scope","mode","id")))
  estimates <- samples <- list()
  for (label in names(groups)) {
    x <- groups[[label]]
    w <- as.matrix(x[,.(h,l)])
    stopifnot(all(abs(colSums(w)-1)<1e-8))
    boot <- resample_sides(x$chrom)
    for (method in methods) {
      y <- counts[scope==x$region[1L] & mode==method]
      y <- y[match(x$id,id)]
      stopifnot(identical(x$id,y$id))
      signal <- sweep(as.matrix(y[,meta$key,with=FALSE]),2L,meta[[method]],"/")*1e6*1000/y$bp
      key <- data.table(mark=assay,group=label,mode=method,n=nrow(x),
        upper_n=sum(x$h>0),lower_n=sum(x$l>0),ess_upper=1/sum(x$h^2),ess_lower=1/sum(x$l^2))
      for (scale in c("ratio","meanlog")) {
        contrast <- between_contrast(signal,w,boot,scale,pseudo=.025)
        result <- assay_estimate(contrast$point,contrast$sampled,model)
        estimates[[length(estimates)+1L]] <- cbind(key,summary=scale,result)
        samples[[length(samples)+1L]] <- cbind(key,summary=scale,
          meta[,.(sample=key,condition,age,rep)],high=colSums(x$h*signal),
          low=colSums(x$l*signal),contrast=contrast$point)
      }
    }
  }
  values <- rbindlist(estimates)
  print(values[mode=="map30" & summary=="ratio" & group %in% c("lab100_primary","genes_projection"),
               .(mark,group,n,estimate,low,high,chr_low,chr_high)])
  write_precise(values,paste0(prefix,"groups.tsv"))
  write_precise(rbindlist(samples),paste0(prefix,"samples.tsv.gz"))
  model
}
designs <- parallel::mclapply(panels,compare_assay,mc.cores=workers)
bad <- which(!vapply(designs,is.list,TRUE))
if (length(bad)) stop(panels[bad[1L]]," ",designs[[bad[1L]]])
saveRDS(setNames(designs,panels),file.path(out,"coding_group_models.rds"))
cat("Saved",length(panels),"whole-gene comparisons in",out,"\n")
