# 68_amount/section_68nm04_omit_chromosomes.R
# At which loci are the adjusted sequence associations estimable?
# Unit: one model term, measured channel, sample, screen and omitted chromosome.
# Inputs: all 19 sets of 68nm02 products, separately for each analysis stage.
# Outputs: fits/*.rds, tables/*_support.tsv.gz, *_conditioning.tsv and palindrome_variance.tsv.
# Working directory: research/R
# Rscript 68_amount/section_68nm04_omit_chromosomes.R

suppressPackageStartupMessages(library(dplyr))
source("68_amount/estimate_slopes.R")
folder <- "68_amount/fits"
dir.create(folder,showWarnings=FALSE)
dir.create(amount_tables,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
comparisons <- strsplit(Sys.getenv("BAP1_NANO_STAGES",paste(names(stages),collapse=",")),",")[[1]]
data.table::setDTthreads(1L)

# 1. Revisit the failed palindromic control. A centered predictor
# cannot separate sites if it is constant inside every occupied tile.
# Record the actual variance term with and without each chromosome.
check_palindromes <- function(input) {
  m <- input$meta
  affected <- which(m$version=="palindrome" & m$group=="loss_ac_loss")
  other <- which(m$version=="palindrome" & m$group=="gain_ac_loss")
  stopifnot(length(affected)==8L,length(other)==8L)
  records <- bind_rows(lapply(affected,function(i) {
    z <- input$sets[[i]]
    per_chr <- matrix(0,19,2,dimnames=list(autosomes,c("cov","tcov")))
    for (chr in names(z)) for (term in colnames(per_chr)) {
      per_chr[chr,term] <- z[[chr]][[term]]["extra_cg","extra_cg"]
    }
    vals <- jack_totals(per_chr)
    data.frame(split=m$split[i],sample=m$sample[i],tiles=m$tiles[i],dyads=m$dyads[i],
               omission=rownames(vals),vals,row.names=NULL)
  }))
  records$constant <- abs(records$cov)<1e-8
  records$constant_weighted <- abs(records$tcov)<1e-8
  print(filter(records,omission %in% c("full","chr3")))
  stopifnot(all(records$constant[records$omission=="chr3"]))
  write_precise(records,file.path(amount_tables,"palindrome_variance.tsv"))

  # Preserve the estimable gain fit. A *separate* reduced fit removes
  # extra_cg in both directions for the gain-minus-loss comparison.
  m$version[affected] <- "palindrome_reduced"
  extra <- m[other,]
  extra$version <- "palindrome_reduced"
  list(meta=bind_rows(m,extra),sets=c(input$sets,input$sets[other]))
}

# 2. For each screen omit the same chromosome from every model.
# Fit ordinary and mass-weighted responses separately, including the
# global plus-minus offset sensitivity where it can be estimated.
fit_one_definition <- function(input,idx) {
  meta <- input$meta[idx,]
  version <- unique(meta$version)
  kind <- unique(meta$kind)
  stopifnot(length(version)==1L,length(kind)==1L)
  fits <- lapply(input$sets[idx],omission_fits,kind=kind,version=version)
  condition <- Reduce(pmax,lapply(fits,"[[","conditions"))
  estimates <- lapply(fits,"[[","estimate")
  out <- file.path(folder,paste0(version,"_",kind,".rds"))
  saveRDS(list(meta=meta,estimates=estimates),out)
  cat("Saved",length(estimates),"fits with all omissions in",out,"\n")
  data.frame(kind,version,model=rownames(condition),condition,row.names=NULL)
}
for (stage in comparisons) {
  input <- stack_chromosomes(stage)
  if (stage=="specificity") input <- check_palindromes(input)
  meta <- input$meta
  stopifnot(all(meta$dyads>=2*meta$tiles),all(meta$tiles>0),!anyDuplicated(meta[fit_fields]))
  write_precise(meta,file.path(amount_tables,paste0(stage,"_support.tsv.gz")))
  by_type <- split(seq_len(nrow(meta)),paste(meta$version,meta$kind))
  fit_ids <- parallel::mclapply(by_type,function(i) fit_one_definition(input,i),
                      mc.cores=workers,mc.preschedule=FALSE)
  failed <- which(!vapply(fit_ids,is.data.frame,TRUE))
  if (length(failed)) stop(names(fit_ids)[failed[1]]," ",fit_ids[[failed[1]]])
  conditions <- bind_rows(fit_ids)
  print(conditions[which.max(conditions$maximum_weighted_condition),])
  write_precise(conditions,file.path(amount_tables,paste0(stage,"_conditioning.tsv")))
}
