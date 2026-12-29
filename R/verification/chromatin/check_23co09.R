# verification/chromatin/check_23co09.R
# Run from research/R with Rscript verification/chromatin/check_23co09.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"
a <- "24_normalization/tables"
b <- file.path(corrections,"24_normalization")
marks <- c("H2AK119ub","H3K27ac","H3K27me3")

# Each edgeR FDR is checked against p.adjust on the entire fitted family,
# with 1e-14 absolute allowed for the order of floating multiplication.
# Use 1e-12 absolute on log2 estimates from the 17-digit TSV, exact
# membership, contrast, threshold and sign. No rounding before testing.
models <- fread(file.path(difference,"normalization_peak_models.tsv"))
changed <- fread(file.path(difference,"normalization_peak_decisions.tsv.gz"))
extra <- fread(file.path(difference,"normalization_extension_models.tsv"))
edits <- fread(file.path(difference,"normalization_extension_decisions.tsv.gz"))
all_fits <- rbind(models,extra)
all_edits <- rbind(changed,edits)
registered <- fread(file.path(difference,"normalization_test_population.tsv.gz"))
id <- c("mark","analysis","method","design")
stopifnot(!anyDuplicated(all_fits,by=id),!anyDuplicated(all_edits,by=c(id,"chrom","workbook_start","end")))
rosters <- list()
for (mark_id in marks) {
  m <- readRDS(file.path(b,"fits",mark_id,"cohort.rds"))
  n <- readRDS(file.path(b,"independent/fits",paste0(mark_id,"_design.rds")))
  for (type in c("all_midpoints","readable")) {
    block <- registered[mark==mark_id & rule==type]
    dna <- if (type=="all_midpoints") m$units else n$roster
    use <- if (type=="all_midpoints") m$kept else n$filter
    coords <- if (type=="all_midpoints") fread(file.path(b,"fits",mark_id,"population.tsv.gz")) else n$panel
    stopifnot(all(block$kept_before==use & block$kept_after==use),
              all(block$chrom==coords$chrom & block$bed_start==coords$start & block$end==coords$end))
    rosters[[paste(mark_id,type)]] <- list(samples=dna,keys=block[kept_after==TRUE])
  }
}
for (mark_id in c("H2AK119ub","H3K27me3")) {
  panel <- paste0("esc_",mark_id)
  old <- readRDS(file.path(a,"extension",panel,"population.rds"))
  now <- readRDS(file.path(b,"extension",panel,"population.rds"))
  stopifnot(identical(old$counts,now$counts),identical(old$kept,now$kept))
  rosters[[paste(mark_id,"esc")]] <- list(samples=now$units,keys=NULL)
}

validate_fit <- function(fit,metadata,design) {
  sample <- metadata$samples
  ids <- sample$name
  group <- factor(sample$genotype,levels=c("ctrl","mut"))
  dates <- factor(sample$unit)
  expected <- if (design=="genotype") model.matrix(~group) else model.matrix(~dates+group)
  stopifnot(identical(expected,fit$design),all(sample$N*2^(-fit$scale)==fit$effective_size))
  result <- fit$tested
  p <- result$PValue
  q <- p.adjust(p,"BH")
  status <- rep("below_cutoff",length(p))
  status[q<.05 & result$logFC>0] <- "up"
  status[q<.05 & result$logFC<0] <- "down"
  if (!identical(status,result$call) || any(abs(q-result$FDR)>1e-14))
    stop("BH family differs from the reported peak labels")
  result
}
report <- list()
for (i in seq_len(nrow(all_fits))) {
  row <- all_fits[i]
  label <- if (row$analysis=="extension_esc") "esc" else if (row$analysis=="readable") "readable" else "all_midpoints"
  meta <- rosters[[paste(row$mark,label)]]
  old <- readRDS(row$model_before)
  new <- readRDS(row$model_after)
  x <- validate_fit(old,meta,row$design)
  y <- validate_fit(new,meta,row$design)
  stopifnot(nrow(x)==row$tested,nrow(y)==row$tested)
  changes <- x$call!=y$call
  signs <- sign(x$logFC)!=sign(y$logFC)
  tests <- (x$FDR<.05)!=(y$FDR<.05)
  records <- all_edits[row,on=id,nomatch=NULL]
  idx <- which(changes | signs | tests)
  stopifnot(length(idx)==nrow(records),sum(changes)==row$changed,sum(signs)==row$sign_changes,
            sum(tests)==row$FDR_crossings,abs(max(abs(x$logFC-y$logFC))-row$max_abs_log2)<1e-12,
            abs(max(abs(x$FDR-y$FDR))-row$max_abs_FDR)<1e-14)
  if (nrow(records)) {
    keys <- meta$keys[idx]
    z <- records[keys,on=.(chrom,workbook_start,end),which=TRUE]
    stopifnot(!anyNA(z),all(x$call[idx]==records$as_read[z]),all(y$call[idx]==records$workbook[z]),
              max(abs(y$logFC[idx]-records$log2_after[z]))<1e-12,
              max(abs(x$logFC[idx]-records$log2_before[z]))<1e-12,
              max(abs(y$FDR[idx]-records$FDR_after[z]))<1e-14,max(abs(x$FDR[idx]-records$FDR_before[z]))<1e-14,
              all(signs[idx]==records$changed_sign[z]),all(tests[idx]==records$changed_FDR[z]),
              sum(records$changed_label & records$extra_midpoints==0L)==row$changed_at_unchanged_count)
  }
  if (label=="esc") stopifnot(identical(x,y))
  maxima <- vapply(c("logFC","logCPM","F","PValue","FDR"),function(field)
                 max(abs(y[[field]]-x[[field]])),numeric(1))
  report[[i]] <- cbind(row[,..id],as.data.table(as.list(maxima)),sites=nrow(y),
            tested_signs=sum(signs),tested_changes=sum(changes),max_scale=max(abs(new$scale-old$scale)),
            max_size=max(abs(new$effective_size-old$effective_size)),
            dispersion_change=new$common_dispersion-old$common_dispersion)
}
fields <- rbindlist(report)
write_precise(fields,file.path(evidence,"23co_ql_fits.tsv"))
print(fields[,.(models=.N,site_tests=sum(sites),labels=sum(tested_changes),signs=sum(tested_signs),
                largest=max(logFC)),by=.(analysis,mark)])
print(changed[analysis=="exact" & changed_label==TRUE,.(total=.N,identities=uniqueN(.SD,
        by=c("chrom","workbook_start","end")),unchanged_raw=sum(extra_midpoints==0L)),by=mark])

# Validate the auxiliary tables where previously changed lists themselves
# changed. Recover their rows independently from the exact fit objects.
for (root in c(a,b)) {
  files <- c("peak_reclassifications.tsv.gz",file.path("exact",paste0(marks,"_peak_changes.tsv.gz")))
  previous <- fread(file.path(root,files[1L]))
  exact <- rbindlist(lapply(file.path(root,files[-1L]),fread))
  for (mark_id in marks) {
    prefix <- file.path(root,"fits",mark_id)
    panel <- fread(file.path(prefix,"population.tsv.gz"))[included==TRUE]
    links <- fread(file.path(root,"exact",paste0(mark_id,"_model_changes.tsv")))
    on <- c("chrom","start","end","label")
    for (i in seq_len(nrow(links))) {
      m <- links[i]
      raw <- readRDS(file.path(prefix,paste0(m$method,"__",m$design,".rds")))$tested
      current <- readRDS(m$model)$tested
      hit <- which(raw$call!=current$call | sign(raw$logFC)!=sign(current$logFC))
      actual <- exact[mark==mark_id & method==m$method & design==m$design]
      z <- actual[panel[hit],on=on,which=TRUE]
      stopifnot(length(hit)==nrow(actual),!anyNA(z),all(raw$call[hit]==actual$before[z]),
                all(current$call[hit]==actual$after[z]))
    }
    for (design_name in c("genotype","unit_genotype")) for (version in c("rounding","registered","combined")) {
      raw <- readRDS(file.path(prefix,paste0("M2a_lab_tracks__",design_name,".rds")))$tested
      corrected <- readRDS(file.path(prefix,paste0(version,"__",design_name,".rds")))$tested
      hit <- which(raw$call!=corrected$call | sign(raw$logFC)!=sign(corrected$logFC))
      actual <- previous[mark==mark_id & method==version & design==design_name]
      z <- actual[panel[hit],on=on,which=TRUE]
      stopifnot(length(hit)==nrow(actual),!anyNA(z),all(raw$call[hit]==actual$old_call[z]),
                all(corrected$call[hit]==actual$new_call[z]))
    }
  }
  cat(root,nrow(previous),"plot variants and",nrow(exact),"revised QL records verified.\n")
}
files <- list.files(file.path(b,"extension"),pattern="[.]tsv$")
stopifnot(length(files)==5L)
exports <- rbindlist(lapply(files,function(f)
    audit_export(a,b,file.path("extension",f),c("system","mark","method","design","in_reported_comparison"))))
write_precise(exports,file.path(evidence,"23co_ql_extensions.tsv"))
cat(nrow(fields),"model pairs and",nrow(all_edits),"decision records checked.\n")
