# From research/R after 60a–q   Rscript verification/rna/check_history_atlas.R
# Do the logged runs of the older scripts reproduce from their R tables?
# Compare displayed digits exactly after applying the logged rounding.
# The unrounded validation residual uses 1e-12 pp for subtraction of
# independently reconstructed full-precision input means.
suppressPackageStartupMessages(library(dplyr))
tables <- "60_composition/tables"
out <- "verification/rna"
log_lines <- function(stem) readLines(file.path("../logs",paste0(stem,".log")))
current <- function(stem) read.delim(file.path(tables,paste0(stem,".tsv")))
versions <- read.delim(file.path(out,"history_programs.tsv"))
file_version <- function(stem,program,earlier) {
  text <- log_lines(stem)
  r <- versions[basename(versions$source)==program,]
  hash <- if(earlier) r$sha256 else r$current_sha256
  stopifnot(nrow(r)==1L,sum(startsWith(text,hash))==1L)
  source <- sub("^.*(/[a-z_]+[.]py) ","",grep("^run ",text,value=TRUE))
  data.frame(log=stem,program,earlier,hash,settings=trimws(source),
             completed=any(startsWith(text,"exit 0")))
}

# 1. The initial 3 cells and the 72 logged before interruption total 75.
# In each block compare sets to the intended prefix and preserve actual
# completion order. The workers need not have finished in manifest order.
registry <- current("reference_provenance")
runs <- c("atlas_sample_check",paste0("atlas_cell_",c("transfer","second","third","fourth","fifth","sixth","complete")))
audits <- blocks <- receipts <- list()
cumulative <- 0
for (i in seq_along(runs)) {
  stem <- runs[i]
  receipts[[stem]] <- file_version(stem,"get_cells.py",i<=2)
  lines <- log_lines(stem)
  selected <- read.table(text=grep("^GSM",lines,value=TRUE),
      col.names=c("acc","cell","category","rows","observed_cg","metadata_cg","ref_concordance"))
  idx <- match(selected$acc,registry$acc)
  expected <- cumulative+seq_len(nrow(selected))
  first <- registry[idx,]
  if (!setequal(idx,expected) || anyDuplicated(idx)) stop("Cell block differs at ",stem)
  for (field in names(selected)) {
    value <- first[[field]]
    if (field %in% c("observed_cg","metadata_cg")) value <- round(value,5)
    wrong <- which(value!=selected[[field]])
    if (length(wrong)) stop(stem," ",field," ",selected$acc[wrong[1]])
  }
  header <- grep("^half[ ]",lines)
  printed <- read.table(text=lines[header+2:13],col.names=c("category","half0","half1"))
  tab <- table(registry$category,registry$half)
  tab <- tab[order(rownames(tab),method="radix"),]
  stopifnot(identical(printed$category,rownames(tab)),all(as.matrix(printed[2:3])==tab))
  cumulative <- cumulative+nrow(selected)
  audits[[stem]] <- data.frame(run=stem,index=idx,printed_order=seq_along(idx),selected)
  blocks[[stem]] <- data.frame(run=stem,first=min(idx),last=max(idx),additional=nrow(selected),
      completed=cumulative,displaced=sum(expected!=idx),logged_exit=receipts[[stem]]$completed)
}
cells <- bind_rows(audits)
steps <- bind_rows(blocks)
note <- readLines("../logs/atlas_transfer_note.md")
stopifnot(any(grepl("75 per-cell JSON",note,fixed=TRUE)),steps$completed[2]==75L,
          identical(which(!steps$logged_exit),2L),nrow(cells)==nrow(registry),
          !anyDuplicated(cells$acc),identical(registry$acc[1:3],current("reference_first")$acc))
for (end in steps$completed[3:7]) {
  saved <- current(paste0("reference_first_",end))
  stopifnot(identical(registry$acc[seq_len(end)],saved$acc))
}
print(steps)

# 2. Check which release actually ran and compare every value printed
# for each laboratory panel and the independently pooled cell profiles.
for (stem in c("atlas_panels","atlas_lab","atlas_target","mixture_mod_lab","mixture_mod_reference")) {
  receipts[[stem]] <- file_version(stem,"panel.py",startsWith(stem,"atlas"))
}
for (stem in c("marker_context","mixture_mod_transfer")) {
  receipts[[stem]] <- file_version(stem,"transfer.py",stem=="marker_context")
}
receipt <- bind_rows(receipts)
stopifnot(all(receipt$completed[receipt$program!="get_cells.py"]))
scores <- list()
record <- function(stem,field,id,values,displayed,digits=NA_integer_,allow=0) {
  measured <- if(is.na(digits)) values else round(values,digits)
  stopifnot(length(measured)==length(displayed),length(id)==length(measured))
  data.frame(log=stem,field,id,values,displayed,digits,discrepancy=measured-displayed,allow)
}
for (kind in c("sum","mod")) {
  stem <- if(kind=="sum") "atlas_lab" else "mixture_mod_lab"
  lines <- log_lines(stem)
  stopifnot(any(grepl(paste("--mode",kind),lines,fixed=TRUE)))
  lab <- current(paste0("lab_targets_",kind))
  example <- grepl("^atac_|^frank_|^U[15]_P[15]$",lab$panel)
  section <- lines[grep("^\\s*panel\\s+n_loci",lines,perl=TRUE):(length(lines)-1)]
  actual <- read.table(text=section,header=TRUE)
  stopifnot(identical(actual$panel,lab$panel[example]),all(actual$n_loci==lab$n_loci[example]))
  for (field in c("control","mutant","delta","lo","hi")) {
    scores[[length(scores)+1L]] <- record(stem,field,actual$panel,lab[[field]][example],actual[[field]],3L)
  }
  coverage <- current("lab_coverage")
  coverage <- coverage[coverage$kind==kind,]
  means <- coverage %>% group_by(pool) %>% summarise(pp=weighted.mean(mean_pp,measured),.groups="drop")
  header <- grep(paste0("^",kind," mean "),lines)
  v <- sub("^.*\\[","",paste(lines[header+0:1],collapse=" "))
  printed <- scan(text=sub("\\].*$","",v),quiet=TRUE)
  scores[[length(scores)+1L]] <- record(stem,"pool_mean",means$pool,means$pp,printed,8L)
  if (kind=="sum") {
    logged <- scan(text=sub("^validated ","",grep("^validated ",lines,value=TRUE)),quiet=TRUE)
    earlier <- current("lab_check")
    stopifnot(nrow(earlier)==logged[1])
    scores[[length(scores)+1L]] <- record(stem,"largest validation residual","all",
                                        max(abs(earlier$error)),logged[2],allow=1e-12)
  }

  stem <- if(kind=="sum") "atlas_target" else "mixture_mod_reference"
  lines <- log_lines(stem)
  stopifnot(any(grepl(paste("--mode",kind),lines,fixed=TRUE)))
  header <- grep("^type ",lines)
  printed <- read.table(text=lines[header+seq.int(2,sum(example)+1)],col.names=
       c("panel",strsplit(trimws(lines[header])," +")[[1]][-1]))
  expected <- subset(current(paste0("reference_targets_",kind)),half=="pooled" & panel %in% lab$panel[example])
  stopifnot(setequal(lab$panel[example],printed$panel))
  for (name in names(printed)[-1]) {
    ref <- expected[expected$type==name,]
    stopifnot(!anyDuplicated(ref$panel),setequal(ref$panel,printed$panel))
    scores[[length(scores)+1L]] <- record(stem,name,printed$panel,
                              ref$calibrated[match(printed$panel,ref$panel)],printed[[name]],2L)
  }
}

# 3. Compare tile support before matching and all held-out contrasts
# printed for both training halves, with exact truncation of the ESS.
tile <- readRDS(file.path(tables,"tile_activity.rds"))
marker <- readRDS(file.path(tables,"marker_tiles.rds"))
tile$away <- marker$away
for (kind in c("sum","mod")) {
  stem <- if(kind=="sum") "marker_context" else "mixture_mod_transfer"
  lines <- log_lines(stem)
  stopifnot(any(grepl(paste("--mode",kind),lines,fixed=TRUE)))
  if(kind=="sum") {
    message <- grep("^tile counts ",lines,value=TRUE)
    for (field in c("mature","quiet","strong","DHS","noDHS","away")) {
      count <- sum(tile[[field]])
      stopifnot(grepl(paste0("'",field,"': ",count),message,fixed=TRUE))
    }
  } else {
    removed <- as.integer(sub(".* ","",grep("^tiles excluded",lines,value=TRUE)))
    stopifnot(removed==sum(!read.delim(file.path(tables,"transfer_eligibility.tsv.gz"))$used_mod))
  }
  specs <- read.table(text=grep("^[01] P",lines,value=TRUE),
     col.names=c("train","panel","group","active","comparison","ess_active","ess_comparison","contrast"))
  support <- current(paste0("transfer_support_",kind))
  results <- current(paste0("transfer_effects_",kind))
  results <- results[results$mark==kind,]
  id <- function(x) paste(x$train,x$panel,x$group)
  stopifnot(identical(id(specs),id(support)),identical(id(support),id(results)),!anyDuplicated(id(specs)))
  for (field in c("active","comparison","ess_active","ess_comparison")) {
    scores[[length(scores)+1L]] <- record(stem,field,id(specs),as.integer(support[[field]]),specs[[field]])
  }
  scores[[length(scores)+1L]] <- record(stem,"contrast",id(specs),results$contrast,specs$contrast,3L)
  data <- read.table(text=lines[grep("^ +train ",lines):(length(lines)-1)],header=TRUE)
  selected <- subset(results,group=="greater15")
  stopifnot(identical(id(data),id(selected)),identical(data$mark,selected$mark),
            all(data$active==selected$active),all(data$comparison==selected$comparison))
  for (field in names(data)[7:15]) {
    scores[[length(scores)+1L]] <- record(stem,paste("summary",field),id(data),selected[[field]],data[[field]],3L)
  }
}
check <- bind_rows(scores)
print(table(check$log))
if (any(abs(check$discrepancy)>check$allow)) {
  print(subset(check,abs(discrepancy)>allow))
  stop("Displayed atlas estimates disagree")
}
readr::write_tsv(cells,file.path(out,"history_cells.tsv"),num_threads=1)
readr::write_tsv(steps,file.path(out,"history_retrieval.tsv"),num_threads=1)
readr::write_tsv(receipt,file.path(out,"history_chemistry.tsv"),num_threads=1)
readr::write_tsv(check,file.path(out,"history_atlas.tsv"),num_threads=1)
cat("Compared",nrow(check),"printed estimates and",nrow(cells),"logged cell records.\n")
