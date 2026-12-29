# verification/chromatin/check_27fg.R
# Membership, intervals, categories, mask endpoints and fragment counts
# exact. Allow 1e-12 relative or absolute error for divisions and summary
# statistics. Identify all archived code/grid hashes independently.
# Working directory: research/R
# Rscript verification/chromatin/check_27fg.R
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("27_esc/paired_alignments.R")
root <- "27_esc/tables"
ref <- "../investigations/polycomb/results"
base <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
archive <- file.path(base,"conway")
for (key in c("conway_peak_sources","conway_peaks","mask_segments")) {
  file <- paste0(key,".tsv")
  compare_tables(paste0("27_",key),file.path(root,"regions",file),file.path(ref,file),
     if(key=="mask_segments") "chrom" else "gsm",if(key=="conway_peaks")
       c("median_bp","median_score","min_score","max_score") else character(),1e-12,1e-12)
}
grid <- readRDS(file.path(root,"regions/grid.rds"))
reference <- read_parquet(file.path(archive,"windows.parquet"))
compare_tables("27_5kb_grid",grid,reference,c("chrom","start","end"))
mask <- read_npz(file.path(base,"mask_pairs/differences.npz"))
checked <- list()
for (chr in names(mask)) {
  expected <- mask[[chr]]
  fresh <- readRDS(file.path(root,"regions/hidden",paste0(chr,".rds")))
  x <- which(fresh$start!=expected[,1L] | fresh$end!=expected[,2L])
  checked[[chr]] <- data.table(chrom=chr,n=nrow(fresh),n_old=nrow(expected),changed=length(x),first=x[1L])
}
mask_changes <- rbindlist(checked)
fwrite(mask_changes,"verification/chromatin/27_hidden_intervals.tsv",sep="\t")
stopifnot(all(mask_changes$n==mask_changes$n_old),sum(mask_changes$changed)==0)
cat("Verified",sum(mask_changes$n),"additional mask intervals\n")

# All four complete 5 kb count vectors. A raw source hash is not
# interchangeable with a reserialized R object or an R source file.
rows <- counts <- descriptors <- list()
source_files <- c("../investigations/polycomb/code/conway_counts.py",
                  "../investigations/polycomb/earlier/before_reference_check/conway_counts.py")
programs <- vapply(source_files,sha_file,"")
for (version in c("hard","full")) {
  path <- if (version=="hard") archive else file.path(archive,"full")
  key <- if (version=="hard") "conway_hard_pilot_qc.tsv" else "conway_ev_qc.tsv"
  result <- fread(file.path(root,"counts",key),na.strings="NA")
  old <- fread(file.path(ref,key),na.strings="NA")
  for (i in seq_len(nrow(result))) {
    r <- result[i]
    file <- file.path(path,"counts",paste0(r$gsm,".npz"))
    count <- read_npz(file)
    fresh <- readRDS(file.path(root,"counts",version,paste0(r$gsm,".rds")))
    stopifnot(setequal(names(count),colnames(fresh)))
    for (mode in names(count)) {
      stopifnot(nrow(fresh)==length(count[[mode]]))
      changed <- which(fresh[,mode]!=count[[mode]])
      counts[[paste(version,r$gsm,mode)]] <- data.table(version,gsm=r$gsm,mode,n=nrow(fresh),
                                                    differences=length(changed),first=changed[1L])
    }
    code <- match(old[gsm==r$gsm,code],programs)
    if (is.na(code)) stop("Missing program receipt for ",r$gsm)
    rows[[paste(version,r$gsm)]] <- data.table(reference=version,gsm=r$gsm,code=programs[code],
              grid=sha_file(file.path(archive,"windows.parquet")),sha=sha_file(file))
    descriptors[[paste(version,r$gsm)]] <- data.table(reference=version,gsm=r$gsm,
       program=source_files[code],R_code=sha_file("27_esc/section_27g_mouse_counts.R"))
  }
  columns <- setdiff(names(old),c("code","grid","sha"))
  compare_tables(paste0("27_count_",version),result,old[,..columns],"gsm",
      c("mean","mouse_to_fly","control_ratio","rx","peak_fraction","peak_bp_fraction","coverage_ratio"),1e-12,1e-12)
  if (version=="full") {
    compare_tables("27_count_pilot",result[1:2,!"paired"],
       fread(file.path(ref,"conway_pilot_qc.tsv"))[,!c("code","grid","sha")],"gsm",
       c("mean","mouse_to_fly","control_ratio","rx","peak_fraction","peak_bp_fraction","coverage_ratio"),1e-12,1e-12)
    available <- fread(file.path(root,"counts/conway_ev_available.tsv"))
    compare_tables("27_count_available",available,fread(file.path(ref,"conway_ev_available.tsv"))[,..columns],
       "gsm",c("mean","mouse_to_fly","control_ratio","rx","peak_fraction","peak_bp_fraction","coverage_ratio"),1e-12,1e-12)
  }
}
check <- rbindlist(counts)
fwrite(check,"verification/chromatin/27_count_cells.tsv",sep="\t")
stopifnot(sum(check$differences)==0L)
cat("Verified",sum(check$n),"individual count cells for both references\n")
receipts <- rbindlist(rows)
old <- rbindlist(list(hard=fread(file.path(ref,"conway_hard_pilot_qc.tsv")),
                      full=fread(file.path(ref,"conway_ev_qc.tsv"))),idcol="reference",fill=TRUE)
compare_tables("27_file_receipts",receipts,old[,.(reference,gsm,code,grid,sha)],c("reference","gsm"))
fwrite(rbindlist(descriptors),"verification/chromatin/27_programs.tsv",sep="\t")
pre <- fread(file.path(root,"counts/conway_ev_preparation.tsv"))
tested <- merge(pre,receipts[reference=="full",.(gsm,grid_sha=grid,count_sha=sha)],by="gsm")
compare_tables("27_prepared",tested,file.path(ref,"conway_ev_preparation.tsv"),"gsm")
