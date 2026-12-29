# Rscript verification/external/check_48j.R
# Codes, coordinates, statuses and histogram counts must agree exactly.
# Text exports have 12 significant digits. Permit 5.1e-12 relative
# and 1e-14 absolute for the model arithmetic, 1e-8 absolute for totals.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/geo_records.R")
data.table::setDTthreads(1L)
tables <- "48_nsd/tables"
ref <- "../investigations/nsd_check/results"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/nsd_check")
evidence <- list()
for (name in c("audit","distribution","encoding","support_codes")) {
  file <- paste0(name,".tsv")
  r <- read_tsv(file.path(tables,file))
  old <- read_tsv(file.path(ref,file))
  key <- c("group",switch(name,audit="chrom",distribution=c("chrom","code"),
      encoding="code",support_codes="scope"))
  numeric <- switch(name,audit="signal",encoding=c("expected","unscaled","observed","residual"),
        support_codes=c("score","unscaled"),character())
  if (name=="audit") {
    for (i in which(!is.na(old$sha256))) {
      chr <- old$chrom[i]
      group <- old$group[i]
      stem <- paste0(group,"_",chr)
      original <- file.path(cache,paste0(stem,".npy"))
      current <- file.path("48_nsd/codes",paste0(stem,".rds"))
      stopifnot(file_sha(original)==old$sha256[i],
        file_sha(current)==r$sha256[r$chrom==chr & r$group==group])
      obs <- readRDS(current)
      archived <- read_npy(original)
      stopifnot(identical(dim(obs),dim(archived)))
      for (j in 1:2) {
        a <- obs[,j]
        b <- as.integer(archived[,j])
        at <- which(a!=b)
        row <- data.frame(table=stem,field=colnames(obs)[j],rows=length(a),missing=sum(b==255L),
              changed=length(at),failed=length(at),max_abs=max(abs(a-b)),abs_limit=0,rel_limit=0,
              at=as.character(at[1]),actual=as.character(a[at[1]]),expected=as.character(b[at[1]]))
        evidence[[paste(stem,j)]] <- row
      }
    }
    r$sha256 <- old$sha256 <- NULL
  }
  evidence[[name]] <- compare_tables(r,old,name,key,numeric,if (name=="audit") 1e-8 else 1e-14,5.1e-12)
}
save_comparison(do.call(rbind,evidence),"verification/external/48j.tsv")
