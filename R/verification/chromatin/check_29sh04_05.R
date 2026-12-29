source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_shipman/tables"
archive <- file.path(retained,"assay_controls")

# Require every extreme, stratum, assignment and sample identity exact.
# Weights are normalized sums of nonnegative masses. Allow 5e-14
# absolute per weight and 2e-11 on library means and log contrasts for
# double reduction order. For the larger effective sample sizes also
# allow 2e-12 relative. No tolerance on a sign or selection boundary.
source("29_shipman/profile_ratios.R")
entries <- new("selectors.tsv")
x <- new("shipman_effects.tsv.gz")
q <- new("shipman_ip.tsv.gz")
rho <- new("shipman_correlations.tsv")
jack <- new("ip_chromosome_omissions.tsv.gz")
fields <- c("region","condition","selector","rep","match","target")
compare_tables("29sh_correlations",rho,old("shipman_correlations.tsv"),
        c("region","condition","library","target","reference"),"rho",2e-12,thresholds=list(rho=0))
exact <- c("n_high","n_low","n","n_libraries")
numeric <- setdiff(names(x),c(fields,exact))
compare_tables("29sh_effects",x,old("shipman_effects.tsv.gz"),fields,numeric,2e-11,2e-12,
  thresholds=list(log_ratio=0,ratio=1,chrom_low=0,chrom_high=0))
numeric <- setdiff(names(q),c(fields,exact,"gsm"))
compare_tables("29sh_libraries",q,old("shipman_ip.tsv.gz"),c(fields,"gsm"),numeric,
  2e-11,2e-12,thresholds=list(log_ratio=0))
replay <- "verification/chromatin/shipman_replay"
ledger <- list()
for (row in seq_len(nrow(entries))) {
  tag <- entries[row]
  label <- with(tag,choice_id(region,condition,selector,rep))
  saved <- readRDS(file.path(out,"matches",paste0(label,".rds")))
  ref <- read_npz(file.path(replay,paste0(label,".npz")))
  stopifnot(all(saved$row0==ref$row0),all(saved$high==ref$high),all(saved$low==ref$low),
        max(abs(saved$limits-ref$limits))<1e-14)
  for (code in c("gc_bin","cpg_bin","other")) {
    d <- saved$features[[code]]
    if (!all(d==ref[[code]])) stop("Bin mismatch ",label," ",code," row ",which(d!=ref[[code]])[1L])
    edge <- saved$edges[[sub("_bin","",code)]]
    bound <- ref[[paste0(code,"_edges")]]
    stopifnot(length(edge)==length(bound),max(abs(edge-bound))<1e-12)
  }
  for (scheme in adjustments) {
    m <- saved$weights[[scheme]]
    s <- ref[[paste0(scheme,"_stratum")]]
    if (!all(m$stratum==s)) stop("Stratum mismatch ",label," ",scheme," ",which(m$stratum!=s)[1L])
    a <- ref[[paste0(scheme,"_high")]]
    b <- ref[[paste0(scheme,"_low")]]
    error <- max(abs(m$high-a),abs(m$low-b))
    stopifnot(all((m$high>0)==(a>0)),all((m$low>0)==(b>0)),error<5e-14)
    for (target_name in c(targets,paste0(targets,"_cap995"))) {
      omitted <- jack[id==label & method==scheme & target==target_name]
      stopifnot(identical(omitted$chrom,paste0("chr",1:19)))
      check <- ref[[paste(scheme,target_name,sep="_")]]
      difference <- max(abs(as.matrix(omitted[,.(rep1,rep2,rep3)])-check[4:22,]))
      stopifnot(difference<2e-11)
      ledger[[paste(label,scheme,target_name)]] <- data.table(id=label,method=scheme,target=target_name,
                   rows=length(s),max_weight_error=error,max_omit_error=difference)
    }
  }
}
results <- rbindlist(ledger)
write_precise(results,"verification/chromatin/fields/29sh_matched_ids.tsv")
print(results[,.(tests=.N,n_weights=sum(rows),max_weight=max(max_weight_error),max_omit=max(max_omit_error))])
cat(nrow(entries),"selections and",nrow(entries)*4L,"matched plans fully checked.\n")
