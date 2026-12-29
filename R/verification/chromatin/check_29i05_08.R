source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_regions/tables"
archive <- Sys.getenv("BAP1_REGIONAL_REPLAY")
if (!nzchar(archive)) stop("Run replay_29i.py first in a new BAP1_REGIONAL_REPLAY directory")
# All three extra population exports should agree at their actual
# eight-digit precision, with the same 2e-10 inverse-t and rank
# tolerance as 29k11. Primary comparisons use archived tables.
for (pop in c("primary","gain","other","public")) {
  current <- if (pop=="primary") out else file.path(out,"additional")
  source <- if (pop=="primary") reference else archive
  name <- paste0("regional_correlations_",pop,".tsv")
  compare_tables(paste0("29i05_",pop),record(current,name),record(source,name),c("test","region","x","y"),
      c("rho","low","high"),atol=2e-10,thresholds=list(rho=0,low=0,high=0))
  name <- paste0("regional_summary_",pop,".tsv.gz")
  a <- record(current,name)
  b <- record(source,name)
  stopifnot(identical(a$landmark,b$landmark))
  compare_tables(paste0("29i05_sites_",pop),a,b,"landmark")
}
name <- "regional_age_sites.tsv.gz"
a <- new(name)
b <- old(name)
stopifnot(identical(a$landmark,b$landmark))
compare_tables("29i06_07_sites",a,b,"landmark")
key <- c("region","baseline","scale","selection","marker")
name <- "regional_age_checks.tsv"
compare_tables("29i07_effects",new(name),old(name),key,c("rho","low","high","median","p10","p90"),
               atol=2e-10,thresholds=list(rho=0,low=0,high=0))
name <- "regional_age_concordance.tsv"
a <- new(name,chars=c("a","b"))
b <- old(name,chars=c("a","b"))
compare_tables("29i07_correlations",a,b,c("region","baseline","scale","a","b"),
            c("rho","low","high"),atol=2e-10,thresholds=list(rho=0,low=0,high=0))
# The half-split measurements in 29i05 are the same two P21-P7
# estimates as the reversed label in 29i07. Use the archived
# agreement tests, including every uncertainty limit, to validate
# the six newly restored intervals in their full-precision analysis.
revised <- new("regional_age_concordance_corrected.tsv",chars=c("a","b"))
changed <- is.na(a$low)!=is.na(revised$low)
stopifnot(sum(changed)==6L,all(a$rho==revised$rho),all(revised$a[changed]=="45" & revised$b[changed]=="123"))
old_tests <- old("regional_correlations_primary.tsv")[test=="agreement"]
# The original primary correlation panel omits the central IP-only
# and input-only checks. For these use the archived full measurement
# panel to reconstruct the two independent halves directly.
y <- readRDS(file.path(out,"regional_age_sites.rds"))
audit <- list()
for (i in which(changed)) {
  row <- revised[i]
  suffix <- if (row$scale=="corrected") "" else paste0("_",row$scale)
  tag <- paste0(row$region,"_P21mP7",suffix)
  wanted <- old_tests[region==tag]
  if (nrow(wanted)) {
    expected <- as.numeric(wanted[,.(rho,low,high)])
    source_name <- "independent agreement table"
  } else {
    fields <- c("landmark",paste0(tag,c("_A","_B")))
    v <- read_parquet(file.path(retained,"regional/summary.parquet"),fields)
    input <- v[match(y$landmark,v$landmark),]
    rho <- function(index)cor(rank(input[[2]][index]),rank(input[[3]][index]))
    estimate <- rho(rep(TRUE,nrow(input)))
    removed <- vapply(unique(y$chrom),function(k)atanh(rho(y$chrom!=k)),0)
    k <- length(removed)
    distance <- sd(removed)*(k-1)/sqrt(k)*qt(.975,k-1)
    expected <- c(estimate,tanh(atanh(estimate)+c(-1,1)*distance))
    source_name <- "independent half signals"
  }
  actual <- as.numeric(row[,.(rho,low,high)])
  stopifnot(max(abs(actual-expected))<2e-10)
  audit[[length(audit)+1L]] <- cbind(row,data.table(source=source_name,max_error=max(abs(actual-expected))))
}
print(rbindlist(audit))
write_precise(rbindlist(audit),"verification/chromatin/fields/29i08_intervals.tsv")
