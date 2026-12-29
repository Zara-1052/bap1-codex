# Rscript verification/external/check_84c.R
# Require every site in genomic order. The review averaged percentages
# in float64. Allow 1e-10 for summation order plus 5.01e-11 relative
# for its .11g tables. Independently check the study's 1e-5 point
# threshold against all float32 profiles in 81d, including missing T5.
source("verification/core/compare.R")
source("84_spatial_recount/direct_cytosines.R")
data.table::setDTthreads(1L)
old <- "../reviews/synthesis_recount/results"
proof <- "verification/external/iterations/84/reads"
read_capture <- function(name) read_parquet(file.path(proof,paste0(name,".parquet")))
files <- function(folder) data.table::fread(file.path(folder,"sources.tsv"),sep="\t",
                                           colClasses=c(mtime="character"),data.table=FALSE)
tests <- list()
tests$inputs <- compare_tables(files(audit_tables),read_capture("sources"),"inventory")
tests$original <- compare_tables(files(audit_tables),files(old),"reported files")
chosen <- read_tsv(file.path(audit_tables,"direct_loci.tsv"))
tests$selected <- compare_tables(chosen,read_capture("direct_loci"),"draw and weights")
tests$locations <- compare_tables(chosen,file.path(old,"direct_loci.tsv"),"selected text",NULL,"w",0,5.01e-11)
data <- read_tsv(file.path(audit_tables,"direct.tsv.gz"))
member <- readRDS(file.path(audit_tables,"direct_positions.rds"))
hash <- function(x) digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),
                                    algo="sha256",serialize=FALSE)
location <- data.frame(data[c("row","zone")],do.call(rbind,lapply(member,function(x) vapply(x,hash,""))))
tests$positions <- compare_tables(location,file.path(proof,"members.tsv"),"ordered positions")
measure <- grep("^(M[0-9]|H[0-9]|T[0-9]|T5_|.+_(ctrl|mut)$)",names(data),value=TRUE)
tests$direct <- compare_tables(data,read_capture("direct"),"averages",NULL,measure,1e-10)
tests$text <- compare_tables(data,file.path(old,"direct.tsv.gz"),"printed averages",NULL,measure,1e-10,5.01e-11)
fields <- setdiff(names(data),c("row","zone","extra_CGs_without_legacy"))
by_band <- lapply(split(data,data$zone),function(d) {
  original <- panel_dna(d$zone[1])
  linked <- original[match(d$row,original$row), ]
  stopifnot(all(linked$row==d$row))
  dplyr::bind_rows(lapply(fields,function(key) {
    a <- d[[key]]
    b <- linked[[key]]
    stopifnot(identical(is.na(a),is.na(b)))
    gap <- abs(a-b)
    if (!key %in% measure) stopifnot(all(gap==0))
    data.frame(zone=d$zone[1],key,n=sum(is.finite(gap)),largest=max(gap,na.rm=TRUE),
               unequal=sum(gap>1e-5,na.rm=TRUE),worst=d$row[which.max(gap)])
  }))
})
summary <- dplyr::bind_rows(by_band)
print(summary[which.max(summary$largest), ])
cat(sum(summary$n),"finite profile fields checked\n")
write_precise(summary,"verification/external/84c_profile.tsv")
differences <- summary[setdiff(names(summary),"worst")]
tests$errors <- compare_tables(differences,read_capture("direct_checks"),"checks",c("zone","key"),"largest",1e-10)
tests$printed <- compare_tables(differences,file.path(old,"direct_checks.tsv"),"printed checks",c("zone","key"),"largest",1e-10)
stopifnot(sum(differences$unequal)==0,sum(data$extra_CGs_without_legacy)==0)
save_comparison(do.call(rbind,tests),"verification/external/84c.tsv")
