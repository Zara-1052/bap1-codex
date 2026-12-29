# Rscript verification/external/check_84k.R
# The historical final audit used two already printed 11-digit
# estimate tables. Preserve its subtraction as well as the connected
# full-precision result. For values below 10 points each prior display
# can shift by up to 5e-11. Allow 2e-10 including solver roundoff.
source("verification/core/compare.R")
source("84_spatial_recount/recount_design.R")
base <- "../reviews/synthesis_recount"
old <- file.path(base,"results")
proof <- "verification/external"
tests <- list()
new <- function(stem) read_tsv(file.path(audit_tables,paste0(stem,".tsv")))
d <- new("refit_vs_recount")
tests$solver <- compare_tables(d,file.path(old,"refit_vs_recount.tsv"),"solvers",
                  c("contrast","stage","zone"),c("refitted","observed","gap"),2e-10)
stopifnot(max(abs(d$gap))<.0001,max(abs(d$refitted))<10,max(abs(d$observed))<10)
centers <- read_tsv(file.path(audit_tables,"repeated_centers.tsv.gz"))
counts <- table(centers$groups)
support <- new("group_support")
final <- readLines(file.path(base,"logs/final.log"))
stopifnot(all(counts==c(8019L,1077L,18L,10L)),
          any(grepl("{1: 8019, 2: 1077, 3: 18, 4: 10}",final,fixed=TRUE)),
          max(new("residual_support")$max_gap)<.01)
for (i in seq_len(nrow(support))) {
  p <- paste0("^",support$group[i]," +",support$entries[i]," +",support$unique_rows[i]," *$")
  stopifnot(any(grepl(p,final)))
}
# The review wrote the source list before later programs appeared
# in discordance/code. Verify every original path and account for
# additions without treating a later file as part of the earlier run.
files <- read_tsv(file.path(old,"input_hashes.tsv"))
path <- ifelse(startsWith(files$path,"/"),files$path,file.path("..",files$path))
sha <- function(f) digest::digest(file=f,algo="sha256",serialize=FALSE)
current <- data.frame(path=files$path,bytes=file.size(path),sha256=unname(vapply(path,sha,"")))
tests$inputs <- compare_tables(current,files,"review inputs")
now <- list.files("../investigations/discordance/code",pattern="[.]py$")
later <- setdiff(now,basename(files$path))
write_precise(data.frame(program=later),file.path(proof,"84k_later.tsv"))
cat(length(now),"current scripts,",length(later),"later than the original manifest\n")
members <- readLines(file.path(base,"review.sha256"))
listed <- sub("^[a-f0-9]+  ","",members)
present <- list.files(base,recursive=TRUE)
new_files <- setdiff(present,c(listed,"review.sha256","logs/delivered.log"))
stopifnot(!length(new_files),length(listed)==50L)
for (i in seq_along(members)) {
  if (sha(file.path(base,listed[i]))!=substr(members[i],1,64)) stop("Changed ",listed[i])
}
for (key in c("source","counts_review","screens","refit_final","verify_final","residual_checked","final"))
  stopifnot("exit=0" %in% readLines(file.path(base,"logs",paste0(key,".log"))))
guides <- list.files(base,pattern="[.]md$",full.names=TRUE)
lines <- unlist(lapply(guides,readLines))
links <- unlist(regmatches(lines,gregexpr("\\]\\([^()]+\\)",lines)))
links <- substring(links,3L,nchar(links)-1L)
local <- links[!grepl("^(#|http:|https:)",links)]
bad <- local[!file.exists(file.path(base,sub("#.*","",local)))]
if (length(bad)) stop("Unresolved historical link ",bad[1])
cat(length(listed),"review files,",length(local),"links,",nrow(files),"audit inputs verified\n")
stopifnot(length(local)==93L,nrow(files)==57L)
save_comparison(do.call(rbind,tests),"verification/external/84k.tsv")
