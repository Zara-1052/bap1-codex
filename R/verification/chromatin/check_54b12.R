source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

reference <- file.path("verification/chromatin/54b_reference",Sys.getenv("BAP1_BIOCHECK","second"))
replayed <- function(name,...) read_tsv(reference,name,...)
historical_log <- function(name) readLines(file.path(study,name))

# Check every invocation in the historical driver without running its
# download clients. Fresh R assay results are compared separately to
# the full-precision intermediate arrays. Hashes here compare Python
# against its own archive and repeated R outputs against supplied R files.
sha <- function(f) digest::digest(file=f,algo="sha256",serialize=FALSE)
driver <- historical_log("rerun.sh")
programs <- grep('^    "\\$PY" -u ',driver,value=TRUE)
names <- sub('^    "\\$PY" -u ([^ ]+) .*$',"\\1",programs)
order <- c("get_tet","get_endpoints","get_hairpin","tet_panel","tet_counts","tet_rates",
           "tet_boundary","tet_compare","tet_residual","tet_source_check","plot_tet",
           "maintenance","hairpin","hairpin_sensitivity","pure_specificity","feasibility","affine")
stopifnot(identical(names,paste0(order,".py")))
roles <- data.table(program=names,command=trimws(programs),
                    stage=rep(c("fetch","assay","geometry"),c(3,12,2)),
                    section=c(rep("54b01",3),"54e01","54e02","54e03","54e03","54b04",
                      "54e03","54b03","54b05","54e04","54e05","54e06","54e07","54b07","54b06"))
roles[,source_sha256:=unname(vapply(file.path(study,program),sha,""))]
roles[,script:=vapply(section,function(tag) {
  chapter <- if (startsWith(tag,"54e")) "54_enzyme_controls" else "54_biochemical_review"
  file <- list.files(chapter,paste0("^section_",tag,"_.*[.]R$"),full.names=TRUE)
  stopifnot(length(file)==1L)
  file
},"")]
write_precise(roles,file.path(checks,"54b12_calls.tsv"))

ledger <- fread(file.path(study,"results.sha256"),header=FALSE,
                col.names=c("expected","name"))
stopifnot(nrow(ledger)==35L,!anyDuplicated(ledger$name))
# The first 33 checks preceded the evoC allocation work.
earlier <- sub(": OK$","",grep(": OK$",historical_log("recalculation.log"),value=TRUE))
final <- sub(": OK$","",grep(": OK$",historical_log("verification.log"),value=TRUE))
stopifnot(identical(earlier,ledger$name[1:33]),identical(final,ledger$name))
legacy <- "verification/external/iterations/54enzyme/controls"
ledger[,archived:=unname(vapply(file.path(study,name),sha,""))]
ledger[,replay:=ifelse(file.exists(file.path(reference,name)),reference,legacy)]
ledger[,replayed:=unname(vapply(file.path(replay,name),sha,""))]
ledger[,earlier_run:=name %in% earlier]
ledger[,fresh_R:=file.path("54_enzyme_controls/tables",name)]
ledger[startsWith(name,"compare/"),fresh_R:=file.path(tables,basename(name))]
ledger[name %in% c("tet_plot.tsv","affine.tsv"),fresh_R:=file.path(tables,name)]
ledger[name %in% c("tet.pdf","tet.png"),fresh_R:=file.path("54_biochemical_review/figures",name)]
ledger[name %in% c("hypothetical.tsv","feasibility.tsv"),
       fresh_R:=file.path("54_biochemical_review/historical",name)]
ledger[,recommended:=fresh_R]
ledger[name %in% c("hypothetical.tsv","feasibility.tsv"),recommended:=file.path(tables,name)]
ledger[name=="hairpin/DNMT3A.tsv",recommended:="54_enzyme_controls/tables/hairpin/palindrome_changes.tsv"]
stopifnot(all(file.exists(ledger$fresh_R)),all(file.exists(ledger$recommended)))
write_precise(ledger,file.path(checks,"54b12_hashes.tsv"))
print(ledger[,.(n=.N,source_match=sum(expected==archived),replay_match=sum(expected==replayed)),
            by=.(replay,earlier_run)])
stopifnot(all(ledger$expected==ledger$archived),all(ledger$expected==ledger$replayed))
cat("All historical driver outputs, including 33 then 35 archived products, match replay hashes.\n")

# Revisit both releases after a clean connected R build. Only timestamps
# change in the PDF, checked as rendered pixels by connected_54b.sh.
corridor <- Sys.getenv("BAP1_COMPARE_54","connected1")
receipts <- file.path("verification/chromatin/54b_reference",corridor)
log <- file.path("logs/chromatin",paste0(sub("connected","connected_54b.",corridor),".log"))
lines <- readLines(log)
commands <- grep("^Rscript ",lines,value=TRUE)
cat("Rscript calls in fresh run",length(commands),"\n")
if (!"Fresh 54b and 54e products match" %in% lines) stop("Check ",log)
input <- readLines(file.path(receipts,"inputs.sha256"))
stopifnot(!any(grepl("54_(enzyme_controls|biochemical_review)/(tables|figures)/",input)),
          !any(grepl("reviews/strand_biology/(hairpin_files|endpoints)[.]tsv",input)))
records <- readLines(file.path(receipts,"outputs.sha256"))
files <- substring(records,67L)
digests <- substring(records,1L,64L)
stopifnot(all(file.exists(files)),all(digests==vapply(files,sha,"")),
          all(setdiff(ledger$fresh_R,"54_biochemical_review/figures/tet.pdf") %in% files))
cat(length(records),"regenerated data files and the rendered PDF match the saved R copies.\n")
