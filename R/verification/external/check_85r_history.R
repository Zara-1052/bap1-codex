# Rscript verification/external/check_85r_history.R
# Independently check archived manifests, historical launcher versions
# and the panels rendered from the new tables. Do not invoke an
# archived shell launcher or write under its old output path.
source("verification/external/region_review.R")
files <- read_tsv(file.path(tab,"portable_files.tsv"))
physical <- vapply(file.path("..",files$research_path),local_object,"")
sha <- function(p) digest::digest(file=p,algo="sha256",serialize=FALSE)
checks <- data.frame(research_path=files$research_path,bytes=file.size(physical),
                     sha256=unname(vapply(physical,sha,"")))
tests <- list(files=compare_tables(checks,files,"portable inputs"))
logs <- file.path(review,"logs")
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/synthesis_region_check")
log <- function(name) readLines(file.path(logs,paste0(name,".log")))
log_names <- sub("[.]log$","",list.files(logs,pattern="[.]log$"))
for (l in log_names) if (tail(log(l),1)!="exit 0") stop("Incomplete log ",l)
for (version in c("replay","checked")) {
  hashes <- grep("^[0-9a-f]{64}  ",log(paste0("check_",version)),value=TRUE)
  stopifnot(length(hashes)==if (version=="replay") 18L else 19L)
  for (line in hashes) {
    f <- substring(line,67L)
    duplicate <- file.path(work,version,basename(f))
    stopifnot(sha(file.path(review,f))==substr(line,1,64),sha(duplicate)==substr(line,1,64))
  }
  cat(version,length(hashes),"archived byte comparisons confirmed\n")
}
for (label in c("design","units")) stopifnot(sha(file.path(work,label,"figure.tsv"))==sha(file.path(tab,"figure.tsv")))
versions <- c(run_pre_shape.sh.source="sources_first",run_pre_plot.sh.source="shape_first",
              run_pre_signs.sh.source="plot_design",plot_design.py.source="plot_design",
              plot_pre_units.py.source="plot_final",plan_initial.md.source="sources_first",
              plan_models.md.source="models_first",plan_shape.md.source="shape_first")
history <- data.frame(program=names(versions),observed=unname(versions))
history$sha256 <- unname(vapply(file.path(logs,names(versions)),sha,""))
for (i in seq_len(nrow(history))) {
  if (!any(startsWith(log(history$observed[i]),history$sha256[i]))) stop(history$program[i]," differs")
}
write_precise(history,"verification/external/85r_versions.tsv")
shell_files <- c(list.files(file.path(review,"code"),pattern="[.]sh$",full.names=TRUE),
                 list.files(logs,pattern="[.]sh[.]source$",full.names=TRUE))
for (p in shell_files) stopifnot(system2("bash",c("-n",p))==0L)
lines <- unlist(lapply(list.files(review,pattern="[.]md$",full.names=TRUE),readLines))
links <- unlist(regmatches(lines,gregexpr("\\]\\([^)]+\\)",lines)))
references <- strsplit(substring(links,3L,nchar(links)-1L),"#",fixed=TRUE)
for (r in references) {
  path <- file.path(review,r[1])
  if (!file.exists(path)) stop("Missing review path ",path)
  if (length(r)>1L) {
    headings <- sub("^#+ ","",grep("^#+ ",readLines(path),value=TRUE))
    if (!r[2] %in% gsub(" ","-",tolower(headings))) stop(r[2])
  }
}
cat(length(references),"review links and",length(log_names),"exit statuses checked\n")
stopifnot(length(references)==109L)
new <- saved("figure.tsv")
stopifnot(all(aggregate(bins~exposure+response,new,sum)$bins==85645L))
m <- matrix(new$pearson_r[!duplicated(new[c("exposure","response")])],2L,byrow=TRUE)
r <- saved("response_rank.tsv")
stopifnot(abs(det(m)-r$det[1])<1e-10)
for (folder in c(tab,file.path(region_review,"figures"))) {
  xml <- reticulate::import("xml.etree.ElementTree",convert=FALSE)
  invisible(xml$parse(file.path(folder,"profiles.svg")))
  paths <- if (folder==tab) "profiles" else c("design","pre_units","profiles")
  for (file in paths) {
    words <- system2("pdftotext",c(file.path(folder,paste0(file,".pdf")),"-"),stdout=TRUE)
    stopifnot(any(grepl("85,645",words,fixed=TRUE)),any(grepl("Female batch 2",words,fixed=TRUE)))
    if (file=="profiles") stopifnot(any(grepl("CG changes use percentage points",words,fixed=TRUE)))
  }
}
save_comparison(do.call(rbind,tests),"verification/external/85r_history.tsv")
