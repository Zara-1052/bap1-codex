# Replay all patch operations only in private copies. Check the
# relocated inputs, then use the independently regenerated numerical
# calculations for the biological claims, including the older lab selection.
source("verification/contacts/compare.R")
audit <- "../reviews/audit_contacts"
paper <- "../paper"
tools <- Sys.getenv("BAP1_PYTHON","/data2/codex/work/environments/astra/bin/python")
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
repo <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
hash <- function(path) digest::digest(file=path,algo="sha256")
patches <- c(first=file.path(audit,"original_four.patch"),second=file.path(audit,"replay.patch"),
             renamed=file.path(paper,"current_paths.patch"))
copies <- lapply(patches,function(file) sub("^--- a/","",grep("^--- a/",readLines(file),value=TRUE)))
stopifnot(all(lengths(copies)==c(4L,3L,14L)))
root <- tempfile("patches_")
dir.create(root)
copy_source <- function(file) {
  destination <- file.path(root,file)
  dir.create(dirname(destination),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(file.path("..",file),destination))
}
files <- unique(c(unlist(copies),"paper/paths.py","reviews/audit_contacts/live/verified.tsv",
       "reviews/audit_contacts/archive/direction_summary.tsv","investigations/contacts/code/common.py"))
invisible(lapply(files,copy_source))
apply_private_patch <- function(path,reverse=FALSE) {
  options <- c("--batch","--fuzz=0",if (reverse) "-R" else "--forward","-p1","-d",shQuote(root),
               "-i",shQuote(normalizePath(path)))
  stopifnot(system2("patch",options)==0L)
}
scope <- function(name,which) data.table(version=name,file=which,sha256=unname(vapply(file.path(root,which),hash,"")))
# The nuclear source subsequently added a pinned 171-region digest.
# Recreate the four-file patch target in scratch. Its reverse must
# recover the full earlier source bytes by the recorded digest.
panel <- file.path(root,"investigations/nuclear/panels.py")
text <- readLines(panel)
from <- which(startsWith(text,"# The lab reorganized"))
to <- which(startsWith(text,"EXPECTED_MEGA="))
text <- c(head(text,from-1L),
  "LABDOMAIN=Path(os.environ.get('MEGAENHANCER_RESULTS', L/'hic/cool/exploratory/megaenhancer_report/results'))",
  text[(to+1L):length(text)])
writeLines(text[!grepl("==EXPECTED_MEGA",text,fixed=TRUE)],panel)
original_log <- readLines(file.path(audit,"test_replay.log"))
initial <- scope("loaded",files)
stages <- list(initial)
for (name in c("first","second")) {
  apply_private_patch(patches[[name]],TRUE)
  stages[[name]] <- scope(name,copies[[name]])
  if (name=="first") {
    first <- stages[[name]]
    for (i in seq_len(nrow(first))) {
      entry <- original_log[endsWith(original_log,first$file[i])]
      stopifnot(length(entry)>=1L,any(startsWith(entry,first$sha256[i])))
    }
  }
  apply_private_patch(patches[[name]],FALSE)
  stopifnot(all(scope("restored",files)$sha256==initial$sha256))
}
# Generate the exact text patch with the original formatting utility.
# Its only write target is now a private copy under root/paper.
generator <- file.path(root,"paper/paths.py")
stopifnot(system2(tools,c("-B",shQuote(generator)))==0L)
updated <- file.path(root,"paper/current_paths.patch")
stopifnot(hash(updated)==hash(patches[["renamed"]]))
apply_private_patch(updated)
stages$renamed <- scope("renamed",copies$renamed)
stopifnot(all(stages$renamed$sha256!=initial$sha256[match(stages$renamed$file,initial$file)]))
fwrite(rbindlist(stages),"verification/contacts/31q9_patches.tsv",sep="\t")

# Reproduce the missing manifest failure, then recheck original and
# revised 4G summaries including the additional accepted source digest.
script <- file.path(root,"reviews/audit_contacts/compare_replay.py")
unresolved <- suppressWarnings(system2(tools,c("-B",shQuote(script)),stdout=TRUE,stderr=TRUE))
stopifnot(attr(unresolved,"status")==1L,any(grepl("FileNotFoundError",unresolved)),
          any(grepl("archive/direction_files.tsv",unresolved)))
copy_source("reviews/audit_contacts/archive/direction_files.tsv")
revised <- file.path(root,"latest")
dir.create(revised)
info <- fread(file.path(audit,"archive/direction_files.tsv"))
id <- endsWith(info$path,"F4G_k27me3_pc1_by_cko_direction.csv")
latest <- file.path(lab,"hic/cool/paper/Figure4_development/results",basename(info$path[id]))
info[id,c("path","bytes","sha256"):=list(latest,file.size(latest),hash(latest))]
fwrite(info,file.path(revised,"direction_files.tsv"),sep="\t")
summary <- fread("33_compartments/tables/direction_summary.tsv")
stopifnot(all(summary$source_direction!=summary$revised_direction))
summary[,source_direction:=revised_direction]
summary[,revised_direction:=NULL]
write_precise(summary,file.path(revised,"direction_summary.tsv"),digits=10L)
stopifnot(system2(tools,c("-B",shQuote(script),shQuote(revised)))==0L)

# Both old directory prefixes and the loop filename changed, while
# the dated overlap run ID containing "diffhic3x3" stayed fixed.
record <- fread("../investigations/contacts/results/map_files.tsv",integer64="double")
paths <- gsub("/diffhic_troubleshoot/","/edger_differential/loops_edger/",record$path,fixed=TRUE)
paths <- gsub("diffhic_3x3_loops_","edger_3x3_loops_",paths,fixed=TRUE)
paths <- sub("^/data2/rs_256",lab,sub("^/data2/codex/repos",repo,paths))
record[,current_path:=paths]
record[,now_bytes:=file.size(current_path)]
record[,present:=!is.na(now_bytes) & now_bytes>0]
record[,same_size:=now_bytes==bytes]
print(record[,.(n=.N,observed=sum(present),same_size=sum(same_size,na.rm=TRUE))])
print(record[!present | !same_size,.(path,bytes,now_bytes)])
stopifnot(nrow(record)==26L)
fwrite(record,"verification/contacts/31q9_paths.tsv",sep="\t",na="NA")
# The date-specific raw selection is checked independently in 30e
# against pre-revision counts. Current filenames alone cannot verify it.
models <- fread("30_loops/tables/refit_summary.tsv")[rule=="historical"]
reference <- fread("../investigations/contacts/results/loop_reproduction_source.tsv")
fresh <- models[,.(age,res_kb=kb,n_input=n_selected,n_masked=n_mask,n_low=low,n_fit=n_test,n_up=up,n_down=down)]
# The raw universe admitted nonautosomal candidates before masking.
# 30b/count selection excludes them earlier. Reconstruct full n_input.
for (stage in c("adult","P13")) {
  candidates <- fread(file.path("30_loops/tables",paste0(stage,"_candidates.tsv.gz")))
  for (res in c(5L,10L,25L)) {
    n0 <- candidates[historical==TRUE & resolution==res*1000L,.N]
    fresh[age==stage & res_kb==res,c("n_input","n_masked"):=list(n0,n0-n_low-n_fit)]
  }
}
panels <- fread("37_nuclear/tables/panel_overlap.tsv")
expected <- fread("../investigations/nuclear/results/panel_overlap.tsv")
checks <- list(check_columns(fresh,reference,"older loop refits",c("age","res_kb"),fields=names(fresh)),
          check_columns(panels,expected,"relocated panel overlaps","panel",
             exact=setdiff(names(expected),"mean_width"),tolerance=1e-9))
stopifnot(all(reference$diff_calls==0L))
write_comparisons(checks,"31q9.tsv")
