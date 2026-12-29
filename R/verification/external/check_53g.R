# Rscript verification/external/check_53g.R
# Tests the pre-selection, not only the numbers of retained windows.
# Replay the historical read-only preparer in memory. No old summaries
# are inputs to 53g. Exact membership, order and word codes.
source("verification/core/compare.R")
source("53_sequence/window_groups.R")
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
sys$path$insert(0L,normalizePath("../investigations/sequence"))
original <- reticulate::py_run_string("
import populations as p
import numpy as np
frames=p.regions()
def samples(c):
    x,m,pos,sub,g,code,shift,other=p.prepare(c,frames)
    return (x.start.to_numpy(), np.array([a+b for a,b in m.keys()]),
          np.column_stack(list(m.values())),sub,g,code,shift,other)
",local=FALSE,convert=FALSE)
ev <- list()
ranks <- read_tsv("53_sequence/tables/quintiles.tsv")
before <- reticulate::py_to_r(original$frames[[1L]])
ev$ranks <- compare_tables(ranks[names(before)],before,"quintiles","id","d14",1e-14)
for (chr in paste0("chr",1:19)) {
  pop <- word_population(chr)
  y <- original$samples(chr)
  stopifnot(identical(names(pop$masks),array_from_file(y[[1L]])))
  a <- data.frame(start=pop$windows$start,pop$masks)
  b <- data.frame(start=array_from_file(y[[0L]]),array_from_file(y[[2L]]))
  names(b) <- names(a)
  ev[[chr]] <- compare_tables(a,b,chr)
  a <- data.frame(sub=pop$sub-1L,region=pop$region-1L,code=pop$code,shift=pop$shift,cg=pop$other_cg)
  b <- as.data.frame(lapply(3:7,function(j) array_from_file(y[[j]])))
  names(b) <- names(a)
  ev[[paste0(chr,"_sites")]] <- compare_tables(a,b,paste0(chr,"_sites"))
  cat(chr,nrow(a),"CpGs checked\n")
}
save_comparison(do.call(rbind,ev),"verification/external/53g.tsv")
