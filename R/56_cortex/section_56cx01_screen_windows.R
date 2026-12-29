# 56_cortex/section_56cx01_screen_windows.R
# Does cortical loss of Dnmt3a change the sites that normally gain modified CG?
# Unit: a cortical library on both strands at one mm10 CpG within a 500 bp window.
# Inputs: 46e Li metadata, 56f retained directional sources, 53g eligible windows.
# Outputs: 56_cortex/chromosomes/chr*.rds and tables/{libraries,assignments,screen_coverage}.tsv.
# Working directory: research/R
# Rscript 56_cortex/section_56cx01_screen_windows.R

suppressPackageStartupMessages(library(dplyr))
source("56_cortex/cortical_selection.R")
dir.create(cortex_tables,recursive=TRUE,showWarnings=FALSE)
dir.create(cortex_folder,recursive=TRUE,showWarnings=FALSE)
manifest <- read.delim("46_ring_dna/tables/li_methylc_sources.tsv")
files <- read.delim(file.path(direction_tables,"li_sources.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. The six P0 controls are single donors. Each P39 library pools
# two donors. Keep the older accessions without published outcomes
# outside the twelve-library design.
libraries <- manifest %>% filter(published) %>%
  inner_join(files,by=c("gsm"="sample"),relationship="one-to-one")
unused <- anti_join(manifest,libraries,by="gsm")
print(unused[c("gsm","title")])
label <- rep(c("P39_Control","P39_Dnmt3a_cKO","P0_Control","P0_Dnmt3a_cKO"),c(2,2,6,2))
titles <- paste0("MethylC-seq_",label,"_rep",sequence(c(2L,2L,6L,2L)))
stopifnot(identical(libraries$gsm,li_samples),identical(libraries$title,titles),
        all(libraries$assembly=="mm10"),all(grepl("Sex: male",libraries$sample,fixed=TRUE)),
        all(libraries$pooled==c(rep(2,4),rep(1,8))))
# Only compact strand arrays remain here. 56f checks the counts
# after pooling them against the earlier dyad grid.
if (any(libraries$use_raw)) stop("Build the strand arrays in 56f before using replacement allC inputs")
for (j in seq_len(nrow(libraries))) {
  if (digest::digest(file=libraries$path[j],algo="sha256")!=libraries$hash[j]) {
    print(libraries[j,c("gsm","path","hash")])
    stop("Changed cortical source")
  }
}
print(libraries[c("gsm","title","pooled","series")])
write_precise(libraries,file.path(cortex_tables,"libraries.tsv"))

# 2. For screen 11, controls 1, 3 and 5 at P0 and control 1 at P39
# classify locations. All genotype comparisons use other controls.
roles <- bind_rows(lapply(age_screens,function(screen) {
  selection <- cortical_roles(screen)
  groups <- c(list(select_P0=selection$young,select_P39=selection$late),selection$test)
  data.frame(split=screen,sample=li_samples[unlist(groups,use.names=FALSE)],
           role=rep(names(groups),lengths(groups)))
}))
print(filter(roles,split=="11"))
write_precise(roles,file.path(cortex_tables,"assignments.tsv"))

# 3. Require the same control coverage even under cerebellar selection.
# Restrict to five qualifying sites and the 4 kb clearance from 53g.
# The two tissue labels change the genomic selection alone.
assemble_cortex <- function(chr) {
  panel <- word_population(chr)
  n_sites <- length(panel$sub)
  calls <- array(0L,c(n_sites,12L,2L,2L),dimnames=list(NULL,li_samples,c("plus","minus"),c("m","n")))
  for (j in seq_along(li_samples)) {
    raw <- read_npz(libraries$path[j],chr)[[chr]]
    stopifnot(nrow(raw)==length(panel$grid))
    calls[,j,,] <- raw[panel$sub,,]
  }
  stopifnot(min(calls)>=0L,all(calls[,,,"m"]<=calls[,,,"n"]))
  total <- calls[,,1,]+calls[,,2,]
  region <- panel$region
  windows <- panel$windows[c("chrom","start","n","wide")]
  screen <- screening_values(total[,,"n"],total[,,"m"],region,windows)
  names <- as.vector(outer(cortex_groups,age_screens,paste0))
  previous <- panel$masks[names]
  stopifnot(all(lengths(previous)==nrow(windows)))
  sites <- data.frame(grid=panel$sub,pos=panel$grid[panel$sub],region,code=panel$code,shift=panel$shift)
  data <- list(sites=sites,windows=windows,screen=screen,cerebellum=previous,calls=calls)
  if (chr=="chr1") {
    print(head(cbind(windows,eligible=screen$good,n_li=screen$count,screen$change)))
    print(head(sites[screen$valid,]))
  }
  saveRDS(data,file.path(cortex_folder,paste0(chr,".rds")),compress="gzip")
  rows <- list()
  for (split in age_screens) for (group in cortex_groups) {
    a <- cortex_flags(data,"cortex",group,split)
    b <- cortex_flags(data,"cerebellum",group,split)
    rows[[length(rows)+1L]] <- data.frame(chrom=chr,split,group,sites=n_sites,
      eligible_sites=sum(screen$valid),eligible_windows=sum(screen$good),cortex=sum(a),cerebellum=sum(b),
      common=sum(a & b),cortex_only=sum(a & !b),cerebellum_only=sum(b & !a))
  }
  cat(chr,n_sites,"sites and",sum(screen$good),"eligible windows\n")
  bind_rows(rows)
}
parts <- parallel::mclapply(autosomes,assemble_cortex,mc.cores=workers)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
summary <- bind_rows(parts)
print(summary %>% group_by(group,split) %>% summarize(across(c(cortex,cerebellum,common),sum),.groups="drop"))
write_precise(summary,file.path(cortex_tables,"screen_coverage.tsv"))
cat("Saved the selected counts and both control screens in",cortex_folder,"\n")
