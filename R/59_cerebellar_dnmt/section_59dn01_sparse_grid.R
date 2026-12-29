# 59_cerebellar_dnmt/section_59dn01_sparse_grid.R
# Where can sparse cerebellar Dnmt3a libraries test a directional prediction?
# Unit: an mm10 CpG with an exact mm9 context and independent region labels.
# Inputs: 56ga02 processed Gabel releases, 56d He strands, 53d–g profiles and windows.
# Outputs: 59_cerebellar_dnmt/chromosomes/chr*.rds and tables/scores.tsv.gz,
# inputs.tsv, derived.tsv, eligible.tsv and site_coverage.tsv.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn01_sparse_grid.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/cerebellar_profiles.R")
dir.create(dnmt_tables,recursive=TRUE,showWarnings=FALSE)
dir.create(dnmt_chromosomes,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
gabel <- read.delim(file.path(gabel_tables,"gabel_files.tsv"))
sources <- read.delim(file.path(gabel_tables,"gabel_inputs.tsv"))
quality <- read.delim(file.path(gabel_tables,"gabel_support.tsv"))
young <- read.delim("56_direction/tables/files_WGBS.tsv")[1:2,]
he_study <- subset(read.delim("45_acquisition/tables/TAB_files.tsv"),week==7 & assay=="WGBS")

# 1. The fifth Gabel table is a normal eight-week reference, separate
# from the four sparse libraries. Leave the younger cortex file unused.
# The two seven-week He animals form a second independent benchmark.
stopifnot(identical(gabel$gsm,sources$gsm),identical(gabel$label[1:5],dnmt_names),
  all(sources$series[1:5]==c(rep("GSE67292",4),"GSE60062")),
  all(sources$age[1:5]==c(rep("10-11 weeks",4),"8 weeks")),all(gabel$source==sources$sha256),
  identical(young$sample,c("GSM4154655","GSM4154659")),identical(he_study$gsm,young$sample),
  all(young$source==he_study$sha256))
files <- data.frame(sample=c(gabel$gsm[1:5],young$sample),label=c(dnmt_names,"He1","He2"),
        path=file.path(c(rep(gabel_grids,5),rep("56_direction",2)),
                paste0(c(gabel$gsm[1:5],young$sample),".rds")),
        sha256=c(gabel$sha256[1:5],young$sha256))
for (i in 1:7) if (file_sha(files$path[i])!=files$sha256[i]) {
  print(files[i,])
  stop("Changed CG input")
}
print(files[1:3])
write_precise(files,file.path(dnmt_tables,"inputs.tsv"))
calls <- setNames(lapply(files$path,readRDS),files$label)

# 2. Form strand differences on the same scale as in 56g. Keep the
# order of reverse complements for the later exact matching test.
biochemistry <- read_preferences()
profiles <- orientation_scores(0:4095,biochemistry)[,c("A","B","TM","D1")]
scores <- data.frame(profiles,word=biochemistry$words,comp=biochemistry$complement,code=0:4095,row.names=NULL)
rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(scores$word)))
stopifnot(all(rc==scores$word[scores$comp+1L]),max(abs(profiles+profiles[scores$comp+1L,]))<1e-12)
print(head(scores))
write_precise(scores,file.path(dnmt_tables,"scores.tsv.gz"))

# 3. Count eligibility before requiring an observed strand. Use
# the same four age assignments throughout, retaining excluded dyads
# in the eligibility totals even if no Gabel library covered them.
assemble_sparse <- function(chr) {
  panel <- word_population(chr)
  exact <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))
  tags <- matrix(0L,nrow(panel$windows),4L,dimnames=list(NULL,age_screens))
  exposure <- list()
  for (screen in age_screens) {
    flags <- dnmt_masks(panel,screen)
    for (group in dnmt_groups) {
      mask <- flags[[group]]
      bit <- bitwShiftL(1L,match(group,dnmt_groups)-1L)
      tags[mask,screen] <- tags[mask,screen]+bit
      selected <- mask[panel$region]
      exposure[[length(exposure)+1L]] <- data.frame(chrom=chr,group,screen,windows=sum(mask),
            grid=sum(selected),exact=sum(selected & exact[panel$sub]))
    }
  }
  # Verify every source's side counts, then retain any position touched
  # by the older series or measured on both sides in the pooled WT.
  raw <- lapply(calls,"[[",chr)
  touched <- paired <- rep(FALSE,length(exact))
  for (j in 1:7) {
    z <- raw[[j]]
    stopifnot(nrow(z)==length(exact),all(z[!exact,,]==0L),all(z[,,1]<=z[,,2]))
    if (j>5) next
    n <- z[,,2]
    both <- n[,1]>0 & n[,2]>0
    any <- n[,1]>0 | n[,2]>0
    row <- quality[quality$chrom==chr & quality$label==dnmt_names[j],]
    stopifnot(nrow(row)==1L,sum(both)==row$paired,sum(any)==row$dyads,
              sum(n)==row$depth,sum(z[,,1])==row$modified)
    if (j<=4L) touched <- touched | any else paired <- both
  }
  i <- which((touched | paired)[panel$sub])
  grid <- panel$sub[i]
  stopifnot(all(exact[grid]))
  select_calls <- function(mice) {
    z <- array(0L,c(length(i),length(mice),2L,2L),
        dimnames=list(NULL,names(raw)[mice],c("plus","minus"),c("m","n")))
    for (k in seq_along(mice)) z[,k,,] <- raw[[mice[k]]][grid,,]
    z
  }
  data <- list(pos=panel$grid[grid],tags=tags[panel$region[i],,drop=FALSE],
        code=panel$code[i],near=panel$shift[i],g=select_calls(1:5),he=select_calls(6:7))
  if (chr=="chr19") print(head(data.frame(pos=data$pos,gain=dnmt_member(data$tags,"gain","11"),
                                          data$g[,,1,"n"])))
  path <- file.path(dnmt_chromosomes,paste0(chr,".rds"))
  saveRDS(data,path)
  summary <- data.frame(chrom=chr,rows=length(i),bytes=file.size(path),sha256=file_sha(path))
  cat(chr,length(i),"sites after requiring a Gabel observation\n")
  list(eligibility=bind_rows(exposure),summary=summary)
}
results <- parallel::mclapply(autosomes,assemble_sparse,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",results[[bad[1]]])
coverage <- bind_rows(lapply(results,"[[","eligibility"))
registry <- bind_rows(lapply(results,"[[","summary"))
eligible <- coverage %>% group_by(group,screen) %>% summarise(across(c(windows,grid,exact),sum),.groups="drop")
print(filter(eligible,screen=="11"))
write_precise(eligible,file.path(dnmt_tables,"eligible.tsv"))
write_precise(coverage,file.path(dnmt_tables,"site_coverage.tsv"))
write_precise(registry,file.path(dnmt_tables,"derived.tsv"))
cat(sum(registry$rows),"observed positions in",dnmt_chromosomes,"\n")
