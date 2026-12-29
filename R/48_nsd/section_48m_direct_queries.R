# 48_nsd/section_48m_direct_queries.R
# Can the window scores be recovered from individual BigWig queries?
# Unit: one sampled window, then all windows in common matching strata.
# Inputs: 48i files, 46d mapping, 53e/f flanks, 48k window grid and 48l effects.
# Outputs: 48_nsd/tables/{verification,direct_queries,independent_matching}.tsv
# Working directory: research/R
# Rscript 48_nsd/section_48m_direct_queries.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/formats.R")
source("shared/older_dyads.R")
tables <- "48_nsd/tables"
x <- readRDS(file.path(tables,"windows.rds"))
files <- read.delim(file.path(tables,"nsd_cg_download.tsv"))
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/inside_genes")
groups <- c("ncwt","ncko")
seed <- 1827L
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(seed)
data.table::setDTthreads(1L)

# 1. Sample up to six windows per chromosome and category. Some
# windows lack a reference match, some have reversed coordinates and
# some lose a strand. Deduplicate the selected IDs after the four draws.
sample_windows <- function(x) {
  rows <- list()
  for (chr in paste0("chr",1:19)) {
    i <- which(x$chrom==chr)
    options <- list(i[x$n[i]==x$shared[i]],i[x$shared[i]<x$aligned[i]],
                    i[x$reversed[i]>0],i[x$aligned[i]<x$n[i]])
    draws <- lapply(options,function(v) {
      at <- array_from_file(rng$choice(length(v),min(6L,length(v)),replace=FALSE))
      v[at+1L]
    })
    rows[[chr]] <- sort(unique(unlist(draws)))
  }
  rows
}
by_chr <- sample_windows(x)
print(lengths(by_chr))

# 2. Return to the BigWig, bypassing the 17-state lookup. Query
# each mapped dyad as two adjacent bases. Keep both values in a
# group only when all four are finite across the two groups.
query_windows <- function() {
  decoder <- reticulate::import("pyBigWig",convert=FALSE)
  tracks <- setNames(lapply(groups,function(g) {
    name <- files$file[grepl(paste0("_",g,"_"),files$file)]
    stopifnot(length(name)==1L)
    decoder$open(file.path(folder,name))
  }),groups)
  on.exit(for (track in tracks) track$close())
  direct <- list()
  for (chr in names(by_chr)) {
    pos <- readRDS(file.path("53_sequence/grid",paste0(chr,".rds")))$pos
    exact <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))
    mapping <- read_dyad_map(chr)$reciprocal
    for (j in by_chr[[chr]]) {
      row <- x[j, ]
      inside <- pos>=row$start & pos<row$start+500L
      loci <- pos[inside & exact]
      p <- mapping[match(loci,mapping$mm10), ]
      stopifnot(sum(inside)==row$n,nrow(p)==row$aligned,all(p$mm10==loci),sum(p$strand=="-")==row$reversed)
      measured <- lapply(tracks,function(track) {
        values <- matrix(NA_real_,nrow(p),2L)
        for (k in seq_len(nrow(p))) {
          left <- as.integer(p$mm9[k])
          obs <- unlist(reticulate::py_to_r(track$values(chr,left,left+2L)))
          values[k, ] <- if (p$strand[k]=="+") obs else rev(obs)
        }
        values
      })
      use <- complete.cases(measured[[1]],measured[[2]])
      stopifnot(sum(use)==row$shared)
      d <- data.frame(chrom=chr,start=row$start,n=row$n,aligned=nrow(p),
                      reversed=sum(p$strand=="-"),shared=sum(use))
      for (g in groups) {
        scores <- measured[[g]][use, ,drop=FALSE]
        fields <- paste0(g,c("_raw","_forward","_reverse"))
        expected <- as.numeric(row[1,fields])
        z <- c(mean(scores),colMeans(scores))
        stopifnot(all(is.na(z)==is.na(expected)),all(abs(z-expected)<=2e-12,na.rm=TRUE))
        d[fields] <- as.list(z)
      }
      direct[[as.character(j)]] <- d
    }
    cat(chr,length(by_chr[[chr]]),"window checks\n")
  }
  bind_rows(direct)
}
checked <- query_windows()
write_precise(checked[1:6],file.path(tables,"verification.tsv"))
write_precise(checked,file.path(tables,"direct_queries.tsv"))
print(colSums(checked[3:6]))

# 3. Refit the first KR-versus-Ac comparison from group counts,
# without using individual window weights. Each common stratum has
# mass equal to its smaller arm. No mouse-level replicates are implied.
eligible <- x %>% filter(gain11,n==shared,xor(flag_both,flag_ac_loss)) %>%
  mutate(delta=100*(ncko_raw-ncwt_raw),p12=floor(p1211/5),adult=floor(adult11/5),
         gc_bin=floor(gc/25),density=cut(n,c(4,6,9,14,Inf),labels=FALSE),overall=1)
specs <- list(unweighted="overall",trajectory=c("p12","adult"),
              trajectory_sequence=c("p12","adult","gc_bin","density"))
main <- read.delim(file.path(tables,"contrasts.tsv")) %>%
        filter(fold=="11",support=="complete",left=="KR",right=="Ac")
check <- bind_rows(lapply(names(specs),function(model) {
  counts <- eligible %>% group_by(across(all_of(specs[[model]]))) %>%
    summarise(mass=min(sum(flag_both),sum(!flag_both)),gap=mean(delta[flag_both])-mean(delta[!flag_both]),
              .groups="drop") %>% filter(mass>0)
  estimate <- weighted.mean(counts$gap,counts$mass)
  original <- main$change_raw[main$model==model]
  stopifnot(length(original)==1L,abs(estimate-original)<1e-9)
  data.frame(model,strata=nrow(counts),mass=sum(counts$mass),estimate,original)
}))
print(check)
write_precise(check,file.path(tables,"independent_matching.tsv"))
cat(nrow(checked),"track queries and",nrow(check),"independent estimates saved in",tables,"\n")
