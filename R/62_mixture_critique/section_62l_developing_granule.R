# 62_mixture_critique/section_62l_developing_granule.R
# Do normal P7 precursor and P21 granule profiles enlarge the attainable DNA contrast?
# Unit    One homologous dyad, summarized within each measured window and age group.
# Inputs  62a,b,d measurements, 62k mapping, He and nanopore selected counts from direction.
# Outputs 62_mixture_critique/tables/laas_{alignment,levels,summary}.tsv, chromosome sums and selected profiles.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62l_developing_granule.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
source("62_mixture_critique/public_dyads.R")
source("62_mixture_critique/unknown_profiles.R")
source("62_mixture_critique/joint_limits.R")
source("62_mixture_critique/developmental_profiles.R")
q <- readRDS(file.path(out,"windows.rds"))
dyads <- readRDS(file.path(out,"dyads.rds"))
atlas <- readRDS(file.path(out,"atlas.rds"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
draws <- readRDS(file.path(out,"draws.rds"))
ranks <- read.delim(file.path(out,"ranks.tsv.gz"))
mapped <- read.delim(file.path(out,"mapped_files.tsv"))
choices <- ranked_members(q,ranks)

# 1. Check the homologous CpG at every stored grid index before extracting
# the two earlier-age measurements. Keep forward and reverse lifts.
n <- length(dyads$index)
calls <- array(0L,c(n,2L,2L),dimnames=list(NULL,age_order,c("modified","depth")))
alternate <- matrix(NA_real_,n,3L,dimnames=list(NULL,c("he7","he79","nanopore")))
alignments <- list()
for (number in 1:19) {
  chr <- autosomes[number]
  where <- which(q$chrom[dyads$index]==number)
  file <- mapped[mapped$chrom==chr,]
  stopifnot(nrow(file)==1L,sha(file$file)==file$sha256)
  grid <- readRDS(file$file)
  index <- dyads$grid[where]+1L
  stopifnot(all(grid$pos10[index]==dyads$pos[where]),identical(grid$ages,age_order))
  counts <- grid$counts[index,,]
  strand <- grid$strand[index]
  stopifnot(all((strand==0)==(grid$pos39[index]<0)),all(counts[strand==0,,]==0))
  calls[where,,] <- counts
  z <- read_direction(file.path("selected",chr),c("pos","he","depth","exact","nano","nano_main"))
  stopifnot(all(z$pos==dyads$pos[where]))
  alternate[where,] <- alternate_references(z)
  depth <- counts[,,"depth"]
  alignments[[chr]] <- data.frame(chrom=chr,n=length(where),mapped=sum(strand!=0),inverted=sum(strand<0),
    with_one=sum(rowSums(depth>=1L)==2L),with_five=sum(rowSums(depth>=5L)==2L),
    with_ten=sum(rowSums(depth>=10L)==2L),extreme_depth=sum(rowSums(depth>100L)>0L))
}
write_precise(do.call(rbind,alignments),file.path(out,"laas_alignment.tsv"))
saveRDS(list(counts=calls,alternate=alternate),file.path(out,"laas_selected.rds"))

# 2. Restrict each analysis to complete coverage. The P7 and P21 records
# each represent one preparation. Extra observations are sensitivity checks.
lab <- measured_percent(dyads$modified,dyads$depth)
mature <- measured_percent(atlas$modified,atlas$depth)
depth <- calls[,,"depth"]
bs <- measured_percent(calls[,,"modified"],depth)
settings <- data.frame(mature=c(rep(c(0,7,12),each=4L),7),additional=c(rep(FALSE,12L),TRUE),
  coverage=c(rep(c("one","five","ten","five100"),3L),"five"))
summaries <- levels <- sums <- list()
for (k in seq_len(nrow(settings))) {
  spec <- settings[k,]
  extra <- if (spec$additional) alternate else alternate[,integer(),drop=FALSE]
  y <- cbind(lab,bs,mature[,seq_len(spec$mature),drop=FALSE],extra)
  minimum <- switch(spec$coverage,one=1L,five=5L,ten=10L,five100=5L)
  ok <- rowSums(depth>=minimum)==2L & rowSums(!is.finite(y))==0L
  if (spec$coverage=="five100") ok <- ok & rowSums(depth>100)==0L
  data <- window_means(dyads$index,y,ok)
  cat(spec$mature,"mature classes, additional",spec$additional,spec$coverage,sum(ok),"dyads\n")

  # 3. Preserve the ranked selection before requiring a shared dyad. The
  # laboratory averages give each sex equal weight. Save individual pools too.
  for (pct in c(100,10)) {
    pairs <- list()
    sizes <- list(A=integer(),B=integer())
    for (code in screens) {
      columns <- list(adult_C=screen_pools(libraries,code,"adult","control"),
                      adult_M=screen_pools(libraries,code,"adult","mutant"),
                      P12_C=screen_pools(libraries,code,"P12","control"),
                      P12_M=screen_pools(libraries,code,"P12","mutant"))
      values <- vapply(columns,function(i) rowMeans(data$means[,i]),numeric(nrow(q)))
      colnames(values) <- c("ctrl","mut","P12","P12mut")
      values <- cbind(values,data$means[,-(1:16)])
      for (arm in c("A","B")) {
        take <- choose_fraction(choices[[paste(code,arm)]],pct)
        keep <- take[data$n[take]>0]
        stopifnot(length(keep)>0L)
        sizes[[arm]] <- c(sizes[[arm]],length(keep))
        sample <- chromosome_means(q$chrom[keep],values[keep,],draws)
        pairs[[code]][[arm]] <- sample$means
        tag <- data.frame(spec,pct=pct,screen=code,arm=arm,row.names=NULL)
        pooled <- data.frame(tag,windows=length(keep),dyads=sum(data$n[keep]),candidates=length(take),
                             t(sample$means[1,]))
        for (name in names(columns)) {
          pooled[paste0(name,c("_F","_M"))] <- as.list(colMeans(data$means[keep,columns[[name]]]))
        }
        levels[[length(levels)+1L]] <- pooled
        colnames(sample$stats)[1] <- "n"
        sums[[length(sums)+1L]] <- data.frame(tag,chrom=1:19,sample$stats,row.names=NULL)
      }
    }
    summaries[[length(summaries)+1L]] <- developmental_limits(pairs,data.frame(spec,pct=pct,row.names=NULL),sizes)
  }
}
combine <- function(d) as.data.frame(data.table::rbindlist(d,fill=TRUE,use.names=TRUE))
summary <- combine(summaries)
print(subset(summary,coverage=="five" & term %in% c("contrast","all_known_gap","all_known_range_extrema")))
write_precise(summary,file.path(out,"laas_summary.tsv"))
write_precise(combine(levels),file.path(out,"laas_levels.tsv"))
write_precise(combine(sums),file.path(out,"laas_chromosome_sums.tsv.gz"))
write_precise(combine(sums),file.path(out,"laas_chromosome_sums_model.tsv.gz"),digits=12L)
cat(nrow(summary),"measurements and interval summaries saved to",out,"\n")
