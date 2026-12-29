# 53_sequence/section_53g_populations.R
# Which regions support sequence comparisons within a normal or chromatin class?
# Unit: a clean mm10 500 bp window with five or more common dyads.
# Inputs: 45a windows, 45l chromatin nominations, 47l ranked genes, 53e word grid.
# Outputs: 53_sequence/populations/chr*.rds and tables/{quintiles,populations,boundary_check}.tsv
# Working directory: research/R
# Rscript 53_sequence/section_53g_populations.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/window_groups.R")
tables <- "53_sequence/tables"
destination <- "53_sequence/populations"
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
pools <- dna_pools()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
tail_panel <- readRDS("45_acquisition/tables/windows.rds")
genes <- data.table::fread("47_progression/tables/switch_genes.tsv.gz",data.table=FALSE,
                            select=c("chrom","start","end","id","d14"))

# 1. Rank the full eligible gene panel using the exported d14 values
# (normal P20 H3K27ac). Break ties in file order, then use right-closed
# quintiles. No mutant outcome contributes to this ranking.
stopifnot(!anyDuplicated(genes$id),all(is.finite(genes$d14)))
genes$ordinal <- rank(genes$d14,ties.method="first")
edges <- quantile(genes$ordinal,probs=0:5/5,type=7)
genes$fifth <- as.integer(cut(genes$ordinal,edges,include.lowest=TRUE,right=TRUE))
print(genes %>% group_by(fifth) %>% summarise(n=n(),min=min(d14),max=max(d14)))
write_precise(genes,file.path(tables,"quintiles.tsv"))

# 2. Chromatin peak classes and expression-independent gene classes
# occupy the same starting population. A site can appear in several
# biological comparisons. Gain and loss of the same mark are disjoint.
assign_regions <- function(chr) {
  raw <- read_500(chr)
  fields <- c("chrom","start","n","wide","clean",paste0("total",0:15),
     unlist(lapply(c("ub","ring","ac","atac","me3"),function(mark) paste0(mark,c("_gain","_loss","_tested")))))
  x <- raw[raw$clean & raw$n>=5,fields]
  masks <- list(all00=rep(TRUE,nrow(x)))
  for (mark in c("ub","ring","ac","atac")) {
    gain <- x[[paste0(mark,"_gain")]]
    loss <- x[[paste0(mark,"_loss")]]
    masks[[paste0(mark,"_gain00")]] <- gain & !loss
    masks[[paste0(mark,"_loss00")]] <- loss & !gain
    if (mark %in% c("ub","ring")) masks[[paste0(mark,"_other00")]] <-
          x[[paste0(mark,"_tested")]] & !gain & !loss
  }
  coding <- genes[genes$chrom==chr, ]
  body <- acetylation_tiles(x$start,coding)
  masks <- c(masks,body)
  restored <- acetylation_tiles(x$start,coding,1L)
  boundary <- data.frame(chrom=chr,group=names(body),original=vapply(body,sum,0),
      restored=vapply(restored,sum,0),changed=unlist(Map(function(a,b) sum(a!=b),body,restored)))
  # 3. Impose the wider clearance for the age screens only. Recompute
  # gain, loss and stability independently before joining the flags.
  panel <- tail_panel[tail_panel$chrom==chr, ]
  join <- match(panel$start,x$start)
  stopifnot(!anyNA(join),all(panel$n==x$n[join]))
  for (i in seq_along(age_screens)) {
    key <- age_screens[i]
    screen <- age_roles(age_folds$early[i],age_folds$late[i],pools)$screen
    pair <- as.matrix(x[paste0("total",screen-1L)])
    delta <- unname(rowMeans(pair[,3:4])-rowMeans(pair[,1:2]))
    masks[[paste0("stable",key)]] <- abs(delta)<=5 & x$wide
    for (group in age_arms) {
      selected <- x$wide & (if (group=="gain") delta>=20 else delta<= -20)
      nominated <- panel[[paste0(group,key)]]
      stopifnot(identical(which(selected),join[nominated]))
      masks[[paste0(group,key)]] <- selected
      for (signal in signal_flags) {
        use <- rep(FALSE,nrow(x))
        use[join] <- panel[[paste0("flag_",signal)]]
        masks[[paste0(group,"_",signal,key)]] <- selected & use
      }
    }
  }
  saveRDS(list(windows=x,masks=masks,full_end=restored),file.path(destination,paste0(chr,".rds")))
  locations <- word_population(chr)
  support <- data.frame(chrom=chr,group_table(masks),windows=vapply(masks,sum,0),
                       dyads=vapply(masks,function(m) sum(x$n[m]),0),row.names=NULL)
  cat(chr,nrow(x),"windows and",length(locations$sub),"CpGs\n")
  list(support=support,boundary=boundary)
}
parts <- parallel::mclapply(paste0("chr",1:19),assign_regions,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
support <- bind_rows(lapply(parts,"[[","support"))
boundary <- bind_rows(lapply(parts,"[[","boundary"))
print(filter(boundary,changed>0))
print(support %>% filter(group %in% c("gain","loss","all")) %>%
       group_by(group,split) %>% summarise(across(c(windows,dyads),sum),.groups="drop"))
write_precise(support,file.path(tables,"populations.tsv"))
write_precise(boundary,file.path(tables,"boundary_check.tsv"))
cat("Saved",nrow(support),"window membership summaries in",tables,"\n")
