# 68_sites/section_68ns02_common_observations.R
# How much of each original age comparison survives nanopore coverage?
# Unit: one 500 bp window, then an eligible dyad in any normal gain or loss.
# Inputs: 68ns01 linked counts, 45l screened windows.
# Outputs: coverage_chrom.tsv.gz, coverage.tsv, age_sites.rds and age_support.tsv.
# Working directory: research/R
# Rscript 68_sites/section_68ns02_common_observations.R

suppressPackageStartupMessages(library(dplyr))
source("68_sites/linked_counts.R")
windows <- readRDS("45_acquisition/tables/windows.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Count every candidate tile, even when none of its sites survive.
# Exact assembly transfer, an unmasked CpG and usable calls are three
# separate restrictions. More stringent depth and positive total are
# alternatives to each other once all eight depths reach five.
site_support <- function(chr) {
  d <- linked_chrom(chr)
  adequate <- d$minimum>=5L
  filters <- list(full=rep(TRUE,length(adequate)),exact=d$exact,visible=d$visible,
    covered=d$minimum>0L,primary=adequate,min10=d$minimum>=10L,
    positive=adequate & d$modified>0L,mod5=adequate & d$modified>=5L)
  sizes <- lapply(filters,function(pass) tabulate(d$region[pass],length(d$start)))
  stopifnot(min(sizes$full)>=5L)
  records <- lapply(seq_len(nrow(nano_screens)),function(i) {
    take <- d$masks[,i]
    base <- sizes$full[take]
    rows <- lapply(sizes,function(z) {
      n <- z[take]
      c(base_tiles=length(n),base_dyads=sum(base),dyads=sum(n),present=sum(n>0),
        tiles2=sum(n>=2),dyads2=sum(n[n>=2]),tiles5=sum(n>=5),complete=sum(n==base),one=sum(n==1))
    })
    data.frame(chrom=chr,group=nano_screens$group[i],split=nano_screens$split[i],
               stage=names(rows),do.call(rbind,rows),row.names=NULL)
  })

  # 2. Make one slim panel for analyses restricted to the tails.
  # Keep each position once, with all applicable screens on that row.
  labels <- d$masks[,tail_labels]
  assigned <- rowSums(labels)>0L
  stopifnot(all(d$start[assigned]==windows$start[windows$chrom==chr]),
            sum(assigned)==sum(windows$chrom==chr))
  keep <- which(usable_sites(d$region,adequate) & assigned[d$region])
  tile <- d$region[keep]
  selected <- list(chrom=rep(match(chr,autosomes),length(keep)),start=d$start[tile],gc=d$gc[tile],
         words=d$words[keep],shift=d$shift[keep],pos=d$pos[keep],pos39=d$pos39[keep],
         inverted=d$inverted[keep],lab=d$lab[keep,,,drop=FALSE],raw=d$raw[keep,,,,drop=FALSE],
         masks=labels[tile,,drop=FALSE])
  cat(chr,sum(assigned),"candidate windows,",length(keep),"eligible CpGs\n")
  list(records=bind_rows(records),selected=selected)
}
parts <- parallel::mclapply(autosomes,site_support,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
coverage_chrom <- bind_rows(lapply(parts,"[[","records"))
coverage <- coverage_chrom %>% group_by(group,split,stage) %>%
  summarise(across(where(is.numeric),sum),.groups="drop")
print(filter(coverage,group=="all"))
write_precise(coverage_chrom,file.path(nano_site_tables,"coverage_chrom.tsv.gz"))
write_precise(coverage,file.path(nano_site_tables,"coverage.tsv"))

# 3. Fold chromosomes into a single panel, preserving the order of
# sites within a window, strands within a library and samples within age.
each <- lapply(parts,"[[","selected")
combined <- lapply(names(each[[1]]),function(field) {
  x <- lapply(each,"[[",field)
  if (is.null(dim(x[[1]]))) return(unlist(x,use.names=FALSE))
  shape <- dim(x[[1]])
  z <- do.call(rbind,lapply(x,function(a) matrix(a,nrow(a))))
  dim(z) <- c(nrow(z),shape[-1])
  dimnames(z) <- dimnames(x[[1]])
  z
})
names(combined) <- names(each[[1]])
combined$region <- combined$chrom*1000000L+combined$start%/%500L
stopifnot(!is.unsorted(combined$region),all(combined$pos%/%500L==combined$start%/%500L))
support <- bind_rows(lapply(tail_labels,function(label) {
  use <- combined$masks[,label]
  data.frame(label,sites=sum(use),tiles=n_distinct(combined$region[use]))
}))
print(support[1:8,])
write_precise(support,file.path(nano_site_tables,"age_support.tsv"))
saveRDS(combined,file.path(nano_site_tables,"age_sites.rds"))
cat("Saved",length(combined$pos),"distinct tail sites in",nano_site_tables,"\n")
