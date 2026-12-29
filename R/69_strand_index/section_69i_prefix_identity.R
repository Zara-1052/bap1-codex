# 69_strand_index/section_69i_prefix_identity.R
# Does a retained C in a raw R1 agree best with the expected deposited strand?
# Unit: a Q20 first-mate event in the first seven million spots.
# Inputs: 69d reconstructed event order and 70b oriented Purkinje profiles.
# Outputs: 69_strand_index/annotated/{tkOx,tkBs,wtOx,wtBs}.rds,
# prefix_qc.tsv and prefix_match.tsv
# Working directory: research/R
# Rscript 69_strand_index/section_69i_prefix_identity.R

suppressPackageStartupMessages(library(dplyr))
source("70_purkinje/strand_profiles.R")
source("shared/precision.R")
root <- "69_strand_index"
out <- file.path(root,"annotated")
dir.create(out,showWarnings=FALSE)
runs <- read.delim(file.path(root,"tables/prefixes.tsv"))$run
labels <- c("tkOx","tkBs","wtOx","wtBs")
stopifnot(identical(runs,paste0("SRR13665",c(299,300,291,297))))
block_size <- 500000L
data.table::setDTthreads(1L)

# 1. Preserve every repeated 40-base placement over the Q20 cutoff.
# A later sensitivity restricts the same events to 64 matching bases.
# 'first' was set in the original read order before that restriction.
load_events <- function(run) {
  x <- readRDS(file.path(root,"prefix",paste0(run,".rds")))
  x %>% filter(q20) %>% select(chr,pos,strand,y,first,offset,read,strict) %>%
       mutate(first=as.integer(first),block=read %/% block_size)
}
calls <- setNames(lapply(runs,load_events),labels)
print(head(calls$tkOx))
print(vapply(calls,nrow,0L))

# 2. Every observed C has one dyad key. Use row 1 for its plus
# strand, 2 for its minus strand. Look up the other strand again
# at that same dyad. Do not fill missing measurements with zero.
add_profile <- function(events,grid) {
  i <- match(events$pos,grid$pos)
  if (anyNA(i)) stop("Missing reference dyad ",events$pos[which(is.na(i))[1]])
  for (side in c("same","opp")) {
    strand <- if (side=="same") 1L+events$strand else 2L-events$strand
    for (k in seq_along(pc_stages)) {
      m <- grid$raw[cbind(i,strand,k,1L)]
      h <- grid$raw[cbind(i,strand,k,2L)]
      key <- paste0(pc_stages[k],side)
      events[[paste0(key,"m")]] <- m
      # The input and the historical channel sum are single precision.
      events[[paste0(key,"s")]] <- float32(m+h)
    }
  }
  events
}
annotated <- list()
for (number in 1:19) {
  grid <- pc_grid(paste0("chr",number))
  this <- lapply(calls,function(x) add_profile(x[x$chr==number, ],grid))
  annotated[[number]] <- this
  cat("chr",number," ",sum(vapply(this,nrow,0L))," Q20 hits\n",sep="")
}
example <- annotated[[1]]$tkOx
print(head(example[complete.cases(example[c("tksamem","tkoppm")]),c("pos","strand","y","tksamem","tkoppm")]))

# 3. Track drift during sequencing and across cycles. The rate
# denominator includes every event in that bin. The deposited
# averages each use the recorded values available in their own channel.
qc_bins <- function(data,field) {
  data %>% group_by(bin=.data[[field]]) %>%
    summarise(n=n(),rate=mean(y),unique=mean(first),
          tk_s=mean(tksames,na.rm=TRUE),wt_s=mean(wtsames,na.rm=TRUE),
          tk_m=mean(tksamem,na.rm=TRUE),wt_m=mean(wtsamem,na.rm=TRUE),.groups="drop") %>%
    mutate(by=field)
}
# 4. For a strand comparison, use only first observations and
# require the same *two* reference values under either orientation.
# rho here is a Pearson correlation. mad is the mean absolute gap.
orientation <- function(x,stage,mark) {
  same <- x[[paste0(stage,"same",mark)]]
  opposite <- x[[paste0(stage,"opp",mark)]]
  observed <- x$first==1 & is.finite(same) & is.finite(opposite)
  y <- x$y[observed]
  score <- function(v,side) {
    z <- v[observed]
    data.frame(ref=stage,mark,strand=side,n=length(y),raw_mean=mean(y),
           ref_mean=mean(z),rho=cor(z,y),mad=mean(abs(z-y)))
  }
  bind_rows(score(same,"same"),score(opposite,"opp"))
}
diagnostics <- agreement <- list()
for (i in seq_along(runs)) {
  name <- labels[i]
  rows <- bind_rows(lapply(annotated,"[[",name))
  stopifnot(nrow(rows)==nrow(calls[[name]]),!is.unsorted(rows$chr))
  saveRDS(rows,file.path(out,paste0(name,".rds")))
  first <- filter(rows,first==1)
  tags <- list(all=rows,first=first)
  for (tag in names(tags)) {
    diagnostics[[paste(name,tag)]] <- bind_rows(lapply(c("block","offset","strand","chr"),
              function(field) qc_bins(tags[[tag]],field))) %>% mutate(assay=name,subset=tag)
  }
  for (stage in pc_stages) for (mark in c("m","s")) {
    agreement[[paste(name,stage,mark)]] <- data.frame(run=runs[i],assay=name,orientation(rows,stage,mark))
  }
}
matched <- bind_rows(agreement)
qc <- bind_rows(diagnostics)
print(matched %>% filter(ref==substr(assay,1,2),mark==ifelse(endsWith(assay,"Ox"),"m","s")))
write_precise(qc,file.path(out,"prefix_qc.tsv"))
write_precise(matched,file.path(out,"prefix_match.tsv"))
cat("Saved all event annotations and",nrow(matched),"orientation checks in",out,"\n")
