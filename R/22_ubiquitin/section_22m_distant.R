# 22_ubiquitin/section_22m_distant.R
# Is a single chromosome or a Cre-associated interval driving the far signal?
# Unit: a library by chromosome by distance, before whole-chromosome omission.
# Inputs: 22a labels, 22b distances, 22d per-bin H2AK119ub counts and Cre BED.
# Outputs: tables/sensitivity/far_check*.tsv, far_omissions.tsv and far_check_counts.tsv.gz.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22m_distant.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
out <- "22_ubiquitin/tables"
dir <- file.path(out,"sensitivity")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
cre <- read_bed(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"))
meta <- fread(file.path(out,"library_key.tsv"),colClasses=list(character="date"))[
                  mark=="ub" & stage=="adult",.(srr,date,genotype)]
groups <- c("quiet","ub_other","me3_only")
decode <- function(x) {
  x[, c("group","dac","cre"):=list(groups[code%/%24L+1L],code%%24L%/%2L,code%%2L)]
  x[]
}

# 22m.1  Retain chromosome and mask status through the recount ----
# A code combines class, distance from control H3K27ac and Cre overlap.
# Reclassifying the original bin counts avoids reusing the 22l comparisons.
territories <- observed <- list()
for (j in seq_along(mouse_autosomes)) {
  chr <- mouse_autosomes[j]
  lab <- readRDS(file.path(out,"labels",paste0(chr,".rds")))$lab
  distance <- readRDS(file.path(out,"labels",paste0(chr,"_extra.rds")))$dac
  id <- fcase(lab %in% 0:1,0L,lab==3L,1L,lab==6L,2L,default=-1L)
  inside <- overlap_bins(cre[chrom==chr],length(id))
  code <- id*24L+distance*2L+inside
  b <- tabulate(code+1L,nbins=72L)
  used <- which(b>0L)
  territories[[chr]] <- data.table(ch=j,code=used-1L,bins=b[used])
  for (srr in meta$srr) {
    file <- file.path(out,"midpoints",paste0(srr,"_",chr,".rds"))
    library <- readRDS(file)
    stopifnot(length(library)==length(id))
    eligible <- code>=0L & library>0L
    counts <- rowsum(matrix(library[eligible],ncol=1L),code[eligible])
    observed[[paste(srr,j)]] <- data.table(srr=srr,ch=j,code=as.integer(rownames(counts)),count=counts[,1L])
  }
  cat(chr,"assigned",sum(b),"bins\n")
}
territory <- decode(rbindlist(territories))
measured <- decode(rbindlist(observed))
fwrite(measured,file.path(dir,"far_check_counts.tsv.gz"),sep="\t")
fwrite(territory,file.path(dir,"far_check_territory.tsv"),sep="\t")
measured <- merge(measured,meta,by="srr")

# 22m.2  Form the domain or ub contrast within preparation first ----
# The readable library denominator cancels between the two classes.
within_date <- function(rows) {
  tab <- dcast(rows,srr+date+genotype~group,value.var="count",fun.aggregate=sum)
  stopifnot(all(tab$quiet>0),all(tab$me3_only>0),all(tab$ub_other>0))
  tab[, me3_only:=log2(me3_only)-log2(quiet)]
  tab[, ub_other:=log2(ub_other)-log2(quiet)]
  tab[, lapply(.SD,function(x)mean(x[genotype=="mut"])-mean(x[genotype=="ctrl"])),
      by=date,.SDcols=c("me3_only","ub_other")][order(date)]
}
omissions <- report <- list()
for (d in 5:11) {
  rows <- measured[dac==d]
  comparison <- within_date(rows)
  outside_cre <- within_date(rows[cre==0L])
  deleted <- rbindlist(lapply(1:19,function(i) {
    effect <- within_date(rows[ch!=i])
    data.table(distance=distance_levels[d+1L],omitted=paste0("chr",i),
               me3_only=mean(effect$me3_only),ub_other=mean(effect$ub_other))
  }))
  omissions[[as.character(d)]] <- deleted
  for (name in c("me3_only","ub_other")) {
    group_bins <- territory[dac==d & group==name,.(bins=sum(bins)),by=ch][order(ch)]
    vals <- comparison[[name]]
    report[[paste(d,name)]] <- data.table(distance=distance_levels[d+1L],class_minus_quiet=name,
        mean_over_dates=mean(vals),per_date=paste(sprintf("%+.3f",vals),collapse=","),
        excl_cre_regions=mean(outside_cre[[name]]),loco_min=min(deleted[[name]]),loco_max=max(deleted[[name]]),
        territory_Mb=sum(group_bins$bins)*50/1e6,largest_chrom_fraction=max(group_bins$bins)/sum(group_bins$bins),
        largest_chrom=paste0("chr",group_bins$ch[which.max(group_bins$bins)]),
        n_chrom_with_territory=nrow(group_bins),
        cre_territory_Mb=territory[dac==d & group==name & cre==1L,sum(bins)]*50/1e6)
  }
}
summary <- rbindlist(report)
print(summary[,.(distance,class_minus_quiet,mean_over_dates,loco_min,loco_max)])
write_precise(rbindlist(omissions),file.path(dir,"far_omissions.tsv"))
write_precise(summary,file.path(dir,"far_check.tsv"))
cat("Saved chromosome omissions in",dir,"\n")
