# 65_histones/04_overlap/section_65t5_context.R
# Do normal H2AK119ub changes predict genotype changes within the same
# chromatin context, or are the two lists selecting different regions?
# Unit    A developmental query peak, with or without a reciprocal partner.
# Inputs  65t full reports and H3K27 controls, 65t2 tested pairs and draws.
# Outputs 65_histones/04_overlap/tables/{context,paired_context,support,
#         location_quartiles}.tsv, development_pairs.tsv.gz and context_bins.rds.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/section_65t5_context.R

source("31_panels/panel_intervals.R")
source("65_histones/04_overlap/overlap_effects.R")
source("shared/precision.R")
out <- "65_histones/04_overlap/tables"
links <- readRDS(file.path(out,"links.rds"))$tables
reports <- readRDS(file.path(out,"reports.rds"))
marks <- readRDS(file.path(out,"control_marks.rds"))
weights <- readRDS(file.path(out,"bootstrap.rds"))
targets <- c("GenoEarly","GenoLate")

# 1. Measure context on the developmental peak before examining the
# genotype call. A shared locus can overlap both control marks.
context <- function(d) {
  ac <- hits(d,marks$ac)
  me <- hits(d,marks$me3)
  ifelse(ac & me,"both",ifelse(ac,"ac_only",ifelse(me,"me3_only","neither")))
}
adult <- population(links$development_full_Dev_GenoLate,"all")
adult$context <- context(adult)
print(with(adult,table(context,label)))
print(with(adult,table(label,measured,paired)))

# 2. Among reciprocal partners, how much of each interval coincides?
# Rejoin the unmodified, one-based coordinates to obtain true widths.
# A missing summit prevents the summit distance, not the full comparison.
localize <- function(d,name) {
  left <- reports$Dev[match(d$row,reports$Dev$row),]
  right <- reports[[name]][match(d$partner_row,reports[[name]]$row),]
  stopifnot(all(left$chrom==right$chrom),all(right$row==d$partner_row))
  bp <- pmin(left$end,right$end)-pmax(left$start,right$start)+1L
  stopifnot(all(bp>0L))
  distance <- abs((left$Summit_Start+left$Summit_End)/2-(right$Summit_Start+right$Summit_End)/2)
  data.frame(d[c("chrom","row","partner_row","label","partner_label","context")],bp,
      fraction_smaller=bp/pmin(left$width,right$width),fraction_larger=bp/pmax(left$width,right$width),
      abs_summit_separation_bp=distance,target=name)
}

# 3. Compare each direction with remaining developmental sites within
# the same control context. Only three of the 71 dual-mark sites lose
# H2AK119ub. Retain counts alone there and omit that subset from the
# paired odds analysis. The historical attempts are in 65t6.
score_group <- function(d,group,paired) {
  bin <- width_strata(d)
  tags <- d[1,c("series","geometry","query","target")]
  sparse <- group=="both"
  values <- lapply(c("up","dn"),function(direction) {
    case <- d$label==direction
    hit <- if (direction=="up") d$gain else d$loss
    if (sparse) {
      n <- sum(case)
      k <- sum(case & hit)
      m <- sum(!case)
      j <- sum(!case & hit)
      s <- data.frame(hits=k,n,ref_hits=j,ref_n=m,pct=100*k/n,ref_pct=100*j/m)
    } else s <- effect(d,case,hit,bin,weights)$summary
    if (paired) return(data.frame(target=tags$target,group,direction,s))
    data.frame(tags,context=group,direction,s,status=if (sparse) "counts_only" else "estimated")
  })
  list(scores=do.call(rbind,values),bins=data.frame(row=d$row,bin))
}
summaries <- partners <- support <- bins <- list()
for (name in targets) {
  x <- links[[paste0("development_full_Dev_",name)]]
  x$context <- context(x)
  support[[name]] <- aggregate(cbind(n=rep(1L,nrow(x)),hits_any=as.integer(measured),paired=as.integer(paired))~
                                  target+direction,data=transform(x,direction=label),sum)
  partners[[name]] <- localize(x[x$paired,],name)
  for (choice in c("all","reciprocal")) {
    d <- population(x,choice)
    for (group in c("ac_only","me3_only","both","neither")) {
      if (choice=="reciprocal" && group=="both") next
      key <- paste(name,choice,group,sep="_")
      z <- score_group(d[d$context==group,],group,choice=="reciprocal")
      summaries[[key]] <- z$scores
      bins[[key]] <- z$bins
    }
  }
}
paired <- grepl("_reciprocal_",names(summaries),fixed=TRUE)
all_sites <- data.table::rbindlist(summaries[!paired],use.names=TRUE,fill=TRUE)
paired_sites <- do.call(rbind,summaries[paired])
joint <- do.call(rbind,partners)
print(subset(paired_sites,target=="GenoLate" & direction=="dn",
        c(group,hits,n,ref_hits,ref_n,log2OR,low,high)))
write_precise(all_sites,file.path(out,"context.tsv"))
write_precise(paired_sites,file.path(out,"paired_context.tsv"))
write_precise(do.call(rbind,support),file.path(out,"support.tsv"))
write_precise(joint,file.path(out,"development_pairs.tsv.gz"))
saveRDS(bins,file.path(out,"context_bins.rds"))

# 4. A shared peak can still contain two distinct summits. Compare
# distances and overlap fractions before interpreting colocalization.
quartiles <- list()
for (name in targets) {
  for (field in c("bp","fraction_smaller","fraction_larger","abs_summit_separation_bp")) {
    v <- partners[[name]][[field]]
    q <- unname(quantile(v,c(.25,.5,.75),na.rm=TRUE))
    quartiles[[paste(name,field)]] <- data.frame(target=name,field,n=sum(!is.na(v)),q25=q[1],
            median=q[2],q75=q[3])
  }
}
locations <- do.call(rbind,quartiles)
print(locations)
write_precise(locations,file.path(out,"location_quartiles.tsv"))
cat("Saved",nrow(joint),"paired rows and all context comparisons in",out,"\n")
