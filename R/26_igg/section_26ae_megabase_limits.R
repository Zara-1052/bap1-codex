# 26_igg/section_26ae_megabase_limits.R
# How low is the implied bound if one megabase has almost no antibody
# fragments? How sensitive is it to pileups and low mappability?
# Unit: a supported 1 Mb window in one library.
# Inputs: 26ab two coverage scales, 26z class totals, 26d fragment
# enrichment at 55% readability, and the laboratory blacklist.
# Outputs: tables/bounds/ full location joins, per-library sensitivity,
# 10 kb caps and the endpoint correction inherited from 26d.
# Working directory: research/R
# Rscript 26_igg/section_26ae_megabase_limits.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("27_esc/window_features.R")
root <- "26_igg/tables"
out <- file.path(root,"bounds")
dir.create(out,showWarnings=FALSE)
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
black <- read_bed(file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed"))
mb <- fread(file.path(root,"spatial/mb_table.tsv.gz"))
small <- readRDS(file.path(root,"spatial/bins10kb.rds"))
signals <- fread(file.path(root,"classes/class_shares.tsv"))
fragments <- fread("26_background/tables/bounds/window_enrichment.tsv.gz")[thresh==.55]
igg <- paste0("IgGnegCtrl",1:2)
controls <- paste0("H2AK119ubCtrl",1:6)
mutants <- paste0("H2AK119ubMut",1:6)
genomic_key <- c("chrom","mb")

# Summarize the lower tail only after recording finite denominators.
limits <- function(x) {
  values <- x[is.finite(x)]
  q <- quantile(values,c(.005,.01,.05,.5),names=FALSE)
  data.table(n=length(values),minimum=min(values),q005=q[1],q01=q[2],q05=q[3],median=q[4])
}

# 26ae.1  Compute ratios on the original coverage scale ----
# Total signal includes every readable region. In this comparison
# the territory share instead sums to one over eligible windows.
# Keep the whole-genome denominator as a separate sensitivity.
totals <- signals[variant=="all_readable" & cls!="quiet",.(total=sum(signal)),by=track]
d <- mb[readable_bp>=300000L]
track_fractions <- lapply(c(igg,controls),function(name)
    d[[paste0("r_",name)]]/totals[track==name,total])
names(track_fractions) <- c(igg,controls)
coverage <- list()
for (reference in c("eligible","whole_genome")) {
  available <- if (reference=="eligible") sum(d$readable_bp) else sum(mb$readable_bp)
  track_fractions$territory <- d$readable_bp/available
  for (shape in c(igg,"territory")) {
    for (name in setdiff(c(controls,"territory"),shape)) {
      value <- track_fractions[[name]]/track_fractions[[shape]]
      key <- paste(reference,shape,name)
      coverage[[key]] <- cbind(denominator=reference,shape,source=name,limits(value))
    }
  }
}
coverage <- rbindlist(coverage)
setnames(coverage,"n","n_mb")
write_precise(coverage,file.path(out,"mb_b_bound.tsv"))

# 26ae.2  Contrast plotted coverage with MAPQ-filtered unique fragments ----
# This historical regional comparison drops the chr8 block from the
# coverage denominator. The fragment calculation also masks the two
# small Cre windows. Section 26af matches both denominators directly.
fraction <- mb[!(chrom=="chr8" & mb>=30L & mb<=42L)]
normalized <- fraction[,..genomic_key]
for (name in c(igg,controls,mutants)) {
  signal <- fraction[[paste0("r_",name)]]
  normalized[,(name):=(signal/sum(signal))/(fraction$readable_bp/sum(fraction$readable_bp))]
}

# 26ae.3  Cap 10 kb signal density before reassembling the megabases ----
# The quantile uses 10 kb windows with at least 5 kb readable.
# The cap applies to every 10 kb window with positive exposure.
kb <- small[!(chrom=="chr8" & kb10>=3000L & kb10<4300L)]
kb[,mb:=kb10%/%100L]
caps <- list()
for (name in igg) {
  density <- kb[[name]]/pmax(1,kb$readable_bp)
  limit <- quantile(density[kb$readable_bp>=5000L],.999,names=FALSE)
  kb[,(paste0(name,"_clipped")):=pmin(density,limit)*readable_bp]
  caps[[name]] <- data.table(track=name,density_cap=limit,affected=sum(density>limit))
}
areas <- kb[,.(a=sum(IgGnegCtrl1_clipped),b=sum(IgGnegCtrl2_clipped),bp=sum(readable_bp)),by=.(chrom,mb)]
areas[,territory:=bp/sum(bp)]
areas[,c("capped_1","capped_2"):=list((a/sum(a))/territory,(b/sum(b))/territory)]
normalized[areas,on=genomic_key,c("capped_1","capped_2"):=list(i.capped_1,i.capped_2)]
write_precise(rbindlist(caps),file.path(out,"10kb_caps.tsv"))

# 26ae.4  Separate the historical right edge from the corrected BED edge ----
# For each version all 12 libraries must contribute to the same windows.
# The control density rule is applied after excluding blacklist contacts.
summaries <- robust <- supported <- diagnostics <- list()
for (version in c("cre","bed")) {
  measured <- fragments[rule==version]
  stopifnot(!anyDuplicated(measured,by=c(genomic_key,"name")))
  observed <- dcast(measured,chrom+mb~name,value.var="enrichment")
  ctrl <- grep("Ctrl",names(observed),value=TRUE)
  mut <- grep("Mut",names(observed),value=TRUE)
  joined <- merge(observed,normalized,by=genomic_key,all.x=TRUE)
  stopifnot(nrow(joined)==nrow(observed),!anyNA(joined))
  joined[,ub_frag_ctrl_mean:=rowMeans(.SD),.SDcols=ctrl]
  joined[,ub_cov_ctrl_mean:=rowMeans(.SD),.SDcols=controls]
  joined[,IgG_mean:=(IgGnegCtrl1+IgGnegCtrl2)/2]
  joined[,s_over_g:=ub_frag_ctrl_mean/IgG_mean]
  locations <- joined[,.(chrom,start=mb*1000000L,end=(mb+1L)*1000000L)]
  joined[,blacklist:=interval_counts(locations,black)>0L]
  joined[,mappable:=ub_frag_ctrl_mean>=.30]
  joined[,empty:=rowSums(.SD>=.20)==0L,.SDcols=c(ctrl,mut)]
  diagnostics[[version]] <- joined[empty==TRUE,.(rule=version,n_windows=.N,
      IgG1_enrich_median=median(IgGnegCtrl1),IgG2_enrich_median=median(IgGnegCtrl2),
      ub_cov_ctrl_enrich_median=median(ub_cov_ctrl_mean),ub_frag_ctrl_enrich_median=median(ub_frag_ctrl_mean))]
  supported[[version]] <- cbind(rule=version,joined)
  for (shape in c(igg,"territory")) {
    ref <- if(shape=="territory")rep(1,nrow(joined)) else joined[[shape]]
    clipped <- if(shape=="territory")ref else joined[[paste0("capped_",match(shape,igg))]]
    for (name in c(ctrl,mut)) {
      id <- paste(version,shape,name)
      genotype <- if(name %in% ctrl)"ctrl" else "mut"
      summaries[[id]] <- cbind(rule=version,shape,library=name,genotype,limits(joined[[name]]/ref))
      if(genotype=="mut") next
      for (variant in c("uncapped","capped10kb","capped10kb_no_blacklist","capped10kb_no_blacklist_mappable")) {
        compare <- if(variant=="uncapped") ref else clipped
        keep <- rep(TRUE,nrow(joined))
        if(grepl("no_blacklist",variant)) keep <- keep & !joined$blacklist
        if(grepl("mappable",variant)) keep <- keep & joined$mappable
        effect <- joined[[name]][keep]/compare[keep]
        robust[[paste(id,variant)]] <- cbind(rule=version,variant,shape,library=name,limits(effect)[,!"median"])
      }
    }
  }
}
windows <- rbindlist(supported)
raw <- rbindlist(summaries)
sensitivity <- rbindlist(robust)
bounds <- dcast(sensitivity,variant+shape+library~rule,value.var=c("n","minimum","q005","q01","q05"))
bounds[,change_1pct:=q01_bed-q01_cre]
print(sensitivity[rule=="cre",.(n=unique(n),min=median(minimum),p1=median(q01),p5=median(q05)),by=.(variant,shape)])
print(rbindlist(diagnostics))
print(windows[,.(control_vs_IgG=cor(log(IgG_mean),log(ub_frag_ctrl_mean)),
          coverage_vs_fragments=cor(log(ub_cov_ctrl_mean),log(ub_frag_ctrl_mean))),by=rule])
write_precise(windows,file.path(out,"mb_bound_frag_windows.tsv.gz"))
write_precise(windows[order(s_over_g),head(.SD,25L),by=rule],file.path(out,"low_windows.tsv"))
write_precise(raw,file.path(out,"mb_bound_frag.tsv"))
write_precise(sensitivity,file.path(out,"mb_bound_robust.tsv"))
write_precise(bounds,file.path(out,"endpoint_effects.tsv"))
write_precise(rbindlist(diagnostics),file.path(out,"mb_lowmap_check.tsv"))
cat("Saved full joins and regional sensitivity estimates in",out,"\n")
