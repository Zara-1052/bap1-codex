# 26_igg/section_26z_class_bound.R
# If the nonspecific part of the library followed IgG, how large
# could that part be without exceeding a measured class share?
# Unit: a library and one of seven readable chromatin classes.
# Inputs: 26y per-track class measurements, 22e H2AK119ub fragment
# shares and the earlier 26e O5 IgG measurement.
# Outputs: tables/classes/ shape assumptions, bounds, reference
# estimates and a grid of control and mutant background fractions.
# Working directory: research/R
# Rscript 26_igg/section_26z_class_bound.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
base <- "26_igg/tables"
out <- file.path(base,"classes")
dir.create(out,showWarnings=FALSE)
classes <- class_names[1:7]
igg <- paste0("IgGnegCtrl",1:2)
ub <- paste0("H2AK119ub",rep(c("Ctrl","Mut"),each=6L),1:6)
tracks <- c(igg,ub)
fragments <- fread("22_ubiquitin/tables/library_shares.tsv")[mark=="H2AK119ubLate"]
earlier <- fread("26_background/tables/igg/igg_class_shares.tsv")
fractions <- seq.int(1,6)/10

# 26z.1  Use fractions of the same eligible bases for each coverage track ----
# The cap varies by library. The territory denominator is unaffected
# by capping but decreases under the mask. Quiet combines two classes.
measurement <- lapply(tracks,function(name)readRDS(file.path(base,"coverage",paste0(name,".rds"))))
caps <- rbindlist(lapply(measurement,"[[","cap"))
bins <- rbindlist(lapply(measurement,"[[","classes"))
by_chr <- bins[,.(chromosome_sum=sum(signal),n=sum(bins)),by=.(variant,track,cls)]
genome <- rbindlist(lapply(measurement,"[[","genome"))
stopifnot(setequal(genome$track,tracks),nrow(genome)==nrow(by_chr),
          !anyDuplicated(genome,by=c("variant","track","cls")))
signals <- merge(genome,by_chr,by=c("variant","track","cls"))
signals[,difference:=signal-chromosome_sum]
write_precise(signals,file.path(out,"summation_order.tsv"))
signals[,c("chromosome_sum","difference"):=NULL]
signals[,c("share","territory"):=list(signal/sum(signal),n/sum(n)),by=.(variant,track)]
signals[,n:=NULL]
combined <- signals[cls %in% classes[1:2],.(cls="quiet",signal=sum(signal),
                     share=sum(share),territory=sum(territory)),by=.(variant,track)]
signals <- rbind(signals,combined,use.names=TRUE)
signals[,enrichment:=share/territory]
print(signals[track %in% igg & cls=="quiet"])
write_precise(caps,file.path(out,"caps.tsv"))
write_precise(signals,file.path(out,"class_shares.tsv"))
new <- dcast(signals[variant=="all_readable" & track %in% igg],cls~track,value.var="share")
reproduction <- merge(earlier[,.(cls=class,O5_IgG_ctrl=IgG_ctrl,O5_IgG_mut=IgG_mut)],
        new[,.(cls,new_IgGnegCtrl1=IgGnegCtrl1,new_IgGnegCtrl2=IgGnegCtrl2)],by="cls",all=TRUE)
reproduction[,absdiff1:=abs(O5_IgG_ctrl-new_IgGnegCtrl1)]
reproduction[,absdiff2:=abs(O5_IgG_mut-new_IgGnegCtrl2)]
print(reproduction)
write_precise(reproduction,file.path(out,"o5_reproduction.tsv"))

# 26z.2  Separate fragment and coverage measures ----
# The initial review held all-readable fragment proportions fixed
# while varying the masks on the coverage tracks. Section 26aa
# evaluates the like-for-like comparison with remasked fragments.
cols <- paste0("s_",classes)
measured <- t(as.matrix(fragments[,..cols]))
frag <- sweep(measured,2L,colSums(measured),"/")
rownames(frag) <- classes
colnames(frag) <- paste0("frag_",fragments$public_name)
controls <- fragments$genotype=="ctrl"
stopifnot(sum(controls)==6L,sum(!controls)==6L)
frag_ctrl <- rowMeans(frag[,controls])
frag_mut <- rowMeans(frag[,!controls])
bounds <- references <- comparisons <- grid <- list()
for (version in unique(signals$variant)) {
  one <- signals[variant==version & cls %in% classes]
  wide <- dcast(one,cls~track,value.var="share")[match(classes,cls)]
  coverage <- as.matrix(wide[,..ub])
  rownames(coverage) <- classes
  colnames(coverage) <- paste0("cov_",ub)
  cov_ctrl <- rowMeans(coverage[,1:6])
  cov_mut <- rowMeans(coverage[,7:12])
  sources <- cbind(frag_ctrl_mean=frag_ctrl,frag_mut_mean=frag_mut,
                   cov_ctrl_mean=cov_ctrl,cov_mut_mean=cov_mut,frag,coverage)
  territory <- unique(one[,.(cls,territory)])[match(classes,cls),territory]
  stopifnot(nrow(unique(one[,.(cls,territory)]))==7L,ncol(sources)==28L)
  a <- wide$IgGnegCtrl1
  b <- wide$IgGnegCtrl2
  comparisons[[version]] <- data.table(variant=version,cls=classes,territory,IgG1=a,IgG2=b,
      IgG1_enrich=a/territory,IgG2_enrich=b/territory,IgG2_vs_IgG1_log2=log2(b/a),
      frag_ctrl_mean=frag_ctrl,frag_mut_mean=frag_mut,cov_ctrl_mean=cov_ctrl,cov_mut_mean=cov_mut,
      ub_frag_ctrl_enrich=frag_ctrl/territory,ub_cov_ctrl_enrich=cov_ctrl/territory)

  # 26z.3  Solve the non-negativity bound one class at a time ----
  # A single background fraction must satisfy b*g <= s in every
  # class. The first and second smallest ratios identify how strongly
  # the bound depends on the one limiting class.
  for (shape in c(igg,"territory")) {
    g <- if (shape=="territory") territory else wide[[shape]]
    id <- paste(version,shape)
    ratio <- sources/g
    limiting <- apply(ratio,2L,which.min)
    bounds[[id]] <- data.table(variant=version,shape,source=colnames(sources),
        b_bound=apply(ratio,2L,min),argmin=classes[limiting],second=apply(ratio,2L,function(v)sort(v)[2L]))

    # If all quiet reads came from background, b would equal the
    # observed quiet share divided by the reference quiet share.
    # Compute the remaining domain signal per unit of background.
    for (source in c("frag","cov")) {
      data <- sources[,paste0(source,c("_ctrl_mean","_mut_mean"))]
      background <- colSums(data[1:2,])/sum(g[1:2])
      domain <- data["me3_only",]
      residual <- (domain-background*g[7L])/background
      references[[paste(id,source)]] <- data.table(variant=version,shape,source,
        b_ctrl_pure=background[1L],b_mut_pure=background[2L],
        dom_per_bg_ctrl=residual[1L],dom_per_bg_mut=residual[2L],
        log2_mut_over_ctrl=log2(residual[2L]/residual[1L]),
        first_term_at_b0=log2(domain[2L]/domain[1L]))
    }

    # 26z.4  Vary the nuisance fraction independently in both genotypes ----
    # Drop rows with nonpositive residuals. The historical grid used
    # only the two IgG profiles and six positive fractions.
    if(shape!="territory" && version!="no_blacklist_cre") {
      test <- CJ(b_ctrl=fractions,b_mut=fractions)
      test[,c("nc","nm"):=list(frag_ctrl[7L]-b_ctrl*g[7L],frag_mut[7L]-b_mut*g[7L])]
      test[,change_per_background:=log2((nm/b_mut)/(nc/b_ctrl))]
      test[,approx:=log2(frag_mut[7L]/frag_ctrl[7L])+log2(b_ctrl/b_mut)]
      test[,eligible:=nc>0 & nm>0]
      grid[[id]] <- cbind(variant=version,shape,test)
    }
  }
}
limit <- rbindlist(bounds)
point <- rbindlist(references)
comparison <- rbindlist(comparisons)
surface <- rbindlist(grid)
libraries <- limit[grepl("Ctrl",source),.(min=min(b_bound),median=median(b_bound),max=max(b_bound)),
                 by=.(variant,shape,kind=sub("_.*","",source))]
print(limit[source %in% c("frag_ctrl_mean","cov_ctrl_mean")])
print(point[source=="frag"])
cat("Largest grid approximation error",surface[eligible==TRUE,max(abs(change_per_background-approx))],"\n")
write_precise(comparison,file.path(out,"class_compare.tsv"))
write_precise(limit,file.path(out,"b_bounds.tsv"))
write_precise(libraries,file.path(out,"individual_bounds.tsv"))
write_precise(point,file.path(out,"background_reference.tsv"))
write_precise(surface,file.path(out,"background_grid.tsv"))
cat("Saved coverage and fragment bounds in",out,"\n")
