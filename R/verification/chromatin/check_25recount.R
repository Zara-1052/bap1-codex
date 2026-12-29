# Rscript verification/chromatin/check_25recount.R
# Input: independent per-library recount in recount_25.R. Test raw
# assignments exactly before reusing the R region-level estimators.
# Allow 1e-11 absolute for group means, log ratios and contrasts.
source("verification/chromatin/compare_tables.R")
source("22_ubiquitin/temporal_effects.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/compartment_effects.R")
source("shared/precision.R")
out <- "verification/chromatin/recomputed"
audit <- "../reviews/opus_audit/fix_rerun/verify/results/recomputed"
t <- "22_ubiquitin/tables/temporal"
registry <- fread("25_assays/tables/library_key.tsv",colClasses=list(character="date"))
registry <- registry[mark %in% c("ub","ac","ring1b") | (mark=="me3" & stage=="P12")][order(name)]
counts <- setNames(lapply(file.path(out,paste0(registry$library,".rds")),readRDS),registry$name)
stopifnot(all(vapply(counts,"[[","","name")==registry$name))
reference <- function(k) fread(file.path(audit,paste0("my_",k,".tsv")),na.strings=c("NA",""))
check <- function(k,x,keys,real=character()) {
  compare_tables(paste0("25r_",k),x,reference(k),keys,real,1e-11)
  write_precise(x,file.path(out,paste0(k,".tsv")))
}

# Compare all 725,990 counts between point-to-interval and interval-to-point.
meta <- registry[mark %in% c("ac","ub"),.(name,age=stage,genotype,date,mark)]
libs <- meta$name
pc <- fread(file.path(t,"peak_counts.tsv.gz"))
raw <- vapply(counts[libs],"[[",integer(nrow(pc)),"counts")
stopifnot(identical(rownames(raw),pc$id),all(raw==as.matrix(pc[,..libs])))
cat("All",length(raw),"peak counts identical\n")
meta[,readable_total:=vapply(counts[libs],"[[",0,"readable")]
readable <- reference("readable")
setnames(readable,1L,"name")
compare_tables("25r_readable",meta[,.(name,readable_total)],readable,"name")
cpm <- sweep(raw+.5,2L,meta$readable_total,"/")*1e6
U <- sort(unique(meta[mark=="ub" & age=="adult",date]))
A <- sort(unique(meta[mark=="ac" & age=="adult",date]))
effect <- function(k,age,day=NULL) genotype_effect(cpm,meta,select_libraries(meta,k,age,day))
early_ub <- effect("ub","P12")
early_ac <- effect("ac","P12")
eligible <- rowSums(raw[,select_libraries(meta,"ub","adult")])>=60L &
            rowSums(raw[,select_libraries(meta,"ac","adult")])>=60L
stopifnot(sum(eligible)==19050L)
combinations <- list()
splits <- list()
for (su in combn(U,2L,simplify=FALSE)) {
  for (sa in c(combn(A,1L,simplify=FALSE),combn(A,2L,simplify=FALSE))) {
    one <- split_elements(cpm,meta,eligible,su,sa,early_ub,early_ac)
    id <- paste(c(su,sa),collapse="|")
    g <- one$results[group!="ubUp_acUp"]
    g[group=="canonical_ubUp_acDown",group:="canonical"]
    setnames(g,c("ctrl_dev_ub","ctrl_dev_ac","all_dev_ub","all_dev_ac"),
             c("dev_ub_heldout","dev_ac_heldout","dev_ub_allctrl","dev_ac_allctrl"))
    combinations[[id]] <- g
    s1 <- select_libraries(meta,"ub","adult",su)
    s2 <- select_libraries(meta,"ac","adult",sa)
    d1 <- select_libraries(meta,"ub","adult",setdiff(U,su),"ctrl")
    d2 <- select_libraries(meta,"ac","adult",setdiff(A,sa),"ctrl")
    stopifnot(!length(intersect(s1,d1)),!length(intersect(s2,d2)),
              !length(intersect(s1,select_libraries(meta,"ub","adult",setdiff(U,su)))),
              !length(intersect(s2,select_libraries(meta,"ac","adult",setdiff(A,sa)))))
    splits[[id]] <- data.table(ub_sel=paste(su,collapse="|"),ac_sel=paste(sa,collapse="|"),
       sel_ub_libs=paste(s1,collapse=","),dev_ub_adult_ctrls=paste(d1,collapse=","),
       sel_ac_libs=paste(s2,collapse=","),dev_ac_adult_ctrls=paste(d2,collapse=","),disjoint=TRUE)
  }
}
groups <- rbindlist(combinations)
check("heldout_groups",groups,c("ub_sel","ac_sel","group"),names(groups)[5:12])
check("split_libraries",rbindlist(splits),c("ub_sel","ac_sel"))
long <- melt(groups,id.vars=c("ub_sel","ac_sel","group"),variable.factor=FALSE)
summary <- long[,.(mean=mean(value),min=min(value),max=max(value)),by=.(group,quantity=variable)]
read_aggregate <- function(name,key) {
  file <- file.path(audit,paste0("my_",name,".tsv"))
  header <- lapply(readLines(file,n=2L),function(s)strsplit(s,"\t",fixed=TRUE)[[1L]])
  data <- fread(file,skip=3L,header=FALSE)
  setnames(data,c(key,paste(header[[1]][-1],header[[2]][-1],sep="_")))
  data
}
a <- read_aggregate("heldout_summary","group")
wide <- dcast(summary,group~quantity,value.var=c("mean","min","max"))
setnames(wide,sub("^(mean|min|max)_(.+)$","\\2_\\1",names(wide)))
compare_tables("25r_summary",wide,a,"group",names(a)[-1L],1e-11)
write_precise(summary,file.path(out,"summary.tsv"))

# Level definitions, including the exact original unordered pair of ub folds.
ub_dates <- list(U[c(1L,3L)],U[c(2L,4L)])
levels <- frames <- list()
for (selected in ub_dates) {
  held <- setdiff(U,selected)
  u <- effect("ub","adult",held)[eligible]
  for (day in c(A,"all")) {
    days <- if (day=="all") A else day
    test_dates <- if(day=="all") A else setdiff(A,day)
    chosen <- select_libraries(meta,"ac","adult",days,"ctrl")
    tests <- select_libraries(meta,"ac","adult",test_dates)
    id <- paste(c(held,day),collapse="|")
    if(day!="all") {
      stopifnot(!length(intersect(chosen,tests)))
      frames[[id]] <- data.table(ub_hold=paste(held,collapse="|"),level_libs=paste(chosen,collapse=","),
                                 ac_effect_libs=paste(tests,collapse=","))
    }
    score <- rowMeans(cpm[eligible,chosen,drop=FALSE])
    d <- data.table(q=expression_decile(log2(score)),ub=u,ac=effect("ac","adult",test_dates)[eligible])
    period <- if (day=="all")"old_allctrl" else "new_heldout"
    levels[[id]] <- d[,.(period,ub=mean(ub),ac=mean(ac)),by=q]
  }
}
check("level_libraries",rbindlist(frames),c("ub_hold","level_libs"))
curves <- rbindlist(levels)[,.(ub=mean(ub),ac=mean(ac)),by=.(q,period)]
wide <- dcast(curves,q~period,value.var=c("ub","ac"))
setnames(wide,sub("^(ub|ac)_(.+)$","\\2_\\1",names(wide)))
compare_tables("25r_level",wide,read_aggregate("level_strata","q"),"q",names(wide)[-1L],1e-11)
write_precise(curves,file.path(out,"level_strata.tsv"))

# Recover each review cell independently, including cells excluded for
# missing PC1. Match after substituting the original grouping labels.
chosen <- registry[(mark=="ub" & stage=="adult") | (mark=="me3" & stage=="P12") | mark=="ring1b"]
chosen[,assay:=fcase(mark=="ub","ub_adult",mark=="me3","me3_P12",default="ring1b")]
chosen[mark=="ring1b",unit:=pair]
tables <- observed <- list()
for (i in seq_len(nrow(chosen))) {
  r <- chosen[i]
  d <- counts[[r$name]]
  observed[[i]] <- r[,.(assay,name,unit,geno=genotype,unique_q30=sum(d$cells),
      n_readable=d$readable,s_quiet=d$quiet/d$readable,s_hox=d$n_hox/d$readable,n_hox=d$n_hox)]
  idx <- which(d$cells>0L)-1L
  q <- idx%/%6L%%6L
  tables[[i]] <- cbind(r[,.(name,mark,age=stage,unit,genotype)],
        data.table(pc_ref="adultPC1",cls=class_names[idx%/%36L+1L],pcq=ifelse(q==5L,-1L,q),
                   dist=distance_names[idx%%6L+1L],n=d$cells[idx+1L]))
}
cells <- rbindlist(tables)
previous <- rbindlist(lapply(c("ub","me3","ring1b"),function(k) {
  d <- fread(file.path("22_ubiquitin/tables/compartment",paste0("counts_",k,".tsv.gz")),
             colClasses=list(character="unit"))
  d <- d[pc_ref=="adultPC1" & name %in% chosen$name]
  d[,unit:=chosen$unit[match(name,chosen$name)]]
  d
}))
compare_tables("25r_class_counts",cells,previous,c("name","pcq","cls","dist"))
h <- rbindlist(observed)
check("library_shares",h,"name",c("s_quiet","s_hox"))
regions <- fread("25_assays/tables/hox_clusters.tsv")
check("hox_regions",regions[,.(cluster=paste0("Hox",toupper(cluster)),ch=as.integer(sub("chr","",chrom)),
   start=start10,end=end10,n=n_genes)],"cluster")
territory <- fread("22_ubiquitin/tables/territory_bins.tsv")
tested <- match_compartment(cells[cls!="unreadable"],territory)$matches[focal %in% c("active","me3_only")]
tested[,assay:=chosen$assay[match(mark,chosen$mark)]]
parts <- list(all=0:4,"B(q0-1)"=0:1,"A(q3-4)"=3:4)
by_unit <- rbindlist(lapply(parts,function(idx)
   tested[pcq %in% idx,.(value=weighted.mean(difference,w)),by=.(assay,focal,unit)]),idcol="pc")
check("matched_units",by_unit,c("focal","pc","assay","unit"),"value")
summarize <- function(d) d[,.(mean=mean(value),n_neg=sum(value<0),n=.N),by=.(focal,pc,assay)]
matched <- rbindlist(list(all=summarize(by_unit),"260810"=summarize(by_unit[startsWith(unit,"260810")])),idcol="units")
check("matched_summary",matched,c("units","focal","pc","assay"),"mean")
T <- fread("25_assays/tables/territory.tsv",integer64="double")[chrom=="autosomes"]
t_hox <- T$hox_span_bins/T$readable_bins
t_quiet <- (T$quiet_inter+T$quiet_genic)/T$readable_bins
hx <- h[assay=="ring1b",{
  m <- geno=="mut"
  Rh <- (s_hox[m]-t_hox)/(s_hox[!m]-t_hox)
  Rq <- (s_quiet[m]-t_quiet)/(s_quiet[!m]-t_quiet)
  list(raw_log2_hox=log2(s_hox[m]/s_hox[!m]),R_hox=Rh,R_quiet=Rq,adj_hox=log2(Rh/Rq))
},by=unit]
check("hox_scaled_ring1b",hx,"unit",names(hx)[-1L])
cat("Completed all chromatin, Hox, age, group and level recalculations\n")
