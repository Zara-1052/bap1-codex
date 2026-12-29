# Rscript verification/chromatin/check_25v6.R from research/R
# Direct plot inputs are printed tables, with a recomputed adult
# reference on the initial design. Allow 1e-12 for equivalent logs
# and means. All presence, sign, support and labeling decisions exact.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
study <- "../investigations/ub_composition"
history <- "verification/chromatin/history"
saved <- file.path(history,"check_assays")
out <- "25_assays/tables"
revisions <- file.path(out,"revisions/first_reports")
points <- fread(file.path(revisions,"earlier_plot_points.tsv"))
bars <- fread(file.path(revisions,"earlier_plot_means.tsv"))
groups <- c("quiet_inter","quiet_genic","flank","ub_other","active","bivalent","me3_only","ov_up","ov_down")
ids <- c("assay","unit")
old <- function(release,table) fread(file.path(history,release,paste0(table,".tsv")),na.strings=c("NA",""))
check <- function(label,data,keys,tab) {
  compare_tables(label,tab[,names(data),with=FALSE],data,keys,intersect(names(data),c("x","value","estimate")),
                 atol=1e-12,directory=saved,thresholds=list(value=0,estimate=0))
}

# 1. The first design had four raw profiles and three adjusted profiles ----
units <- old("early_pairs","unit_effects")
raw <- units[route=="pairs" & unit_type=="pair" & dedup=="unique",c(ids,groups),with=FALSE]
s <- fread(file.path(study,"results/library_shares.tsv"))[mark=="H2AK119ubLate"]
s[,unit:=paste0(date,"_p",sub(".*([1-6])$","\\1",public_name))]
calculated <- s[,lapply(.SD,function(z) log2(z[genotype=="mut"]/z[genotype=="ctrl"])),
                by=unit,.SDcols=paste0("s_",groups)]
setnames(calculated,paste0("s_",groups),groups)
calculated[,assay:="H2AK119ub_adult_reference"]
raw <- rbind(raw,calculated,use.names=TRUE)
missing <- old("early_pairs","snr_diagnostic")[unit_type=="pair"]
missing[,assay:=sub("[|]pairs$","",assay)]
d <- merge(raw,missing[,c(ids,paste0("adj_",groups)),with=FALSE],by=ids,all.x=TRUE)
z <- melt(d,id.vars=ids,variable.name="quantity",variable.factor=FALSE)
z[,shown:=is.finite(value)]
z[,region:=sub("^adj_","",quantity)]
z[,position:=match(region,groups)-1L]
z[,scale:=ifelse(startsWith(quantity,"adj_"),"adjusted","raw")]
z[,show_bar:=TRUE]
z[shown==TRUE,x:=position+seq(-.12,.12,length.out=.N),by=.(assay,quantity)]
check("four_assay_slots",z,c(ids,"quantity"),points[version=="design"])
summary <- z[shown==TRUE,.(estimate=mean(value),n=.N),by=.(assay,scale,region,position)]
check("four_assay_means",summary,c("assay","scale","region"),bars[version=="design"])
stopifnot(all(z[shown==FALSE,assay=="H2AK119ub_P12" & scale=="adjusted"]))

# 2. Retain numerical values even when a class lost its mean bar ----
five <- old("all_pairs","pair_table")[route=="pairs"]
flags <- old("all_pairs","snr_diagnostic")[unit_type=="pair"]
flags[,assay:=sub("[|].*","",assay)]
fields <- c(groups,"hox")
adjusted <- paste0("adj_",fields[4:10])
rows <- melt(five,id.vars=ids,measure.vars=c(fields,adjusted),variable.name="quantity",variable.factor=FALSE)
rows[,scale:=ifelse(quantity %in% fields,"raw","adjusted")]
rows[,position:=ifelse(scale=="raw",match(quantity,fields),match(quantity,adjusted))-1L]
rows[,region:=sub("^adj_","",quantity)]
rows[,show_bar:=TRUE]
for (assay_id in unique(five$assay)) {
  d <- flags[assay==assay_id]
  for (g in fields[4:9]) {
    skip <- any(d[[paste0("unstable_",g)]])
    rows[assay==assay_id & quantity==paste0("adj_",g),show_bar:=!skip]
  }
}
rows[,shown:=is.finite(value)]
rows[shown==TRUE,x:=position+seq(-.13,.13,length.out=.N),by=.(assay,quantity)]
check("five_assay_slots",rows,c(ids,"quantity"),points[version=="unmasked"])
summary <- rows[show_bar & shown,.(estimate=mean(value),n=.N),by=.(assay,scale,region,position)]
check("five_assay_means",summary,c("assay","scale","region"),bars[version=="unmasked"])
stopifnot(!any(points$outside))
updated <- fread(file.path(study,"other_assays/results/pair_table.tsv"),na.strings=c("","NA"))[route=="pairs"]
new <- melt(updated,id.vars=ids,measure.vars=c(fields,adjusted),variable.name="quantity",variable.factor=FALSE)
paired <- merge(rows,new,by=c(ids,"quantity"),suffixes=c("_earlier","_later"))
paired[,omitted:=is.finite(value_earlier)&!is.finite(value_later)]
selection <- c(ids,"quantity","value_earlier","value_later","omitted")
compare_tables("masked_ratios",fread(file.path(revisions,"earlier_plot_changes.tsv"))[,..selection],
               paired[,..selection],c(ids,"quantity"),directory=saved)
print(paired[omitted==TRUE,.N,by=.(assay,quantity)])

# 3. Recover successive versions of the separately prepared Polycomb
# panels. Their four-pair means agree, including the earlier shorter labels.
# A stored source cannot establish execution by itself. These Git objects
# are numerical tables, read only as text. The original code is not run.
Sys.setenv(GIT_OPTIONAL_LOCKS="0",GIT_NO_LAZY_FETCH="1",GIT_TERMINAL_PROMPT="0")
git <- function(args) system2("git",c("--no-pager","--no-optional-locks","-C","..",args),stdout=TRUE)
archive <- list()
polycomb <- fread(file.path(out,"plots/polycomb_means.tsv"))[version=="pooled"]
selected <- fread(file.path(out,"plots/polycomb_selection.tsv"))
for (rev in c("873de096","e4d12558")) {
  for (name in c("figure_polycomb_data.tsv","me3_selection_check.tsv")) {
    origin <- file.path("investigations/ub_composition/results",name)
    info <- strsplit(git(c("ls-tree",rev,"--",origin)),"[[:space:]]+")[[1L]]
    stopifnot(info[2]=="blob",info[4]==origin)
    bytes <- git(c("cat-file","blob",info[3]))
    d <- fread(text=paste(bytes,collapse="\n"))
    if (startsWith(name,"figure")) {
      x <- copy(polycomb)
      x[,label:=ifelse(rev=="873de096" & assay!="RING1B_adult"," pairs)"," pairs, raw shares)")]
      x[,panel:=paste0(panel," (",n_units,label)]
      compare_tables(paste0(rev,"_class"),x[,names(d),with=FALSE],d,c("panel","class"),
                     c("mean","min","max"),atol=1e-12,directory=saved,thresholds=list(mean=0))
    } else {
      compare_tables(paste0(rev,"_selection"),selected[,.(date,set,value)],
                     d[,.(date,set,value=domain_minus_quiet)],c("date","set"),"value",1e-12,
                     directory=saved,thresholds=list(value=0))
    }
    archive[[paste(rev,name)]] <- data.table(commit=rev,source=origin,object=info[3],rows=nrow(d))
  }
}
fwrite(rbindlist(archive),file.path(saved,"polycomb.tsv"),sep="\t")
cat("Both Polycomb drafts, two assay designs and missing diagnostic cells checked\n")
