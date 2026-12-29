# Rscript verification/rna/check_65_overlap_archive.R from research/R.
source("verification/rna/overlap_checks.R")
settings <- read_o("archive_settings.tsv")
x <- read_o("earlier_stats.tsv")
records <- read_o("earlier_recount.tsv")
d <- readRDS(file.path(overlap,"archived_intervals.rds"))
software <- readRDS(file.path(overlap,"software.rds"))
check(data.frame(version=unname(software$version)),data.frame(version=c("1.38.0","1.8.0")),
      "installed regioneR and regioneReloaded")
for (file in c("archive.log","archive_initial.log","older_genome.log")) {
  lines <- readLines(file.path(review,file))
  keys <- if (file=="older_genome.log") settings$archive=="March" else settings$archive!="March"
  check(data.frame(md5=vapply(settings$md5[keys],function(v) any(grepl(v,lines,fixed=TRUE)),logical(1))),
    data.frame(md5=rep(TRUE,sum(keys))),paste(file,"object identities"))
  if (file!="older_genome.log") {
    saved <- trimws(lines)
    terms <- trimws(c(software$count,software$randomize))
    check(data.frame(lines=terms[terms %in% saved]),data.frame(lines=terms),paste(file,"sampler and hits"))
  }
}
check(settings[c("object","set_expression_lines","ranFUN","ntimes","contrasts")],
    data.frame(object=c("cw_obj","cw_mx_obj",rep("permtest",3)),
      set_expression_lines=c(1,1,123320,7837,7837),
      ranFUN=c("randomizeRegions","randomizeRegions","resampleRegions","resampleRegions","randomizeRegionsMasked"),
      ntimes=10000,contrasts=c(25,25,25,6,6)),"object settings")
ref <- read_o("older.tsv",old)
reported <- x
reported$source <- reported$source_column
id <- c("archive","source","target")
check(reported[names(ref)],ref,"older reported cells",key=id)
# Directly inspect all exports, without the Python pivot. Compare
# both older objects and the adjusted values recalculated in R.
for (name in unique(settings$archive)) {
  folder <- dirname(settings$path[settings$archive==name][1L])
  file <- list.files(folder,pattern="_multi[.]csv$",full.names=TRUE)
  csv <- read.csv(file,check.names=FALSE)
  keys <- sub("[.]order[.]id$","",grep("[.]order[.]id$",names(csv),value=TRUE))
  quoted <- do.call(rbind,lapply(keys,function(source) {
    cols <- function(field) csv[[paste(source,field,sep=".")]]
    data.frame(archive=name,source,target=cols("name"),n_query=cols("n_regionA"),n_target=cols("n_regionB"),
      overlaps=cols("n_overlaps"),mean=cols("mean_perm_test"),sd=cols("sd_perm_test"),
      standardized=cols("z_score"),normalized=cols("norm_zscore"),p=cols("p_value"),padj=cols("adj.p_value"))
  }))
  exported <- x[x$archive==name,]
  exported$source <- exported$csv_column
  check(exported[names(quoted)],quoted,paste(name,"multi.csv"),key=id,
        hits=c("p","padj"),signed=c("standardized","normalized"))
  for (origin in c("candidate","stored")) {
    a <- records[records$archive==name & records$origin==origin,]
    if (!nrow(a)) next
    tags <- function(t) paste(t$archive,t$source,t$target)
    check(a[setdiff(names(a),c("origin","any_hit"))],x[match(tags(a),tags(x)),setdiff(names(a),c("origin","any_hit"))],
          paste(name,origin,"direct pair counts"),key=id)
  }
}
mar <- read_o("genome_counts.tsv")
expected <- read_o("genome_counts.tsv",old)
mar$archived_n <- x$n_query[match(mar$query,x$source)]
mar$archived_pairs <- x$overlaps[match(paste(mar$query,mar$target),paste(x$source,x$target))]
check(mar,expected,"March full-peak sensitivity",key=c("query","target"))
stopifnot(sum(mar$all_pairs==mar$archived_pairs)==56L,sum(mar$with_summit_pairs==mar$archived_pairs)==63L)
m <- read_o("earlier_beds.tsv")
ctrl <- subset(m,archive=="September")
for (i in seq_len(nrow(ctrl))) {
  p <- read.delim(ctrl$path[i],header=FALSE,col.names=c("chrom","start","end"))
  p <- p[p$chrom %in% paste0("chr",1:19),]
  q <- readRDS(file.path(overlap,"control_marks.rds"))$mask
  inside <- logical(nrow(p))
  for (chr in unique(p$chrom)) {
    j <- p$chrom==chr
    s <- q$start[q$chrom==chr]
    e <- q$end[q$chrom==chr]
    inside[j] <- findInterval(p$end[j],sort(s),left.open=TRUE)-findInterval(p$start[j],sort(e))>0
  }
  p <- sort65(p[!inside,],c("chrom","start","end"))
  for (version in c("September_A","September_B")) {
    z <- sort65(d[[version]][[ctrl$name[i]]],c("chrom","start","end"))
    check(z,p,paste(version,ctrl$name[i],"all retained intervals"))
  }
}
save_checks("overlap_archive")
