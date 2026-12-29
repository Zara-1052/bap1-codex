# From research/R   Rscript verification/rna/check_62_release.R
source("verification/rna/mixture_tables.R")
study <- dirname(reference62)
catalog <- read62("inventory.tsv",reference62)
old <- read62("inventory.tsv","verification/rna/iterations/62_record")
stopifnot(identical(catalog,old))
input <- file.path(study,catalog$file)
stopifnot(all(file.size(input)==catalog$bytes),all(vapply(input,sha,"")==catalog$sha256))
# Recheck every logged status and program version, including both
# failed attempts. Their original program snapshots live under logs/.
logs <- list.files(file.path(study,"logs"),pattern="[.]log$",full.names=TRUE)
versions <- lapply(logs,function(path) {
  lines <- readLines(path,warn=FALSE)
  header <- strsplit(lines[2]," +")[[1]]
  source <- switch(basename(path),"qc.log"="logs/initial_qc.py","record.log"="logs/initial_record.py",header[2])
  stopifnot(sha(file.path(study,source))==header[1])
  failed <- basename(path) %in% c("record.log","qc.log")
  stopifnot(tail(lines,1)==if (failed) "exit_code=1" else "exit_code=0")
  data.frame(log=basename(path),source=source,sha256=header[1],status=tail(lines,1))
})
write.table(do.call(rbind,versions),"verification/rna/62_sources.tsv",quote=FALSE,sep="\t",row.names=FALSE)

# Follow each supplied product to a new result and its independent test.
names_by_stage <- list(c=c("selected","profiles","pools","fold_bounds","allowed_variation"),
  d=c("ranks","chromosome_sums","split_results","bounds"),e=c("occupancy","rank_check"),
  f=c("missing_profiles","measurement_sensitivity","recovery_ratios"),
  g=c("nucleus_measurements","nucleus_scores","nucleus_summary","nucleus_crosscheck"),
  g2=c("coverage_profiles","coverage_limits"),h=c("joint_profiles","joint_missing","independent_recovery","missing_dyads"),
  i=c("global_depth","depth_by_pool","depth_contrasts","threshold"),
  j=c("ena_bisulfite","ena_other","laas_runs","laas_tracks","methbase_tracks"),
  k=c("methbase_downloads","mapped_files","mapped_counts"),l=c("laas_summary","laas_levels","laas_alignment","laas_chromosome_sums"),
  m="verified",n=c("geo_offset","geo_offset_chrom","geo_overlap","geo_overlap_chrom","geo_pair","geo_pair_chrom"),
  n2=c("geo_checked","geo_panels"),o="chr19_check",p="substitution",
  q=c("matched_reference_levels","matched_reference_screens","matched_reference"),
  r=c("plotted","profiles.pdf","profiles.png"),s="observed_pairs",
  t=c("rescreen_assignments","rescreen"),u="coverage_sensitivity",v="sampling_support",w="sampling")
map <- setNames(rep(names(names_by_stage),lengths(names_by_stage)),unlist(names_by_stage))
products <- catalog[startsWith(catalog$file,"results/"),]
files <- basename(products$file)
integrated <- c("q","s","t","u","v","w")
extra <- paste0(unlist(names_by_stage[integrated],use.names=FALSE),".tsv")
keys <- sub("[.]tsv([.]gz)?$","",c(files,extra))
stopifnot(!anyDuplicated(keys),setequal(keys,names(map)))
links <- lapply(c(files,extra),function(file) {
  stage <- map[[sub("[.]tsv([.]gz)?$","",file)]]
  section <- if (stage=="t") "t2" else stage
  program <- Sys.glob(paste0("62_mixture_critique/section_62",section,"_*.R"))
  earlier <- if (stage %in% integrated) file.path("../reviews/integrated",file) else file.path(reference62,file)
  figure <- grepl("[.](pdf|png)$",file)
  report <- paste0("verification/rna/62",switch(stage,q="q_connected",u="u_order",v="vw",w="vw",stage),".tsv")
  current <- if (figure) file.path("62_mixture_critique/figures",file) else file.path(out,file)
  if (stage=="u") current <- "verification/rna/iterations/62u_order/coverage_sensitivity_handoff.tsv"
  if (stage=="s") current <- file.path(out,"observed_pairs_handoff.tsv")
  stopifnot(length(program)==1L,file.exists(program),file.exists(current),file.size(current)>0,
            all(read.delim(report)$pass))
  if (stage=="q") stopifnot(all(read.delim("verification/rna/62q_supplied.tsv")$pass))
  data.frame(source=earlier,version=sha(earlier),section=program,output=current,
    generated_sha256=sha(current),comparison=report)
})
write.table(do.call(rbind,links),"verification/rna/62_release.tsv",sep="\t",quote=FALSE,row.names=FALSE)
cat(length(versions),"program logs including the two failed versions.\n")
cat(length(files),"critique products and",length(extra),"integrated follow-up tables mapped.\n")
