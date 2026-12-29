# 24_offsets/section_24p_scale_groups.R
# Which tracks might have shared a 99th-percentile normalization run?
# Unit is a plotted library paired with its possible immediate input.
# Inputs are the 02a catalog, 20a collection and flowcell identities,
# the adult normalization directory and the single-file tracks used in the lab.
# Outputs are tables/sets.tsv, sets_joint.tsv, sets_proxy.tsv and skipped.tsv.
# Working directory is research/R
# Rscript 24_offsets/section_24p_scale_groups.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "24_offsets/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
norm <- "/media/rs_256/normalization"
sdsc <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"sdsc/bigwigs")
hic <- "/data2/rs_256/hic/ref_bigwigs"
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv",colClasses="character")
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character")
local <- fread("20_fragments/tables/local_bams.tsv",colClasses="character")
available <- list.files(norm)
stopifnot(!anyDuplicated(public$public_name),!anyDuplicated(tracks$track))

# 24p.1  Recover the collection dates independently of plotting order ----
# Adult H3K27me3 plotted tracks 1 and 2 correspond to public runs 2
# and 1 in each genotype. The direct registration checks are in 24l.
prefix <- c(ub="H2AK119ubLate",ac="H3K27acLate",me3="H3K27me3Late",atac="ATAC")
me3_order <- c("2","1","3","4")
dated <- tracks[stage=="adult" & mark %in% names(prefix)]
dated[,number:=replicate]
dated[mark=="me3",number:=me3_order[as.integer(replicate)]]
dated[,group:=ifelse(mark=="atac",condition,ifelse(condition=="ctrl","Ctrl","Mut"))]
dated[,sample:=paste0(prefix[mark],group,number)]
dated[,date:=public$collection_date[match(sample,public$public_name)]]
if (anyNA(dated$date)) {
  print(dated[is.na(date),.(sample,track)])
  stop("Missing collection date")
}
print(dated[mark=="me3",.(track,sample,date)])

# Associate a plotted track with the input to its last normalization.
# H2AK119ub had chained inputs. The plot directory uses shortened names.
base_path <- function(path) {
  name <- basename(path)
  previous <- sub("_rnorm[.]bw$",".bw",name)
  eligible <- grepl("[.]bam_norm_rnorm[.]bw$",name) |
    (startsWith(path,"/data/rs_256/genomewide_plots/") & grepl("^H2AK119ub(Ctrl|Mut)[0-9][.]bw$",name))
  ifelse(eligible & previous %in% available,file.path(norm,previous),"")
}
catalog <- tracks[,.(set_id=paste(stage,mark,sep="_"),stage,mark,condition,track,replicate,role,
                     batch,batch_source="manifest",batch_sensitivity="",path,source="manifest")]
catalog[stage=="adult" & mark=="gst",set_id:=paste(set_id,batch,sep="_")]
catalog[batch %in% c("all","main","proxy","ref"),batch_source:=paste0("manifest:",batch)]
catalog[batch %in% c("all","main","proxy","ref"),batch:="pooled"]
catalog[dated,on="track",`:=`(batch=i.date,batch_source=paste0("public_metadata:",i.sample))]
catalog[stage=="adult" & mark %in% c("z","zac","zub"),
        batch_sensitivity:=sub(":[^:]*$","",local$flowcell_lane[match(track,local$track)])]
stopifnot(!anyNA(catalog$batch_sensitivity))

# 24p.2  Identify additional normalization outputs and account for omissions ----
# Filename grouping here is technical. In particular the May 260522
# libraries remain subject to the separate antibody and deletion checks.
pattern <- paste0("^sorted_([0-9]{6})_index_([0-9]+)_Bap1_?Math1_adult_(ctrl|mut)",
                  "(?:_([0-9]))?_([A-Za-z0-9]+)_S[0-9]+(?:_L[0-9]+)?_aligned_reads[.]bam_norm_rnorm[.]bw$")
extra <- skipped <- list()
for (name in sort(available[endsWith(available,"_rnorm.bw")],method="radix")) {
  path <- file.path(norm,name)
  if (path %in% tracks$path) next
  match_fields <- regmatches(name,regexec(pattern,name,perl=TRUE))[[1L]]
  if (length(match_fields)>0L) {
    date <- match_fields[2L]
    index <- match_fields[3L]
    genotype <- match_fields[4L]
    number <- if (nzchar(match_fields[5L])) match_fields[5L] else index
    mark <- match_fields[6L]
    track <- paste("extra",mark,genotype,date,paste0("idx",index),sep="_")
  } else if (grepl("pAG",name) && grepl("H3K4me3",name)) {
    date <- "260404"
    number <- "1"
    genotype <- "ctrl"
    mark <- "H3K4me3pAG"
    track <- if (grepl("new",name)) "extra_pAGnew" else "extra_pAGold"
  } else {
    reason <- if (name %in% basename(tracks$path)) "same basename, test byte identity" else
      if (grepl("^H2AK119ub(Ctrl|Mut)[0-9]_rnorm[.]bw$",name)) "adult H2AK119ub plot copy" else
      if (grepl("noRx|PRC1inhibit",name)) "different treatment comparison" else "unclassified"
    skipped[[name]] <- data.table(file=name,reason=reason)
    next
  }
  extra[[name]] <- data.table(set_id=paste("extra",mark,date,sep="_"),stage="adult",mark=mark,
                   condition=genotype,track=track,replicate=number,role="extra",batch=date,
                   batch_source="filename",batch_sensitivity="",path=path,source="extra_media")
}
sets <- rbind(catalog,rbindlist(extra))
sets[,base_path:=base_path(path)]
setcolorder(sets,c(setdiff(names(sets),"source"),"source"))
stopifnot(!anyDuplicated(sets$track),all(file.exists(sets$path)),all(file.exists(sets[base_path!="",base_path])))
print(sets[,.(ctrl=sum(condition=="ctrl"),mut=sum(condition=="mut"),base=sum(base_path!="")),by=set_id])
write_precise(sets,file.path(out,"sets.tsv"))
write_precise(rbindlist(skipped),file.path(out,"skipped.tsv"))

# 24p.3  Alternative run memberships suggested by the raw scale patterns ----
# Pool all three adult GST collections or pool the April samples across
# ages. Conversely, split adult CTCF by its preparation.
joint <- rbindlist(list(sets[stage=="adult" & mark=="gst"][,set_id:="gst_adult_all16"],
   sets[set_id %in% c("P12_gst","adult_gst_260404")][,set_id:="gst_260404_all6"],
   sets[set_id=="adult_ctcf"][,set_id:=paste0("ctcf_",batch)]))
write_precise(joint,file.path(out,"sets_joint.tsv"))

# 24p.4  Keep single-file proxies separate from biological replicates ----
filenames <- c(ub="H2AK119ub",ac="H3K27ac",me3="H3K27me3",k36me3="H3K36me3",mecp2="MeCP2",
               atac="ATAC",k27me1="H3K27me1",k4="H3K4me3",z="H2Az")
proxy <- rbindlist(lapply(names(filenames),function(k) {
  location <- if (k=="z") hic else sdsc
  suffix <- if (k=="atac") c("ctrl","mut") else c("Ctrl","Mut")
  data.table(set_id=paste0("proxy_",k),stage="adult",mark=k,condition=tolower(suffix),
          track=paste("proxy",k,tolower(suffix),sep="_"),replicate="1",role="proxy",batch="pooled",
          batch_source="single file",batch_sensitivity="",
          path=file.path(location,paste0(filenames[k],suffix,".bw")),base_path="",
          source=if (k=="z") "ref_bigwigs_proxy" else "sdsc_proxy")
}))
stopifnot(all(file.exists(proxy$path)))
write_precise(proxy,file.path(out,"sets_proxy.tsv"))
cat(nrow(sets),"tracks,",nrow(joint),"alternative assignments,",nrow(proxy),"proxies saved in",out,"\n")

