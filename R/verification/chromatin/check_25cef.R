# Rscript verification/chromatin/check_25cef.R
# Require exact BAM/SRA metadata, IDs, positions, counts and discrete
# selections. Compare each displayed share and log ratio at its source
# precision. Replayed total agreement never implies a removed BAM ran.
source("verification/chromatin/compare_tables.R")
source("22_ubiquitin/bin_annotations.R")
oa <- "../investigations/ub_composition/other_assays"
res <- file.path(oa,"results")
audit <- "../reviews/opus_audit/code_delegates_2/results"
out <- "25_assays/tables"
routes <- file.path(out,"routes")
read1 <- list.files(file.path(out,"read1"),pattern="rds$",full.names=TRUE)
registry <- fread(file.path(out,"library_key.tsv"),na.strings="NA")
expect <- registry[(stage=="P12" & mark=="ub") | mark=="ring1b"]
stopifnot(setequal(basename(read1),paste0(expect$library,".rds")))
from_25d <- fread(file.path(out,"assay_counts.tsv"),na.strings="NA")[route=="samtools"]
observations <- lapply(read1,readRDS)
paired <- rbindlist(lapply(observations,"[[","summary"))
prefixes <- rbindlist(lapply(observations,function(x)cbind(sample=x$summary$sample,x$prefix)))
stopifnot(!anyDuplicated(prefixes$sample))
write_prefix <- "verification/chromatin/25c_prefixes.tsv"
fwrite(prefixes,write_prefix,sep="\t")
for (x in observations) {
  id <- x$summary$sample
  both <- readRDS(file.path(out,"counts",paste0(id,".rds")))$chromosomes[version=="read1"]
  keys <- paste(rep(class_names,each=4L),rep(overlay_names,8L),sep="__")
  for (j in seq_len(nrow(both))) {
    d <- x$classes[chrom==both$chrom[j]][order(cell)]
    stopifnot(all(d$unique==as.numeric(both[j,..keys])),
              all(d$raw==as.numeric(both[j,paste0("dup_",keys),with=FALSE])))
  }
}
for (k in c("RING1B_adult","H2AK119ub_P12")) {
  x <- from_25d[assay==k]
  meta <- expect[match(x$sample,library)]
  current <- paired[match(x$sample,sample)]
  prefix <- prefixes[match(x$sample,sample)]
  stopifnot(all(x$n_q30==current$autosomes),all(x$n_unique==current$unique),
            all(current$records==prefix$n))
  x[,path:=meta$bam]
  x[,c("n_all","n_read1_q30_records","n_autosomal","n_tlen0_dropped","n_rnext_not_equal"):=
       list(current$records,current$records,current$autosomes,current$zero,current$mate_other)]
  x[,qname_prefixes:=sprintf('{"%s": %d}',prefix$prefix,prefix$n)]
  y <- fread(file.path(res,paste0("counts_",k,"_samtools.tsv")),na.strings=c("","NA"),
             colClasses=list(character="date"))
  y[,qname_prefixes:=gsub('""','"',qname_prefixes,fixed=TRUE)]
  compare_tables(paste0("25c_",k),x,y,"sample")
}
# P12 original lab subsets, then the downstream realignment comparison.
measure <- rbindlist(lapply(list.files(routes,"_lab.tsv$",full.names=TRUE),fread))
lab <- data.table(library=c("H3K27me3EarlyCtrl1","H3K27me3EarlyMut1"),lab_read1_q30=c(895882,895731),
  all_pairs=c(1944382,1939323),proper=c(1017919,996301),autosomes=c(959389,955670),
  mapq30=c(895882,895731),sex_x=c(54995,37203),sex_y=c(2000,1954),disagree_tlen=0L)
compare_tables("25e_spots",measure,lab,"library")
p <- fread(file.path(routes,"route_parity_shares.tsv"))
y <- fread(file.path(audit,"route_parity_shares.tsv"))
columns <- setdiff(names(p),c("library","route","n_unique","readable"))
p[,(columns):=lapply(.SD,signif,6),.SDcols=columns]
compare_tables("25e_lab",p[startsWith(route,"lab")],y[startsWith(route,"lab")],"library")
x <- fread(file.path(routes,"route_parity_effects.tsv"))
for (name in names(x)[-1L]) x[,(name):=round(get(name),5)]
y <- fread(file.path(audit,"route_parity_effects.tsv"))
setnames(y,1L,"class")
compare_tables("25e_derived",x,y,"class")
print(fread(file.path(routes,"inputs.tsv")))
# Two sets of adult alignment Parquet records. The check begins at the
# fastp and Bowtie reports and retained paired reads, not the raw FASTQs.
saved <- rbindlist(lapply(list.files(file.path(res,"align_records"),pattern="json$",full.names=TRUE),
                          function(path)as.data.table(jsonlite::fromJSON(path))))
# Nonautosomal proper pairs include other contigs beyond X and Y.
saved[,other:=proper-autosomes]
excluded <- saved[,.(accession,other,sex_x,sex_y,unassigned=other-sex_x-sex_y)]
print(excluded)
fwrite(excluded,"verification/chromatin/25e_nonautosomal.tsv",sep="\t")
qc <- fread(file.path(routes,"public_alignment_qc.tsv"))
stopifnot(all(qc$copies==2L))
compare_tables("25e_qc",qc[,!c("copies")],saved[,!c("sex_x","sex_y","disagree_tlen","bowtie2_log")],"accession")
assignment <- fread(file.path(routes,"me3_identity.tsv"))
nums <- grep("conc_|overall|lab_input_over",names(assignment),value=TRUE)
assignment[,(nums):=lapply(.SD,signif,5L),.SDcols=nums]
compare_tables("25e_identity",assignment,file.path(res,"me3_identity.tsv"),"public_name")

# Read each archived manifest as a record of which rows were requested.
# Independently match it to the original SRA metadata reconstructed in 20a.
metadata <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
checks <- list()
for (path in list.files(file.path(oa,"manifests"),"tsv$",full.names=TRUE)) {
  man <- fread(path,colClasses="character",na.strings="")
  lookup <- metadata[match(man$srr,run_accession)]
  missing <- is.na(man$srr)
  result <- lookup$public_name==man$public_name & ifelse(grepl("mutant",lookup$xml_title),"mut","ctrl")==man$genotype &
            lookup$collection_date==man$date & lookup$sex==man$sex & lookup$age==man$age
  checks[[path]] <- data.table(source=basename(path),sample=man$sample,srr=man$srr,
      check=ifelse(missing,"no public record (lab-only)","name/genotype/date/sex/age"),ok=missing | result)
}
for (f in c("expansion_libraries.tsv","pilot_libraries.tsv")) {
  d <- fread(file.path("28_spike/tables/input",f),colClasses="character")
  q <- metadata[match(d$run,run_accession)]
  checks[[f]] <- data.table(source=f,sample=d$library,srr=d$run,check="name/genotype/date/sex/spots",
     ok=d$library==q$public_name & d$collection_date==q$collection_date & d$sex==q$sex &
        as.numeric(d$spots)==q$spots & grepl("Mut",d$library)==grepl("mutant",q$xml_title))
}
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
for (folder in c("polycomb/fragments","opus/fragments_me3_adult")) {
  path <- file.path(work,"retained",folder,paste0(qc$accession,".parquet"))
  checks[[folder]] <- data.table(source="align_records",sample=qc$label,srr=qc$accession,
                                 check=paste("sha256",path),ok=qc$copies==2L)
}
fresh <- fread("verification/chromatin/25b_paired.tsv")[startsWith(sample,"H2AK119ub")]
checks$paired <- fresh[,.(source="bam_pairs_records",sample,srr=NA_character_,
   check=paste("sha256",file.path(work,"scratch/opus/other_assays/fragments",paste0(sample,".parquet"))),
   ok=nchar(sha256)==64L)]
checks$prefix <- prefixes[startsWith(sample,"H2AK119ub"),
  .(source="qname_prefixes",sample,srr=prefix,check=paste0("single prefix ['",prefix,"']"),
    ok=prefix==metadata$run_accession[match(sample,metadata$public_name)])]
verified <- rbindlist(checks)
compare_tables("25e_manifests",verified,file.path(audit,"identity_checks.tsv"),c("source","sample","check"))
fwrite(verified,"verification/chromatin/25e_registered.tsv",sep="\t")
share_dir <- file.path(out,"share")
for (k in c("library_shares","library_enrichment","unit_effects","mean_effects")) {
  x <- fread(file.path(share_dir,paste0(k,".tsv")),colClasses="character")
  x <- x[definition=="historical" & assay!="H2AK119ub_adult_reference"]
  if (k=="mean_effects") x <- x[cohort=="all"]
  y <- fread(file.path(res,paste0(k,".tsv")),colClasses="character")
  x <- x[,names(y),with=FALSE]
  ids <- intersect(names(y),c("assay","sample","route","dedup","date","genotype","pair","unit_type","unit"))
  numeric <- setdiff(names(y),ids)
  y[,(numeric):=lapply(.SD,as.numeric),.SDcols=numeric]
  x[,(numeric):=lapply(.SD,as.numeric),.SDcols=numeric]
  continuous <- setdiff(numeric,grep("^n_|^readable_total|__n_neg$",numeric,value=TRUE))
  x[,(continuous):=lapply(.SD,function(x)as.numeric(sprintf("%.6g",x))),.SDcols=continuous]
  compare_tables(paste0("25f_",k),x,y,ids)
}
t <- fread(file.path(share_dir,"territory_shares.tsv"))[definition=="historical",
         .(V1=group,V2=signif(fraction,6L))]
orig <- fread(file.path(res,"territory_shares.tsv"),header=FALSE)
compare_tables("25f_territory",t,orig,"V1")
