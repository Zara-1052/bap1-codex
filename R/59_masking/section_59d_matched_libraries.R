# 59_masking/section_59d_matched_libraries.R
# Which libraries were mapped to both references using the same trimmed reads?
# Unit: a named public run mapped to one reference and a recorded set of mates.
# Inputs: 20a metadata, 45ad normal libraries, original fastp and mapper receipts,
# archived fragment Parquets from the lab and full mm10 mappings.
# Outputs: 59_masking/tables/{library_inputs.rds,library_inputs.tsv,remap_status.tsv,
# mate_identity.tsv,chunk_totals.tsv.gz,implementations.tsv,conversion.tsv}
# Working directory: research/R
# Rscript 59_masking/section_59d_matched_libraries.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/paired_reads.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
dir.create(mask_tables,showWarnings=FALSE,recursive=TRUE)
read_info <- function(path) data.table::fread(path,data.table=FALSE,na.strings="NA",integer64="double")
experiment <- read_info("20_fragments/tables/public_metadata.tsv")
normal <- read_info("45_acquisition/normal/H3K4me3_metadata.tsv")
reader <- jsonlite::fromJSON
binaries <- file.path(work_root,"environments/mariner_env/bin")
archives <- list(lab=lab_records,full=second_records)
raw <- file.path(work_root,"scratch/fragments")
full <- file.path(work_root,"scratch/masking/fragments")

# 1. Check the retained implementation and assembly identities.
# The full mapping used the original read filter and seed, changing
# the Bowtie index. Both versions were tested by sequence in 04b.
engine <- reader(file.path(second_records,"implementation.json"))
implementation <- c(engine="../investigations/fragments/align.py",
        binary=file.path(work_root,"retained/fragments/pairs"),
        mapper=file.path(binaries,"bowtie2-align-s"),fastp=file.path(binaries,"fastp"),
        metadata=file.path(lab_records,"public_metadata.tsv"))
digests <- data.frame(role=names(implementation),path=unname(implementation),sha256=unname(vapply(implementation,file_sha,"")))
stopifnot(all(digests$sha256==unlist(engine[digests$role])),
          identical(file_sha(file.path(work_root,"retained/masking/fragments/pairs")),engine$binary))
index <- read_info("04_reference/tables/index_files.tsv")
stopifnot(nrow(index)==8L,all(file.size(file.path(work_root,"reference_data/mm10_full",index$name))==index$bytes))
write_precise(digests,file.path(mask_tables,"implementations.tsv"))

# 2. Keep the two adult studies separate and reconstruct the planned
# order of the calls. Order by original files first, replicate, then
# control before mutant. The balanced subset was fixed before analysis.
adult <- experiment %>% filter(grepl("^(H3K27ac|H2AK119ub)_late_",xml_title)) %>%
    transmute(run=run_accession,number=as.integer(sub("SRR371015","",run_accession)),
        label=public_name,assay=sub("_[^_]+$","",xml_title),condition=sub(".*_","",xml_title),
        age,sex,day=collection_date,spots,bases,rep=as.integer(sub(".*([1-6])$","\\1",public_name)),
        archive=is.na(url1)) %>% arrange(assay,archive,rep,condition)
stopifnot(!anyDuplicated(adult$run),sum(adult$assay=="H2AK119ub_late")==12L,
          sum(adult$assay=="H3K27ac_late")==10L)
adult$paired <- adult$number %in% c(pairs_by_study$ac_2,pairs_by_study$ub_3)
adult$trimmed <- file.exists(file.path(second_records,paste0(adult$run,"_trim.json")))
adult$completed <- file.exists(file.path(second_records,paste0(adult$run,"_complete.json")))
adult$input_present <- vapply(adult$run,function(name) {
  files <- c(file.path(raw,name,paste0(name,".sra")),file.path(raw,name,c("in1.fq.gz","in2.fq.gz")))
  files <- c(files,Sys.glob(file.path(c(raw,full),name,"*.trim?.fq.gz")))
  any(file.exists(files))
},TRUE)
print(adult[c("run","assay","condition","rep","paired","trimmed","completed","input_present")])
stopifnot(all(adult$completed[adult$paired]))
write_precise(adult,file.path(mask_tables,"remap_status.tsv"))

# 3. Compare the run, raw pairs, post-filter counts, processing
# route and the recorded hashes of every ordered mate. Retain the
# extra unpaired H3K27ac run as evidence, never in a paired summary.
matches <- conversion <- list()
for (run in adult$run[adult$trimmed]) {
  row <- adult[adult$run==run, ]
  file <- paste0(run,"_trim.json")
  left <- reader(file.path(lab_records,file))
  right <- reader(file.path(second_records,file))
  stopifnot(right$run==run,row$spots==right$total_pairs,
            identical(left$hashes,right$hashes))
  for (field in c("total_pairs","route","filtered_pairs","summary","filtering"))
     if (!identical(left[[field]],right[[field]])) stop(run," disagrees on ",field)
  tags <- names(right$hashes)
  stopifnot(!anyDuplicated(tags),length(tags)==2L*length(right$pairs))
  if (row$completed) {
    recorded <- reader(file.path(second_records,paste0(run,"_mates.json")))
    stopifnot(recorded$perfect_filtered_match,recorded$paired==row$spots,
           recorded$n_trim_equal==length(tags),recorded$n_trim==length(tags),
           recorded$after==right$filtered_pairs)
  }
  matches[[run]] <- data.frame(run,file=tags,hash=unlist(right$hashes),paired=row$paired,
                  completed=row$completed,after=right$filtered_pairs,row.names=NULL)
}
# These three normalized SRA conversions had their own checkpoint.
# Re-reading a receipt checks identity, not regenerated FASTQ content.
for (number in c(67,75,66)) {
  run <- paste0("SRR371015",number)
  row <- adult[adult$run==run, ]
  record <- reader(file.path(lab_records,paste0(run,"_conversion.json")))
  info <- record$source
  stopifnot(record$route=="normalized_sra",row$archive,row$bases==row$spots*202,
            info$accession==run,info$original_pairs==row$spots,info$metadata==engine$metadata,
            info$engine==engine$engine,
            info$converter==file_sha("../investigations/rna/quantify_public_rna.py"))
  conversion[[run]] <- bind_rows(lapply(names(record$files),function(mate)
      data.frame(run,archive_md5=record$archive_md5,mate,record$files[[mate]],
                 present=file.exists(file.path(raw,run,mate)))))
}
write_precise(bind_rows(matches),file.path(mask_tables,"mate_identity.tsv"))
write_precise(bind_rows(conversion),file.path(mask_tables,"conversion.tsv"))

# 4. The common normal H3K4me3 pair set uses P12 versus P94 for
# the age contrast. Both of its mappings used one trim record per sample.
# Never pool these animals with adult Bap1 chromatin measurements.
metadata <- bind_rows(adult %>% select(run,number,label,assay,condition,age,sex,day,spots,bases,rep),
         normal %>% transmute(run=run_accession,number=as.integer(sub("SRR303396","",run_accession)),
                label=public_name,assay="H3K4me3_normal",condition=stage,age=stage,sex,
                day=collection,spots,bases,rep))
roster <- chunks <- list()
for (assembly in names(archives)) {
  chosen <- unique(c(pairs_by_study$ac_2,pairs_by_study$normal,
              if (assembly=="lab") pairs_by_study$ub_6 else pairs_by_study$ub_3,
              if (assembly=="full") 54L))
  for (number in chosen) {
    one <- metadata[metadata$number==number, ]
    stopifnot(nrow(one)==1L)
    run <- one$run
    tag <- paired_tag(number,assembly)
    other <- number>=87L
    folder <- if (other) normal_records else archives[[assembly]]
    proof <- reader(file.path(folder,paste0(run,"_",if (other) assembly else "complete",".json")))
    trim_path <- file.path(folder,paste0(run,"_trim.json"))
    trim_info <- reader(trim_path)
    if (other) {
      stopifnot(proof$run==run,proof$name==one$label,proof$assembly==assembly,proof$stage==one$condition,
                proof$rep==one$rep,proof$raw==one$spots)
      file <- file.path(work_root,"retained/acquisition/normal",paste0(run,"_",assembly,".parquet"))
      chunk <- proof$steps
      sha <- proof$hash
    } else {
      stopifnot(proof$accession==run,proof$label==one$label,proof$raw_pairs==one$spots,
                proof$source==trim_info$route)
      group <- if (assembly=="lab") "fragments" else "masking/fragments"
      file <- file.path(work_root,"retained",group,paste0(run,".parquet"))
      chunk <- proof$chunks
      sha <- proof$sha256
    }
    if (file_sha(file)!=sha) stop("Fragment digest differs for ",file)
    stopifnot(file.size(file)==proof$bytes,trim_info$run==run,one$spots==trim_info$total_pairs,
         trim_info$filtered_pairs==proof$all_pairs,trim_info$summary$before_filtering$total_reads==2*one$spots,
         trim_info$summary$before_filtering$total_bases==one$bases,identical(chunk$chunk,trim_info$pairs))
    for (field in c("all_pairs","proper","autosomes","mapq30","sex_x","sex_y","disagree_tlen"))
      stopifnot(sum(chunk[[field]])==proof[[field]])
    chunks[[tag]] <- data.frame(run,index=assembly,chunk)
    roster[[tag]] <- data.frame(one,index=assembly,source=sha,path=file,raw=one$spots,after=proof$all_pairs,
        autosomes=proof$autosomes,mapq30=proof$mapq30,trim=file_sha(trim_path),included=number!=54L)
  }
}
all <- bind_rows(roster)
included <- all[all$included, ]
print(all %>% group_by(assay,index,included) %>% summarise(libraries=n(),raw=sum(raw),trimmed=sum(after),
                  autosomal=sum(autosomes),.groups="drop"))
saveRDS(included,file.path(mask_tables,"library_inputs.rds"))
write_precise(all,file.path(mask_tables,"library_inputs.tsv"))
write_precise(bind_rows(chunks),file.path(mask_tables,"chunk_totals.tsv.gz"))
cat("Verified",nrow(included),"mapping products for paired comparisons. Saved under",mask_tables,"\n")
