# 20_fragments/section_20c2_input_checks.R
# Which public runs failed the initial file check, and why did H2A.Z
# require a different local denominator?
# Unit: one submitted file, one accession or one locally aligned BAM.
# Inputs: 20a metadata, local SRA XML and the 20b and 20c depth records.
# Outputs: tables/input_checks/ historical decisions for every file and BAM.
# No download, trimming or mapping occurs in this section.
# Working directory: research/R
# Rscript 20_fragments/section_20c2_input_checks.R

library(data.table)
library(xml2)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
root <- "20_fragments/tables"
out <- file.path(root,"input_checks")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
metadata <- fread(file.path(root,"public_metadata.tsv"),integer64="double")
measured <- fread(file.path(root,"public_depth.tsv"))
runs <- fread(file.path(root,"realignments.tsv"))
local <- fread(file.path(root,"local_bams.tsv"))
archives <- lapply(Sys.glob(file.path(work,"downloads/bap1/sra_part*.xml")),read_xml)
first <- "https://sra-pub-src-1.s3.amazonaws.com/"
second <- "https://sra-pub-src-2.s3.amazonaws.com/"
normalized <- "https://sra-pub-run-odp.s3.amazonaws.com/"
special <- "SRR37101534"

# 20c2.1  Keep each mate and archive record with its submitted ID ----
# Two listed original FASTQs meant using both. If either link was
# unavailable the analysis instead required the normalized archive.
original <- metadata[!is.na(url1) & !is.na(url2)]
missing <- metadata[is.na(url1) | is.na(url2)]
files <- rbindlist(lapply(1:2,function(mate) {
  original[,.(run=run_accession,sample=public_name,route="original",part=paste0("R",mate),
              url=get(paste0("url",mate)),size=as.numeric(get(paste0("size",mate))),
              md5=get(paste0("md5",mate)),mirror=NA_character_)]
}))
read_archive <- function(run_id) {
  key <- sprintf(".//RUN[@accession='%s']//SRAFile[@semantic_name='SRA Normalized']",run_id)
  found <- do.call(c,lapply(archives,function(document)as.list(xml_find_all(document,key))))
  if (length(found)!=1L) stop(run_id," normalized archive count ",length(found))
  record <- found[[1L]]
  urls <- xml_attr(xml_find_all(record,"./Alternatives"),"url")
  candidate <- paste0(normalized,"sra/",run_id,"/",run_id)
  selected <- urls[urls==candidate]
  data.table(run=run_id,sample=missing[run_accession==run_id,public_name],route="normalized_sra",
             part="archive",url=xml_attr(record,"url"),size=as.numeric(xml_attr(record,"size")),
             md5=xml_attr(record,"md5"),mirror=if(length(selected)==1L) selected else NA_character_)
}
objects <- rbindlist(lapply(missing$run_accession,read_archive))
inventory <- rbind(files,objects)
stopifnot(!anyDuplicated(inventory,by=c("run","part")),setequal(inventory$run,metadata$run_accession),
          all(inventory$size>0),all(nchar(inventory$md5)==32L))

# 20c2.2  Test the historical host lists without opening the links ----
# The first program accepted only one source location for original mates.
# The later revision admitted the second. For SRR37101534 the normalized
# archive also had to use its own listed alternate location.
inventory[,host:=sub("/.*$","",sub("^https://","",url))]
inventory[,initial:=startsWith(url,first) | startsWith(url,normalized)]
inventory[,additional_host:=initial | startsWith(url,second)]
fallback <- inventory[run==special]
stopifnot(nrow(fallback)==1L,fallback$sample=="H3K27me1LateMut4",
          fallback$size==1842661080,fallback$md5=="ade717b7ee553cbab08d74a03c1aaa79",
          fallback$mirror==paste0(normalized,"sra/",special,"/",special),
          metadata[run_accession==special,spots]==33000535,
          metadata[run_accession==special,xml_title]=="H3K27me1_late_mutant")
inventory[,accepted:=additional_host | (run==special & !is.na(mirror))]
inventory[,chosen:=url]
inventory[run==special,chosen:=mirror]
inventory[,realigned:=run %in% runs$run]
print(inventory[initial==FALSE,.(run,sample,part,host,realigned)])
decisions <- inventory[,.(files=.N,initial=all(initial),additional_host=all(additional_host),
                           accepted=all(accepted)),by=.(run,sample,route,realigned)]
observed <- merge(decisions[realigned==TRUE],measured[,.(run,sample,route,raw_pairs,autosomes,mapq30)],
                  by=c("run","sample","route"),all=TRUE)
stopifnot(nrow(observed)==nrow(runs),all(observed$accepted),
          all(observed$raw_pairs==metadata$spots[match(observed$run,metadata$run_accession)]))
print(decisions[,.(runs=.N,first=sum(initial),revised=sum(additional_host),
                   after_mirror=sum(accepted)),by=realigned])
fwrite(inventory,file.path(out,"files.tsv"),sep="\t",na="NA")
fwrite(decisions,file.path(out,"runs.tsv"),sep="\t")
fwrite(observed,file.path(out,"realigned.tsv"),sep="\t")

# 20c2.3  Match the source of the local read-pair denominator ----
# For the early H3K27ac samples and ATAC, the local prefilter pair counts
# have a known submitted spot total. The H2A.Z libraries lack that key.
# For them each pair must account for two indexed alignment records.
counts <- rbindlist(lapply(Sys.glob(file.path(root,"bam_counts/*.tsv")),fread),fill=TRUE)
bam <- merge(local[,.(sample,bam,run,assay,stage,public_pairs)],counts,by=c("sample","bam"),all=TRUE)
stopifnot(!anyDuplicated(bam$sample),nrow(bam)==nrow(local),!anyNA(bam$all_pairs))
bam[,variant:=startsWith(sample,"variant_")]
bam[,original_group:=assay=="ATAC" | (assay=="H3K27ac" & stage=="P12")]
bam[,public_ok:=all_pairs>=.4*public_pairs & all_pairs<=public_pairs]
bam[,indexed_ok:=2*all_pairs==records]
bam[,valid:=ifelse(variant,indexed_ok,public_ok)]
print(bam[,.(n=.N,public_denominator=sum(!is.na(public_pairs)),variant_denominator=sum(variant),
             public_passes=sum(public_ok,na.rm=TRUE),variant_passes=sum(indexed_ok & variant,na.rm=TRUE)),
          by=original_group])
stopifnot(all(bam[original_group==TRUE,public_ok]),all(bam[variant==TRUE,indexed_ok]))
fwrite(bam,file.path(out,"local_bams.tsv"),sep="\t",na="NA")
cat("Saved input eligibility checks in",out,"\n")
