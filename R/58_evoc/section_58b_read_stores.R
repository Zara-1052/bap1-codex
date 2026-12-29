# 58_evoc/section_58b_read_stores.R
# Can an unmerged store put counts back on each side of the correct CpG?
# Unit: one site, two strand slots, one count field and one library.
# Inputs: 58a request, adult control and E14 Zarr stores, 50d pUC19 BAM counts.
# Optional inputs: original adult and P12 genome stores (absent on this machine).
# Outputs: 58_evoc/tables/{store_support.tsv,plasmid.rds,example.rds,store_inputs.tsv}
# and a new ZIP only when the specified genomic stores are present.
# Working directory: research/R
# Rscript 58_evoc/section_58b_read_stores.R

source("58_evoc/zarr_counts.R")
root <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal")
plasmid <- list.files(file.path(root,"upstream/duet-1.5.0_evoC_Bap1_run_6bp/controls/zarr_store"),
                      pattern="[.]zarrz$",full.names=TRUE)
example <- file.path(root,"downstream/modality/example/E14-example/E14_chromosome_19.zarrz")
request <- jsonlite::read_json(file.path(evoc_request,"spec.json"))
sites <- file.path(evoc_request,"sites.tsv.gz")
genome <- c(adult=Sys.getenv("BAP1_EVOC_ADULT",request$datasets[[1]]$file),
            P12=Sys.getenv("BAP1_EVOC_P12",request$datasets[[2]]$file))
output <- file.path(evoc_root,"extracted.zip")
dir.create(evoc_tables,recursive=TRUE,showWarnings=FALSE)
stopifnot(length(plasmid)==1,digest::digest(file=sites,algo="sha256")==request$panel)
targets <- read.delim(sites)
targets$pos0 <- targets$base-1L
stopifnot(identical(unique(targets$chrom),autosomes),nrow(targets)==request$targets)

# 1. Supply all pUC19 sites or every 29th forward C in the genomic
# example. Its filename says chromosome 19, but the array stores 1.
# The vendor example tests coordinates only. It supplies no Bap1 data.
test_panel <- function(path,chromosome,every) {
  store <- zarr$ZipStore(path,mode="r")
  on.exit(store$close())
  a <- zarr$open_group(store=store,mode="r")[["arrays"]]
  chr <- store_rows(a,"contig")
  strand <- store_rows(a,"strand")
  position <- store_rows(a,"ref_position")
  i <- which(chr==chromosome & strand=="+")
  j <- i[seq.int(1L,length(i),by=every)]
  stopifnot(all(position[j+1L]==position[j]+1L),all(strand[j+1L]=="-"))
  data.frame(chrom=chr[j],pos0=position[j],source_row=j)
}
p <- test_panel(plasmid,"pUC19",1L)
e <- test_panel(example,"1",29L)
print(head(p))
print(head(e))
stopifnot(nrow(p)==173L,nrow(e)>20000L)

# 2. Deliberately reverse sample order. Read in blocks of odd length
# so the two targets sometimes fall into separate blocks. Check every
# selected column also by direct indexing in the small example stores.
read_example <- function(path,panel,block,label) {
  header <- list_source(path)
  stopifnot(header$basis==0)
  samples <- rev(header$samples)
  x <- scan_strands(path,panel,samples,header,block)
  store <- zarr$ZipStore(path,mode="r")
  on.exit(store$close())
  a <- zarr$open_group(store=store,mode="r")[["arrays"]]
  for (field in evoc_fields) {
    raw <- store_rows(a,field)
    j <- match(samples,header$samples)
    stopifnot(all(x[,"plus", ,field]==raw[panel$source_row,j]),
              all(x[,"minus", ,field]==raw[panel$source_row+1L,j]))
  }
  saveRDS(list(panel=panel,header=header,counts=x),file.path(evoc_tables,paste0(label,".rds")))
  data.frame(label,rows=header$n,target=nrow(panel),samples=length(samples),fields=length(x),
             reference=header$reference,basis=header$basis,block,
             sha256=digest::digest(file=path,algo="sha256"))
}
support <- rbind(read_example(plasmid,p,997L,"plasmid"),read_example(example,e,99999L,"example"))
print(support)
write_precise(support,file.path(evoc_tables,"store_support.tsv"))

# 3. Compare the plasmid to an independent reading of each BAM. A
# classified depth is the modified count plus the unmodified count.
prior <- data.table::fread("50_assay_controls/tables/puc19_cg.tsv.gz",data.table=FALSE)
prior <- prior[prior$release=="current", ]
observed <- readRDS(file.path(evoc_tables,"plasmid.rds"))$counts
stopifnot(nrow(prior)==346L*8L,!anyDuplicated(prior[c("sample_id","puc19_pos0")]))
for (id in dimnames(observed)[[3]]) {
  bam <- prior[prior$sample_id==id, ]
  for (j in 1:2) {
    i <- match(p$pos0+j-1L,bam$puc19_pos0)
    z <- observed[,j,id, ]
    stopifnot(!anyNA(i),all(z[,1]==bam$mc[i]),all(z[,2]==bam$hmc[i]),
       all(z[,3]==bam$modc[i]),all(z[,3]+z[,4]==bam$denominator[i]))
  }
}
cat(nrow(prior),"pUC19 strand measurements agree with independent counts\n")

# 4. Record which genome stores are available. To reconstruct one age
# set BAP1_EVOC_ADULT or BAP1_EVOC_P12 to the appropriate local store.
# A one-age product is incomplete and cannot supply the paired analysis.
availability <- data.frame(stage=names(genome),path=unname(genome),available=file.exists(genome))
print(availability[c("stage","available")])
write_precise(availability,file.path(evoc_tables,"store_inputs.tsv"))
if (any(availability$available)) {
  paths <- genome[availability$available]
  for (path in paths) print(list_source(path))
  write_strands(paths,request,targets,output)
  cat("New extraction saved to",output,"\n")
} else cat("No genomic store found. Section 58c uses the original returned archive.\n")
