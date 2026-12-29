# 58_evoc/section_58c_strand_release.R
# Does the received evoC strand release recover every previously measured count?
# Unit: a genomic cytosine in one pool, recorded separately on each side of a CpG.
# Inputs: 58a merged counts and sample list, 56a panel order, original delivered ZIP.
# Outputs: 58_evoc/tables/{strands.rds,libraries.tsv,depth.tsv,release_manifest.json}
# Working directory: research/R
# Rscript 58_evoc/section_58c_strand_release.R

source("58_evoc/strand_values.R")
dir.create(evoc_tables,recursive=TRUE,showWarnings=FALSE)
archive <- Sys.getenv("BAP1_EVOC_ARCHIVE","../investigations/evoc_strands/input/evoc_strands.zip")
spec <- jsonlite::read_json(file.path(evoc_request,"spec.json"))
sites <- read.delim(file.path(evoc_request,"sites.tsv.gz"))
prior <- readRDS(file.path(evoc_request,"merged.rds"))
panel <- evoc_panel()
pools <- evoc_pools()
n <- nrow(panel)
sha <- function(x) digest::digest(x,algo="sha256",serialize=FALSE)
header <- unzip(archive,list=TRUE)
hash <- digest::digest(file=archive,algo="sha256")
cat("Release",archive,file.size(archive),"bytes",hash,"\n")

# 1. The binary records have no location or sample labels within them.
# Establish that the returned data were ordered by this request and
# that neither a duplicated file nor a changed site could go unnoticed.
stopifnot(!anyDuplicated(header$Name),setequal(header$Name,c("manifest.json",paste0(pools$sample_id,".bin"))),
          digest::digest(file=file.path(evoc_request,"sites.tsv.gz"),algo="sha256")==spec$panel,
          identical(sites$chrom,panel$chrom),all(sites$base-1L==panel$pos0),
          identical(dimnames(prior)[[2]],pools$sample_id))
json <- archive_member(archive,"manifest.json",header$Length[header$Name=="manifest.json"])
meta <- jsonlite::fromJSON(rawToChar(json),simplifyVector=FALSE,bigint_as_char=TRUE)
stopifnot(meta$targets==n,n==spec$targets,identical(meta$fields,spec$fields),meta$panel==spec$panel,
          identical(unlist(meta$fields),evoc_fields),length(meta$datasets)==2L,
          meta$layout=="site, strand (+ then -), field, C order")
writeBin(json,file.path(evoc_tables,"release_manifest.json"))

# 2. Recover the two strands of the first pool. The third count includes
# untyped modification and the fifth includes unclassified molecules.
# Before testing any strand preference, verify both sums and coverage.
first <- pools$sample_id[1]
expected <- setNames(unlist(lapply(spec$datasets,"[[","expected")),
                     unlist(lapply(spec$datasets,"[[","samples")))
stopifnot(setequal(names(expected),pools$sample_id),!anyDuplicated(names(expected)))
example <- evoc_counts(archive,first,n,expected[[first]])
print(panel[1,c("chrom","pos0","tail","background")])
print(rbind(plus=example[1,1, ],minus=example[1,2, ],combined=prior[1,first, ]))

# 3. Compare each site and all five fields. Sample order in the original
# source differs from the order of the binary outputs and from the order
# of stages in the common DNA table. Look up each sample by its full ID.
strands <- array(0L,c(n,2L,5L,nrow(pools)),
                 dimnames=list(NULL,c("plus","minus"),evoc_fields,pools$sample_id))
summary <- list()
for (i in seq_along(meta$datasets)) {
  source <- meta$datasets[[i]]
  request <- spec$datasets[[i]]
  h <- source$header
  ids <- unlist(h$samples)
  samples <- unlist(request$samples)
  stopifnot(source$stage==request$stage,source$source==request$file,h$reference=="GRCm38",
            h$context=="CG",h$basis==0,!anyDuplicated(ids),setequal(ids,samples),
            identical(vapply(source$records,"[[","","sample"),samples))
  for (record in source$records) {
    id <- record$sample
    offset <- match(id,pools$sample_id)-1L
    stopifnot(pools$stage[offset+1L]==source$stage,record$dtype=="<u2",record$match,
              expected[[id]]==record$merged_sha256)
    bytes <- archive_member(archive,paste0(id,".bin"),20L*n)
    stopifnot(sha(bytes)==record$sha256)
    z <- evoc_counts(archive,id,n,expected[[id]])
    for (row in c(1L,20L,66120L,n)) {
      direct <- readBin(bytes[20L*(row-1L)+1:20],"integer",n=10L,size=2L,signed=FALSE,endian="little")
      stopifnot(all(direct==as.vector(t(z[row, , ]))))
    }
    combined <- z[,1, ]+z[,2, ]
    bad <- which(combined!=prior[,id, ],arr.ind=TRUE)
    if (nrow(bad)) {
      k <- bad[1,1]
      print(panel[k,1:4])
      stop("Count mismatch for ",id," in ",evoc_fields[bad[1,2]])
    }
    depth <- z[, ,3]+z[, ,4]
    both <- pmin(depth[,1],depth[,2])
    stopifnot(max(z)==record$max_count,sum(both>0)==record$paired)
    summary[[id]] <- data.frame(as.data.frame(record,stringsAsFactors=FALSE),stage=source$stage,offset,
            source=source$source,bytes=source$source_bytes,n_rows=h$n,source_column=match(id,ids)-1L,
            reconciled=n,plus=sum(depth[,1]>0),minus=sum(depth[,2]>0),paired3=sum(both>=3),
            paired5=sum(both>=5),plus_depth=sum(depth[,1]),minus_depth=sum(depth[,2]),
            as.list(setNames(colSums(combined),evoc_fields)))
    strands[, , ,id] <- z
    cat(id,n,"summed rows matched,",sum(both>0),"with both strands\n")
  }
}
libraries <- do.call(rbind,summary[pools$sample_id])
write_precise(libraries,file.path(evoc_tables,"libraries.tsv"))
saveRDS(strands,file.path(evoc_tables,"strands.rds"))

# 4. Within a pool require both sides above the cutoff. Across pools
# require the same site to pass in every selected sample.
measured <- strand_values(strands)
depth <- measured$depth
minimum <- pmin(depth[,1, ],depth[,2, ])
support <- do.call(rbind,lapply(c(1,2,3,5),function(cut) {
  ok <- minimum>=cut
  data.frame(cut,P12=sum(rowSums(ok[,pools$stage=="P12"])==8),
       adult=sum(rowSums(ok[,pools$stage=="adult"])==8),both=sum(rowSums(ok)==16))
}))
print(support)
write_precise(support,file.path(evoc_tables,"depth.tsv"))
cat("Saved",length(strands),"strand counts in",evoc_tables,"\n")
