# 29_coding/section_29c12_gene_counts.R
# Do the same fragments give consistent counts across gene, summit and internal block measurements?
# Unit    A gene, an adjacent segment, a retained block or an original summit in one assay.
# Inputs  29c11 individual count files and 29c10 intervals.
# Outputs 29_coding/tables/ coding, gene_fragment, me1_blocks and side count matrices with depth records.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c12_gene_counts.R

library(data.table)
setDTthreads(1L)
source("29_coding/fragment_counts.R")
out <- "29_coding/tables"
regions <- readRDS(file.path(out,"count_regions.rds"))
libraries <- fread(file.path(out,"libraries.tsv"),na.strings="NA")
assigned <- fread(file.path(out,"promoter_eligibility.tsv.gz"))[promoter_ok & interior_ok]
blocks <- fread(file.path(out,"me1_blocks_positions.tsv.gz"))
requested <- strsplit(Sys.getenv("BAP1_POLYCOMB_MARKS","early,adult,me1,ac,normal,k4,ring"),",",fixed=TRUE)[[1L]]
stopifnot(all(requested %in% libraries$assay))
fields <- c("key","label","condition","rep","role","path","sha256","expected","age","sex","collection")

# 29c12.1  Each library is its own column in every panel ----
# Keep the measurements in the explicit roster order and add
# interval widths *after* counting. Sum distinct pieces belonging
# to one gene before applying any depth scaling.
matrix_for <- function(measured,area,policy) {
  vapply(measured,function(x)x$values[[area]][,policy],integer(nrow(regions[[area]])))
}
sum_parts <- function(d,counts,by) {
  rows <- cbind(d[,by,with=FALSE],bp=d$end-d$start,as.data.table(counts))
  result <- rows[,lapply(.SD,sum),by=by]
  setorderv(result,by)
  result
}
first <- libraries[assay==requested[1L],key][1L]
example <- readRDS(file.path(out,"counts",paste0(first,".rds")))
print(cbind(regions$genes[1:4],example$values$genes[1:4,]))
print(example$checks)

# 29c12.2  Compare the 4,752 local-window checks and all eligible coding genes ----
# All four count definitions must reproduce their independent site
# measurement. A gene can contribute to several alternative units,
# never twice within the masked coding panel.
for (label in requested) {
  current_mark <- label
  meta <- libraries[assay==current_mark]
  stopifnot(nrow(meta)>0L)
  ids <- meta$key
  measured <- setNames(lapply(ids,function(id)
      readRDS(file.path(out,"counts",paste0(id,".rds")))),ids)
  stopifnot(all(vapply(measured,function(x)x$sample$key,"")==ids))
  totals <- as.data.table(t(vapply(measured,function(x)x$depths,numeric(length(modes)))))
  setnames(totals,modes)
  tests <- as.data.table(t(vapply(measured,function(x)x$checks,numeric(5))))
  setnames(tests,c("sites","genes","blocks","separate","flanks"))
  actual <- cbind(meta[,..fields],checked=tests$sites,totals)
  print(actual[,.(key,condition,rep,checked,all,map30,unique,mono)])
  folder <- if (label=="ub") file.path(out,"extension") else out
  dir.create(folder,showWarnings=FALSE)
  write_precise(actual,file.path(folder,paste0("fragment_depth_",label,".tsv")))
  if (label=="ring") next
  spans <- regions$genes
  verify <- spans$scope=="check"
  k <- match(spans$id[verify],regions$sites$landmark)
  stopifnot(!anyNA(k))
  counts <- list()
  for (policy in span_modes) {
    values <- matrix_for(measured,"genes",policy)
    at_site <- matrix_for(measured,"sites",paste0(policy,"_local"))
    stopifnot(all(values[verify,]==at_site[k,]))
    combined <- sum_parts(spans[!verify],values[!verify,],c("scope","id"))
    for (unit in c("coding","ref_clean","ref_raw")) {
      total <- colSums(combined[scope==unit,..ids])
      stopifnot(all(total>0 & total<=totals[[policy]]))
    }
    counts[[policy]] <- combined
  }
  coding <- rbindlist(counts,idcol="mode")
  depth <- cbind(meta[,..fields],checks=tests$genes,core_sites=length(k),totals[,..span_modes])
  write_precise(depth,file.path(folder,paste0("coding_",label,"_libraries.tsv")))
  write_precise(coding,file.path(folder,paste0("coding_",label,"_counts.tsv.gz")))

  # 29c12.3  Each intragenic summit must recover the site count ----
  # TSS and interior are distinct reference measurements on the
  # same 701 genes. Verify every local count before collecting effects.
  if (label!="normal") {
    locations <- list()
    for (policy in gene_modes) {
      values <- matrix_for(measured,"separate",policy)
      units <- sum_parts(regions$separate,values,c("area","ensembl"))
      x <- units[area=="local"][match(assigned$ensembl,ensembl)]
      local <- matrix_for(measured,"sites",paste0(policy,"_local"))
      select <- match(assigned$landmark,regions$sites$landmark)
      stopifnot(nrow(units)==3L*nrow(assigned),all(as.matrix(x[,..ids])==local[select,]))
      locations[[policy]] <- units
    }
    write_precise(rbindlist(locations,idcol="mode"),file.path(folder,paste0("gene_fragment_",label,"_counts.tsv.gz")))
    write_precise(actual[,c("key",gene_modes),with=FALSE],file.path(folder,paste0("gene_fragment_",label,"_depth.tsv")))
  }
  if (label=="k4") next

  # 29c12.4  A 25 kb block cannot contribute more than the whole gene ----
  # Recover the reference-gene totals separately. Keep the original
  # zero-based block numbers, including gaps at rejected positions.
  pieces <- regions$blocks
  whole <- pieces$block<0L
  block_results <- list()
  for (policy in block_modes) {
    y <- matrix_for(measured,"blocks",policy)
    sum_gene <- sum_parts(pieces[whole],y[whole,],"id")
    total <- coding[scope=="coding" & mode==policy][match(sum_gene$id,id)]
    stopifnot(all(total$id==sum_gene$id),all(as.matrix(sum_gene[,..ids])==as.matrix(total[,..ids])))
    per_block <- sum_parts(pieces[!whole],y[!whole,],c("id","block"))
    per_block <- per_block[match(blocks$block,block)]
    stopifnot(all(per_block$id==blocks$id & per_block$bp==blocks$bp))
    lower <- per_block[,lapply(.SD,sum),by=id,.SDcols=ids][match(sum_gene$id,id)]
    stopifnot(all(as.matrix(lower[,..ids])<=as.matrix(total[,..ids])))
    block_results[[policy]] <- per_block
  }
  block_depth <- cbind(data.table(assay=label,hash=meta$sha256,comparison_genes=nrow(sum_gene),
                                  test_points=tests$blocks),actual[,c("key",block_modes),with=FALSE])
  write_precise(rbindlist(block_results,idcol="mode"),file.path(folder,paste0("me1_blocks_",label,"_counts.tsv.gz")))
  write_precise(block_depth,file.path(folder,paste0("me1_blocks_",label,"_validation.tsv")))

  # 29c12.5  Left and right flanks have identical support ----
  # Keep each library separate here. No side is designated as
  # responding more strongly until the held-out H3K36 analysis.
  places <- regions$flanks
  sides <- unique(places[,.(landmark,chrom,center,held)])
  stopifnot(!anyDuplicated(sides$landmark),nrow(places)==6L*nrow(sides))
  for (policy in flank_modes) {
    side_counts <- matrix_for(measured,"flanks",policy)
    for (where in c("inner","near","outer")) for (hand in c("left","right")) {
      pick <- which(places$region==where & places$side==hand)
      stopifnot(identical(places$landmark[pick],sides$landmark))
      columns <- paste(policy,where,hand,ids,sep="_")
      sides[,(columns):=as.data.table(side_counts[pick,,drop=FALSE])]
    }
  }
  side_depth <- cbind(meta[,..fields],checks=tests$flanks,totals[,..flank_modes])
  if (label %in% c("early","adult")) {
    side_depth[,source:=sha256]
    side_depth <- side_depth[,c("key","condition","rep","checks","source",flank_modes),with=FALSE]
  }
  write_precise(sides,file.path(folder,paste0("side_",label,"_counts.tsv.gz")))
  write_precise(side_depth,file.path(folder,paste0("side_",label,"_depth.tsv")))
  cat(label,"saved coding, block and flank counts in",folder,"\n")
}
