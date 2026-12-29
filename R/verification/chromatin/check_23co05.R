# verification/chromatin/check_23co05.R
# Run from research/R with Rscript verification/chromatin/check_23co05.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"

# Require exact coverage on the same genomic span. Adjacent pieces split
# by the revised overlay must have exactly the original area when pooled
# back over a common span. Binary single-precision scores times integer
# widths are carried as doubles and do not require a rounding tolerance
# on these short spans.
a <- "28_prc2/tables"
b <- file.path(corrections,"28_prc2")
old <- readRDS("22_ubiquitin/tables/segments.rds")
new <- readRDS("92_provenance/tables/overlay/segments.rds")
# Using 10 million bin slots per chromosome prevents collisions.
code <- function(x) {
  stopifnot(all(x$b1<10000000L))
  position <- (match(x$chrom,paste0("chr",1:19))*10000000L)+x$b1
  stopifnot(!is.unsorted(position,strictly=TRUE))
  position
}
i <- code(old)
j <- code(new)
end_a <- which(i %in% j)
end_b <- which(j %in% i)
stopifnot(identical(i[end_a],j[end_b]),tail(end_a,1)==length(i),tail(end_b,1)==length(j))
n_a <- diff(c(0L,end_a))
n_b <- diff(c(0L,end_b))
common <- which(n_a==1L & n_b==1L)
split <- which(n_a>1L | n_b>1L)
start_a <- end_a-n_a+1L
start_b <- end_b-n_b+1L
stopifnot(all(old$b0[start_a]==new$b0[start_b]),all(old$chrom[start_a]==new$chrom[start_b]))
cat(length(common),"shared spans and",length(split),"intervals with changed partitions.\n")
# Check all summed areas, including zero-coverage rows.
measure <- fread(file.path(b,"libraries.tsv"))
result <- list()
for (id in measure$library) {
  f <- file.path("area",paste0(id,".rds"))
  p <- readRDS(file.path(a,f))
  q <- readRDS(file.path(b,f))
  same <- p[end_a[common]]==q[end_b[common]]
  residual <- vapply(split,function(k)
    sum(p[start_a[k]:end_a[k]])-sum(q[start_b[k]:end_b[k]]),numeric(1))
  if (any(!same) || any(residual!=0)) {
    k <- if (any(!same)) common[which(!same)[1]] else split[which(residual!=0)[1]]
    print(old[start_a[k]:end_a[k]])
    print(new[start_b[k]:end_b[k]])
    stop("Area mismatch in ",id)
  }
  result[[id]] <- data.table(library=id,as_read=length(p),workbook=length(q),
    common=length(common),changed_partition=length(split),max_residual=max(abs(residual)))
}
checks <- rbindlist(result)
print(checks)
write_precise(checks,file.path(evidence,"23co_antibody_areas.tsv"))
keys <- list(by_chromosome=c("library","chrom"),summary="library",control_decisions="library",
             territory=c("library","group"),enrichment="library")
possible <- paste0(names(keys),".tsv")
rest <- setdiff(list.files(b,"[.]tsv$"),possible)
print(unchanged_files(a,b,rest))
fields <- rbindlist(lapply(seq_along(keys),function(i) audit_export(a,b,possible[i],keys[[i]])))
print(fields[changed!=0,.(table,field,changed,max_abs)])
write_precise(fields,file.path(evidence,"23co_antibody.tsv"))
gate <- fread(file.path(b,"gate.tsv"))
tested <- fread(file.path(difference,"antibody_gate.tsv"))
stopifnot(nrow(gate)==nrow(tested),all(gate$pass==tested$workbook[match(gate$antibody,tested$antibody)]),
          all(tested$as_read==tested$workbook),all(fields$changed_missing==0))
cat("All",sum(checks$workbook),"revised segment results and antibody decisions checked.\n")
