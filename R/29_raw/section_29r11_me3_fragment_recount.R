# 29_raw/section_29r11_me3_fragment_recount.R
# Do independent midpoint and endpoint counts agree in every H3K27me3 test region?
# Unit    one accepted concordant fragment, counted in all overlapping queries and one 10 kb tile
# Inputs  29r10 interval families and sample manifests, P12 20b templates and retained adult fragments
# Outputs 29_raw/tables/precision/ MAPQ 30 and deduplicated query counts, background grids and count manifests
# From research/R in mariner_env run
# Rscript 29_raw/section_29r11_me3_fragment_recount.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- file.path(raw_root,"precision")
populations <- readRDS(file.path(out,"populations.rds"))
grid <- readRDS(file.path(out,"genomic_grid.rds"))
library_sites <- fread(file.path(study_tables,"count_sites.tsv.gz"))
sizes <- fread("04_reference/tables/sequence.tsv")
lengths <- setNames(sizes$length,sizes$chrom)
pairs <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_pairs"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
methods <- c("map30","unique")
ages <- c("early","adult")
fields <- c("landmark","chrom","start","end")
queries <- rbindlist(lapply(populations,function(x)x[,..fields]),idcol="population")
registered <- match(queries$landmark,library_sites$landmark)
stopifnot(!anyNA(registered),!anyDuplicated(registered),all(queries$chrom==library_sites$chrom[registered]))
print(queries[,.N,by=population])

# 29r11.1  Filter first, then keep the first copy of each endpoint pair ----
# The earlier general counting code kept the last copy before MAPQ
# filtering because templates were sorted by MAPQ within endpoints.
# Here all subthreshold fragments have already gone when a tie is
# resolved. Both rules must yield the same midpoint counts.
recount <- function(i,samples,stage) {
  s <- samples[i]
  path <- if (stage=="early") file.path(pairs,paste0(s$key,".parquet")) else s$path
  if (!file.exists(path)) stop("Missing paired product for ",s$key)
  sha <- fingerprint(path)
  if (stage=="adult" && sha!=s$sha256) stop("Hash differs for ",s$key)
  a <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  stopifnot(nrow(a)==s$expected,!is.unsorted(a$ch))
  boundary <- findInterval(0:19,a$ch)
  counts <- matrix(0L,nrow(queries),2L,dimnames=list(NULL,methods))
  tiles <- matrix(0L,nrow(grid),2L,dimnames=list(NULL,methods))
  depth <- c(map30=0L,unique=0L)
  for (j in 1:19) {
    chr <- autos[j]
    rows <- seq.int(boundary[j]+1L,boundary[j+1L])
    x <- a[rows]
    stopifnot(min(x$left)>=0L,all(x$span>0L),all(x$left+x$span<=lengths[[chr]]))
    high <- x[mapq>=30L]
    midpoint <- high$left+(high$span-1L)%/%2L
    first <- !duplicated(high,by=c("left","span"))
    sites <- which(queries$chrom==chr)
    bins <- which(grid$chrom==chr)
    stopifnot(all(grid$start[bins]==(seq_along(bins)-1L)*10000L))
    for (method in methods) {
      y <- if (method=="unique") midpoint[first] else midpoint
      depth[method] <- depth[method]+length(y)
      sorted <- sort(y,method="radix")
      counts[sites,method] <- findInterval(queries$end[sites],sorted,left.open=TRUE)-
                              findInterval(queries$start[sites],sorted,left.open=TRUE)

      # The autosomal denominator includes the partial terminal bin.
      # Store only full bins, and test three positions by direct membership.
      block <- tabulate(1L+y%/%10000L,nbins=length(bins)+1L)
      stopifnot(sum(block)==length(y))
      tiles[bins,method] <- block[seq_along(bins)]
      for (p in c(1L,length(bins)%/%2L+1L,length(bins))) {
        stopifnot(sum(y>=grid$start[bins[p]] & y<grid$end[bins[p]])==block[p])
      }
    }
  }

  # 29r11.2  Compare all three query sets to the independent 29c11 counts ----
  # The historical family used complete widths. Only the active
  # and reference sets use the 4,001 bp local windows.
  previous <- readRDS(file.path(study_tables,"counts",paste0(s$key,".rds")))
  stopifnot(previous$sample$key==s$key)
  for (method in methods) {
    if (depth[method]!=s[[method]]) stop("Autosomal depth mismatch for ",s$key," ",method)
    for (family in names(populations)) {
      region <- if (family=="historic") "body" else "local"
      rows <- which(queries$population==family)
      namesake <- previous$values$sites[registered[rows],paste0(method,"_",region)]
      different <- which(counts[rows,method]!=namesake)
      if (length(different)) stop(s$key," disagrees at ",queries$landmark[rows[different[1L]]])
    }
  }
  cat(stage,s$key,depth["map30"],"high-quality and",depth["unique"],"distinct templates\n")
  list(query=counts,tiles=tiles[grid$background,],receipt=data.table(sample=s$key,stage,
     source=if (stage=="early") "20b" else "retained",product_sha256=sha,
     map30=depth[1L],unique=depth[2L],queries=nrow(queries),background=sum(grid$background)))
}

# 29r11.3  Write one table per age, counting rule and test family ----
# Background counts enter only the TMM calculation. Keeping sample
# order common across families is essential for reference offsets.
for (stage in ages) {
  samples <- fread(file.path(out,paste0("raw_",stage,"_samples.tsv")))
  values <- parallel::mclapply(seq_len(nrow(samples)),recount,samples=samples,stage=stage,mc.cores=workers)
  bad <- which(!vapply(values,is.list,TRUE))
  if (length(bad)) stop(samples$key[bad[1L]]," ",values[[bad[1L]]])
  products <- list()
  for (method in methods) {
    x <- do.call(cbind,lapply(values,function(a)a$query[,method]))
    y <- do.call(cbind,lapply(values,function(a)a$tiles[,method]))
    colnames(x) <- colnames(y) <- samples$key
    tables <- lapply(names(populations),function(name)
       cbind(populations[[name]],as.data.table(x[queries$population==name,,drop=FALSE])))
    names(tables) <- names(populations)
    tables$background <- cbind(grid[background==TRUE,.(chrom,start,end)],as.data.table(y))
    for (name in names(tables)) {
      filename <- if (name=="background") paste0(stage,"_background_",method,".tsv.gz") else
                  paste0("raw_",stage,"_",name,"_",method,".tsv.gz")
      path <- file.path(out,filename)
      write_precise(tables[[name]],path)
      products[[filename]] <- data.table(file=filename,n=nrow(tables[[name]]),sha256=fingerprint(path))
    }
  }
  write_precise(rbindlist(products),file.path(out,paste0("raw_",stage,"_manifest.tsv")))
  write_precise(rbindlist(lapply(values,"[[","receipt")),file.path(out,paste0(stage,"_measured_libraries.tsv")))
}
cat("Saved high-quality and unique endpoint measurements under",out,"\n")
