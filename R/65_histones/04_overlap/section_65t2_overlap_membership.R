# 65_histones/04_overlap/section_65t2_overlap_membership.R
# Which tested peaks have a target, and which are reciprocal partners?
# Unit    One source row per query assay, target assay and geometry.
# Inputs  65t intervals and control marks, 31b mask and 65w staged inputs.
# Outputs 65_histones/04_overlap/tables/{links,bootstrap}.rds, labels.tsv,
#         original_membership.tsv.gz, membership.tsv.gz, pair_support.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/section_65t2_overlap_membership.R

source("31_panels/spatial.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
out <- "65_histones/04_overlap/tables"
reports <- readRDS(file.path(out,"reports.rds"))
geometry <- readRDS(file.path(out,"geometry.rds"))
marks <- readRDS(file.path(out,"control_marks.rds"))
runs <- "/data2/rs_256/workdir/overlap/runs"
# The three historical age sets and the eight adult sets were staged
# differently. The current comparisons use every tested row from 65t.
development <- readRDS("65_histones/05_placement/tables/S1G_candidate.rds")
adult <- spatial_inputs("crosswise","fullpeak",runs,marks$mask)
panels <- list(adult=c("GenoLate","K27ac","K27me3","ATAC"),
               development=c("Dev","GenoEarly","GenoLate"))
modes <- list(adult=c("cap","full","summit"),development=c("full","summit"))

# 1. Recover historical membership. A full-peak upload could omit a
# measured row simply because no appended summit was available.
key <- function(d) paste(d$chrom,d$start,d$end,sep="_")
membership <- function(series,name) {
  age <- series=="development"
  frame <- geometry[[if (age) "legacy_full" else "legacy_cap"]][[name]]
  parent <- subset(reports[[name]],autosome)
  if (age) {
    staged <- development$staged$universe[[name]]
    missing <- !key(parent) %in% key(staged)
    stopifnot(all(key(staged) %in% key(parent)))
    if (name=="Dev") stopifnot(!any(missing)) else
      stopifnot(identical(missing,is.na(parent$Summit_Chr)))
  }
  do.call(rbind,lapply(c("up","dn"),function(direction) {
    if (age) {
      bed <- development$masked$fullpeak[[paste0(name,"_",direction)]]
    } else {
      alias <- if (name=="GenoLate") "K119ub" else name
      bed <- adult$queries[[paste0(alias,if (direction=="up") "_up" else "_down")]]
    }
    tested <- frame[frame$label==direction,]
    absent <- bed[!key(bed) %in% key(tested),]
    if (nrow(absent)>0L) {print(head(absent)); stop("Missing staged call in ",name)}
    stopifnot(!anyDuplicated(key(bed)))
    data.frame(series,assay=name,direction,tested[bed_key],row=tested$row,
      staged=key(tested) %in% key(bed),
      summit_missing=is.na(parent$Summit_Chr[match(tested$row,parent$row)]))
  }))
}
staging <- do.call(rbind,lapply(names(panels),function(series)
    do.call(rbind,lapply(panels[[series]],function(name) membership(series,name)))))
labels <- aggregate(cbind(staged_n=as.integer(staged),matched=as.integer(staged),
              from_tested=rep(1L,nrow(staging)),n_extra=as.integer(!staged))~series+assay+direction,staging,sum)
print(labels)
print(subset(staging,!staged))
write_precise(staging,file.path(out,"original_membership.tsv.gz"))
write_precise(labels,file.path(out,"labels.tsv"))

# 2. A broad query can meet several peaks, possibly of both signs.
# Reciprocal partners maximize shared bases regardless of outcome.
# Break ties by the other start, end and finally source order.
links <- function(x,y) {
  overlaps <- findOverlaps(as_ranges(x),as_ranges(y))
  i <- queryHits(overlaps)
  j <- subjectHits(overlaps)
  bp <- pmin(x$end[i],y$end[j])-pmax(x$start[i],y$start[j])
  stopifnot(all(bp>0L))
  ranked <- order(i,-bp,y$start[j],y$end[j],j,method="radix")
  first <- ranked[!duplicated(i[ranked])]
  ranked <- order(j,-bp,x$start[i],x$end[i],i,method="radix")
  second <- ranked[!duplicated(j[ranked])]
  pairs <- intersect(first,second)
  stopifnot(!anyDuplicated(i[pairs]),!anyDuplicated(j[pairs]))
  data.frame(i,j,bp,query_best=seq_along(i) %in% first,
             target_best=seq_along(i) %in% second,paired=seq_along(i) %in% pairs)
}
dev <- geometry$full$Dev
geno <- geometry$full$GenoLate
first_pairs <- links(dev,geno)
print(head(first_pairs))
print(table(first_pairs$query_best,first_pairs$target_best))

# 3. Retain every query, including those with zero partners. Preserve
# its label and the three counts of target categories. Only a reciprocal
# pair is assigned a single partner and signed effect.
score <- function(x,y,i,j,best,series,mode,name,target) {
  partner <- rep(NA_integer_,nrow(x))
  partner[i[best]] <- j[best]
  count <- function(direction) tabulate(i[y$label[j]==direction],nbins=nrow(x))
  d <- x[c("chrom","start","end","row","label","Fold","FDR")]
  d$series <- series
  d$geometry <- mode
  d$query <- name
  d$target <- target
  d$up <- count("up")
  d$dn <- count("dn")
  d$other <- count("other")
  d$measured <- d$up+d$dn+d$other>0
  d$paired <- !is.na(partner)
  for (field in c("row","label","Fold","FDR")) d[[paste0("partner_",field)]] <- y[[field]][partner]
  stopifnot(all(!d$paired | d$measured))
  d
}
first <- score(dev,geno,first_pairs$i,first_pairs$j,first_pairs$paired,
               "development","full","Dev","GenoLate")
print(with(first,table(label,measured,paired)))
print(head(subset(first,label=="dn" & !measured)))

# 4. Compare all directions and geometries. Never join across assays
# by row number alone. Save the complete tie-breaking evidence, too.
results <- ties <- support <- list()
for (series in names(panels)) {
  combinations <- combn(panels[[series]],2L,simplify=FALSE)
  for (mode in modes[[series]]) for (pair in combinations) {
    name <- pair[1]
    target <- pair[2]
    x <- geometry[[mode]][[name]]
    y <- geometry[[mode]][[target]]
    z <- links(x,y)
    k <- paste(series,mode,name,target,sep="_")
    ties[[k]] <- data.frame(z,query_row=x$row[z$i],target_row=y$row[z$j])
    support[[k]] <- data.frame(series,geometry=mode,query=name,target,overlaps=nrow(z),
       reciprocal=sum(z$paired),eligible_query=length(unique(z$i)),eligible_target=length(unique(z$j)))
    results[[k]] <- score(x,y,z$i,z$j,z$paired,series,mode,name,target)
    reverse <- paste(series,mode,target,name,sep="_")
    results[[reverse]] <- score(y,x,z$j,z$i,z$paired,series,mode,target,name)
  }
}
primary <- vapply(results,function(d) d$geometry[1]==modes[[d$series[1]]][1],logical(1))
raw <- do.call(rbind,unname(results[primary]))
stopifnot(!anyDuplicated(raw[c("series","query","target","row")]))
write_precise(raw,file.path(out,"membership.tsv.gz"))
write_precise(do.call(rbind,support),file.path(out,"pair_support.tsv"))
saveRDS(list(tables=results,edges=ties,primary=primary),file.path(out,"links.rds"))

# 5. Draw whole chromosomes with replacement. Every direction, sign,
# geometry and direct difference uses the same 10,000 rows.
bootstrap <- draw_chromosomes(seed=4248L,draws=10000L)
saveRDS(bootstrap,file.path(out,"bootstrap.rds"))
print(head(bootstrap,3L))
cat("Saved",nrow(raw),"primary observations and",length(results),"ordered comparisons in",out,"\n")
