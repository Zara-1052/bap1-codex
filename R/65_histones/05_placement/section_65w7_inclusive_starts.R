# 65_histones/05_placement/section_65w7_inclusive_starts.R
# Does the missing first base of an adult H2AK119ub peak affect overlap?
# Unit    One staged interval before the whole-interval exclusion mask.
# Inputs  65w raw sets, 65t full-peak reports and mask, 65c adult 401 bp reports.
# Outputs 65_histones/05_placement/coordinates/{adult_full,ub_reports}/
#         {S1G_candidate,H2AZ}.rds and common provenance and mask tables.
# From research/R in mariner_env run
# Rscript 65_histones/05_placement/section_65w7_inclusive_starts.R

source("31_panels/panel_intervals.R")
source("shared/precision.R")
histones <- "65_histones"
folder <- file.path(histones,"05_placement")
out <- file.path(folder,"coordinates")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
assignment <- file.path(histones,"04_overlap/tables")
tested <- readRDS(file.path(assignment,"reports.rds"))
mask <- readRDS(file.path(assignment,"control_marks.rds"))$mask
adult <- readRDS(file.path(histones,"01_runs/tables/reports.rds"))
age <- readRDS(file.path(folder,"tables/S1G_candidate.rds"))$staged
z <- readRDS(file.path(folder,"tables/H2AZ.rds"))$staged
key <- function(x) paste(x$chrom,x$start,x$end,sep=":")

# 1. Match exact full peaks to their original inclusive coordinates.
# Preserve 65w membership even if the staging step missed a measured
# row. Here we change the coordinate conversion alone.
u <- age$universe$GenoLate
example <- tested$GenoLate[match(key(u),key(tested$GenoLate)),]
print(head(example[c("row","chrom","start","end","width","label")]))
stopifnot(all(example$width==u$end-u$start+1L))
identities <- list()
for (group in names(age$universe)) {
  x <- subset(tested[[group]],autosome)
  d <- age$universe[[group]]
  i <- match(key(d),key(x))
  stopifnot(!anyNA(i),!anyDuplicated(i),all(d$end-d$start+1L==x$width[i]))
  for (direction in c("up","dn")) {
    qname <- paste0(group,"_",direction)
    selected <- which(x$label[i]==direction)
    stopifnot(identical(key(d[selected]),key(age$fullpeak[[qname]])))
  }
  identities[[group]] <- data.frame(group,geometry="fullpeak",d[,..bed_key],
      source_index=x$row[i],label=x$label[i],width=x$width[i],bed_start=d$start-1L)
}
for (direction in c("up","dn")) {
  a <- age$fullpeak[[paste0("GenoLate_",direction)]]
  b <- z$fullpeak[[paste0("glK119ub_",direction)]]
  stopifnot(identical(key(a),key(b)))
}
stopifnot(identical(key(u),key(z$universe$glK119ub)))

# 2. The H2A.Z matrix uses independent default 401 bp adult calls.
# Compare three adult releases before converting their starts.
# These are not the appended summits of the full-width test.
staged <- rbind(data.frame(z$summit$glK119ub_up,label="up"),
                data.frame(z$summit$glK119ub_dn,label="dn"))
releases <- c("adult_ub_original_401","adult_ub_v2_401","adult_ub_v3_401")
candidate <- function(run) {
  d <- adult[[run]]$data
  d$chrom <- d$chr
  d$label <- ifelse(d$up,"up",ifelse(d$down,"dn","other"))
  d[d$chrom %in% autosomes,]
}
compared <- do.call(rbind,lapply(releases,function(run) {
  x <- candidate(run)
  m <- match(key(staged),key(x))
  data.frame(run,staged=nrow(staged),exact=sum(!is.na(m)),
             same_call=sum(staged$label==x$label[m],na.rm=TRUE),
             called=sum(x$label!="other"))
}))
print(compared)
winner <- subset(compared,staged==same_call)$run
stopifnot(length(winner)==1L)
x <- candidate(winner)
m <- match(key(staged),key(x))
# Identify other calls in this run before excluding them. The staged
# version was already filtered by the laboratory.
omitted <- x[x$label!="other" & !key(x) %in% key(staged),]
omitted$raw_mask <- hits(omitted,mask)
omitted$start <- omitted$start-1L
omitted$bed_mask <- hits(omitted,mask)
print(with(omitted,table(label,raw_mask,bed_mask)))
write_precise(omitted,file.path(out,"omitted_401.tsv"))
stopifnot(!anyDuplicated(m),all(x$width[m]==staged$end-staged$start+1L))
identities$summit <- data.frame(group=winner,geometry="summit",staged[bed_key],
         source_index=x$row[m]+1L,label=staged$label,width=x$width[m],bed_start=staged$start-1L)
write_precise(compared,file.path(out,"summit_versions.tsv"))
write_precise(do.call(rbind,identities),file.path(out,"matched_rows.tsv.gz"))

# 3. In the first comparison change the adult full peaks only. They
# supply the space for both glK119ub geometries. In a second comparison
# convert every validated H2AK119ub report, including the 401 bp calls.
# Keep all H2A.Z family lists and the exclusion mask as originally staged.
convert <- function(study,staged,variant) {
  result <- list(staged=staged,masked=staged)
  rows <- list()
  for (mode in names(staged)) for (name in names(staged[[mode]])) {
    x <- copy(staged[[mode]][[name]])
    group <- sub("_(up|dn)$","",name)
    adult_full <- group %in% c("GenoLate","glK119ub") && mode!="summit"
    all_ub <- group %in% c("GenoLate","glK119ub","GenoEarly","Dev")
    shift <- if (variant=="adult_full") adult_full else all_ub
    before <- x$eligible
    x$start <- x$start-as.integer(shift)
    stopifnot(all(x$start>=0L),all(x$end>x$start))
    # The H2A.Z analysis merged the adult full peaks before masking.
    # Confirm that widening those intervals has not joined neighbours.
    if (group=="glK119ub" && mode=="universe")
      stopifnot(nrow(merge_bed(x))==nrow(x))
    x$eligible <- !hits(x,mask)
    result$staged[[mode]][[name]] <- x
    keep <- x[x$eligible, ..bed_key]
    if (mode=="universe") keep <- merge_bed(keep)[order(chrom,start,end)]
    result$masked[[mode]][[name]] <- keep
    rows[[length(rows)+1L]] <- data.frame(variant,study,mode,key=name,
       shifted=shift,rows=nrow(x),removed=sum(!x$eligible),
       newly_masked=sum(before & !x$eligible),newly_unmasked=sum(!before & x$eligible),
       retained=nrow(keep),bp=sum(as.numeric(keep$end-keep$start)))
  }
  dir.create(file.path(out,variant),recursive=TRUE,showWarnings=FALSE)
  saveRDS(result,file.path(out,variant,paste0(study,".rds")))
  do.call(rbind,rows)
}
masks <- do.call(rbind,lapply(c("adult_full","ub_reports"),function(variant)
    rbind(convert("S1G_candidate",age,variant),convert("H2AZ",z,variant))))
print(subset(masks,shifted))
write_precise(masks,file.path(out,"mask.tsv"))
cat("Saved coordinate assignments and both staged comparisons in",out,"\n")
