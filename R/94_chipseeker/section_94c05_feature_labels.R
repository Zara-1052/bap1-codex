# 94_chipseeker/section_94c05_feature_labels.R
# Which labels change when the promoter distance moves from 1 to 3 kb?
# Unit    A returned or missing peak annotation with an unchanged test id.
# Inputs  All 94c03 regions and 94c04 results, workbook flags from 94c02.
# Outputs 94_chipseeker/tables/labeled/*.rds, reproduction.tsv,
#         reproduction_mismatches_tss1000.tsv, omitted_annotations.tsv,
#         membership.tsv and specifications.tsv.
# From research/R run
# Rscript 94_chipseeker/section_94c05_feature_labels.R

source("94_chipseeker/annotation_files.R")
source("94_chipseeker/categories.R")
sets <- read_summary("region_sets.tsv")
flags <- readRDS(file.path(table_dir,"summit_flags.rds"))
dir.create(file.path(table_dir,"labeled"),showWarnings=FALSE)

# 1. Match annotations to the original peak UID. A repeated genomic
# interval can have two test outcomes. No return from the annotator
# means no assigned feature and is kept in a separate exclusion table.
assign_group <- function(d,run) {
  rows <- run$rows
  i <- match(rows$uid,d$uid)
  stopifnot(!anyNA(i),!anyDuplicated(i),setequal(c(rows$uid,run$omitted$uid),d$uid))
  x <- data.frame(d[i,],rows[setdiff(names(rows),"uid")],row.names=NULL)
  x$fine <- fine_name(x$annotation)
  x$coarse <- unname(four_groups[x$fine])
  x$coarse[is.na(x$coarse)] <- "NA"
  x$promoter_any <- as.integer(x$fine=="Promoter")
  x$distal <- as.integer(x$fine=="Distal Intergenic")
  x
}
id <- "B_adult_H2AK119ub_lab_summit"
example <- readRDS(file.path(region_dir,paste0(id,".rds")))
calls <- assign_group(example,readRDS(annotation_path(id,1000L)))
print(table(calls$coarse,calls$cls))
print(head(calls[c("row","lab_annotation","annotation","fine","coarse","distanceToTSS")]))

# 2. The reported agreement uses all returned workbook windows,
# including any returned minor contigs. A separate chromosome rule
# restricts the biological comparisons after annotation.
check_label <- function(x) {
  old <- top_name(x$lab_annotation)
  new <- top_name(x$annotation)
  equal <- function(a,b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a==b)
  data.frame(label=x$label[1],tss=x$tss[1],n=nrow(x),top_agree=sum(equal(old,new)),
      exact_agree=sum(equal(x$lab_annotation,x$annotation)),lab_promoter=sum(old=="Promoter",na.rm=TRUE),
      new_promoter=sum(new=="Promoter",na.rm=TRUE),top_agree_frac=mean(equal(old,new)))
}
# 3. Define primary chromosomes, the autosome-only sensitivity and
# the subpopulation with unflagged laboratory windows. The latter
# omits replacements, while summit_1to1 uses midpoint replacements.
summaries <- mismatches <- omitted <- samples <- populations <- list()
for (k in seq_len(nrow(sets))) {
  meta <- sets[k,]
  d <- readRDS(file.path(region_dir,paste0(meta$id,".rds")))
  for (tss in windows) {
    input <- readRDS(annotation_path(meta$id,tss))
    x <- assign_group(d,input)
    id <- paste0(meta$id,"_",tss)
    if (nrow(input$omitted)) omitted[[id]] <- data.frame(input$omitted,tss)
    x$primary <- x$chr %in% primary
    x$autosome <- x$chr %in% autosomes
    x$unflagged <- FALSE
    if (meta$geometry=="lab_summit") {
      summaries[[id]] <- check_label(x)
      bad <- top_name(x$lab_annotation)!=top_name(x$annotation)
      if (tss==1000L) mismatches[[id]] <- x[which(bad),c("label","chr","start","end","cls",
                                                  "lab_annotation","annotation","distanceToTSS")]
      baseline <- flags[[meta$label]]
      x$unflagged <- x$primary & !baseline$replace_window[x$row+1L]
    }
    if (any(x$primary & x$coarse=="NA")) {
      print(head(x[x$primary & x$coarse=="NA",]))
      stop("Unrecognized returned annotation in primary population")
    }
    saveRDS(x,labeled_path(meta$id,tss))
    samples[[id]] <- data.frame(meta,tss,returned=nrow(x),not_returned=nrow(input$omitted),
        primary=sum(x$primary),autosome=sum(x$autosome),unflagged=sum(x$unflagged))
    rows <- data.frame(set=meta$id,gen=meta$gen,label=meta$label,geometry=meta$geometry,
          tss,chromset=c("chr1-19,X","chr1-19"),filter=c("primary","autosome"),
          n=c(sum(x$primary),sum(x$autosome)))
    if (meta$geometry=="lab_summit") {
      extra <- rows[1,]
      extra$geometry <- "lab_summit_excl_flagged"
      extra$filter <- "unflagged"
      extra$n <- sum(x$unflagged)
      rows <- rbind(rows,extra)
    }
    populations[[id]] <- rows
  }
}
comparison <- do.call(rbind,summaries)
print(comparison)
absent <- do.call(rbind,omitted)
print(table(absent$label,absent$chr))
write_precise(comparison,file.path(table_dir,"reproduction.tsv"))
write_precise(do.call(rbind,mismatches),file.path(table_dir,"reproduction_mismatches_tss1000.tsv"))
write_precise(absent,file.path(table_dir,"omitted_annotations.tsv"))
write_precise(do.call(rbind,samples),file.path(table_dir,"membership.tsv"))
write_precise(do.call(rbind,populations),file.path(table_dir,"specifications.tsv"))
cat("Saved the features, their eligible populations and",nrow(absent),"omitted annotations in",table_dir,"\n")
