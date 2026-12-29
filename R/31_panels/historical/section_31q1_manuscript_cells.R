# 31_panels/historical/section_31q1_manuscript_cells.R
# What does each row, column and dot mean in the changing Hi-C panels?
# Unit    one original table cell at a given figure version
# Inputs  31c–e label tests, 31i and 31i3 original placements, 39m3 revised spatial tests
# Outputs 31_panels/historical/staging/ reconstructed overlap tables, labels and differences
# Working directory research/R
# Rscript 31_panels/historical/section_31q1_manuscript_cells.R
# The earliest version includes the erroneous placement population
# and non-member queries from 31e. Use 31g and 31h to compare corrected estimates.

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
tables <- "31_panels/tables"
old <- "31_panels/historical"
out <- file.path(old,"staging")
dir.create(out,showWarnings=FALSE)
stages <- c("dec19","dec20_spatial","dec20_shuffle","full_bed","later_lab")
old_phase <- fread(file.path(old,"archive_labels.tsv"),na.strings="NA")
early <- fread(file.path(old,"early_shuffle.tsv"),na.strings="NA")
tests <- fread(file.path(tables,"label_tests.tsv"),na.strings="NA")
coverage <- fread(file.path(tables,"spatial_loops.tsv"))
draws <- fread(file.path(old,"spatial_tests.tsv"))[study=="loops" & mode=="fullpeak"]
latest_space <- fread("39_contact_reviews/tables/spatial_labels.tsv")[version=="lab"]

# 31q1.1  One spatial cell can have two different effect directions ----
# The Dec 19 marker color was the log odds of overlapping *bases*.
# Its area and test used counts of query *intervals*. Preserve both.
combined <- merge(coverage,draws,by=c("query","target","study","mode"))
stopifnot(nrow(combined)==24L,all(combined$n==combined$archived_n),
          all(combined$observed==combined$archived_hits))
print(combined[query=="K27ac_up",.(query,target,n,observed,null_mean,z,padj,log2OR)])
first_spatial <- combined[,.(panel="2E",query,target,engine="spatial",n_query=n,observed,
                 log2OE=round(log2OE_perm,4),log2OR,z=round(z,3),padj)]
new_spatial <- latest_space[,.(panel="2E",query=QuerySet,target=TargetSet,engine="spatial",
                 n_query,observed,log2OE=log2OE_perm,log2OR,z,padj)]

# 31q1.2  Keep the statistical direction before assigning plot coordinates ----
# Labels in the later 2E panel refer to distinct anchors when they
# are the query and to merged intervals when they are the target.
# Hidden invariant TAD rows remain in their adjustment families.
label_scores <- function(x) {
  x[QuerySet!="TAD_invariant" & TargetSet!="TAD_invariant",
    .(panel,query=sub("^anchors_","loops_",QuerySet),target=TargetSet,engine="label-shuffle",
      n_query,observed,log2OE=round(log2FE,4),log2OR=round(log2OR,4),z=round(z,3),padj)]
}
dec19 <- rbind(label_scores(old_phase),label_scores(cbind(panel="S1F",early)),first_spatial)
later <- function(unit) label_scores(tests[geometry %in% c("fixed",unit)])
annotation <- later("annotation")
spatial <- rbind(annotation[panel!="2E" | startsWith(query,"loops_") | startsWith(query,"DEG_")],new_spatial)
versions <- list(dec19=dec19,dec20_spatial=spatial,dec20_shuffle=annotation,
                 full_bed=later("full"),later_lab=later("live"))
stopifnot(identical(stages,names(versions)))
measurements <- rbindlist(versions,idcol="version")
stopifnot(!anyDuplicated(measurements,by=c("version","panel","query","target")))
measurements[,pct_in_region:=100*observed/n_query]
measurements[,sig:=padj<.05]
print(measurements[,.(cells=.N,below_cutoff=sum(sig)),by=.(version,panel)])

# 31q1.3  Derive each axis from a named set, including transposed panels ----
# For 2E's lower block the loop set is the denominator even though it
# sits on the column axis. S1F instead puts marks across columns.
marks <- c(K27ac="H3K27ac",K27me3="H3K27me3",K119ub="H2Aub",ATAC="ATAC",DEG="RNA")
directions <- c("up","down")
label_pair <- function(mark) setNames(paste(marks[[mark]],directions),paste(mark,directions,sep="_"))
mark_order <- function(ids) do.call(c,lapply(ids,label_pair))
domains <- c(TAD_up="TAD ID up",TAD_down="TAD ID down")
compartments <- c(A_cmpt="A compartment",B_cmpt="B compartment",PC1_down="PC1 down",PC1_up="PC1 up")
loops <- c(loops_up="loops up",loops_down="loops down",loops_invariant="loops invariant")
p13 <- compartments[c(3,4,2,1)]
names(p13) <- paste0(names(p13),"_P13")
position <- function(panel_name,block_name,rows,columns,transpose=FALSE) {
  i <- rep(seq_along(rows),each=length(columns))
  j <- rep(seq_along(columns),length(rows))
  x <- names(rows)[i]
  y <- names(columns)[j]
  data.table(panel=panel_name,block=block_name,row_i=i-1L,col_j=j-1L,row=unname(rows[i]),col=unname(columns[j]),
             query=if (transpose) y else x,target=if (transpose) x else y)
}
locations <- rbind(
  position("1C","marks",mark_order(names(marks)),c(domains,compartments)),
  position("1C","TADs",domains,compartments),
  position("2E","marks",mark_order(c("DEG","ATAC","K27ac","K27me3","K119ub")),loops),
  position("2E","compartments",compartments[c(1,2,4,3)],loops,TRUE),
  position("S1F","early",p13,mark_order(c("K27ac","K27me3","K119ub","DEG")),TRUE))
stopifnot(!anyDuplicated(locations,by=c("panel","query","target")),nrow(locations)==142L)
cell_keys <- c("panel","query","target")
aligned <- rbindlist(lapply(stages,function(release) {
  x <- measurements[version==release]
  i <- x[locations,on=cell_keys,which=TRUE]
  if (anyNA(i)) {
    print(locations[is.na(i)])
    stop("Unmatched display assignment in ",release)
  }
  stopifnot(nrow(x)==length(i))
  cbind(locations,x[i,setdiff(names(x),cell_keys),with=FALSE])
}))
write_precise(aligned,file.path(out,"overlap_versions.tsv"))

# 31q1.4  Preserve the original exported column names ----
# The S1F query label is human-readable. Keep explicit computational
# keys in overlap_versions.tsv for matching across assays and widths.
for (release in stages) {
  d <- aligned[version==release]
  path <- file.path(out,release)
  dir.create(path,showWarnings=FALSE)
  f1 <- d[panel=="1C",.(block,row_i,col_j,row,col,query,target,n_query,observed,pct_in_region,
                       log2OR,log2FE=log2OE,z,padj,sig)]
  f2 <- d[panel=="2E",.(block,row_i,col_j,row,col,query,target,engine,n_query,observed,
                       pct_in_region,log2OE,log2OR,z,padj,sig)]
  if (release=="dec19") f2[,log2OE:=NULL]
  s1 <- d[panel=="S1F",.(row_i,col_j,region=row,query=col,n_query,observed,pct_in_region,log2OR,padj,sig)]
  write_precise(f1,file.path(path,"F1C_overlap_enrichment.tsv"))
  write_precise(f2,file.path(path,"F2E_overlap_enrichment.tsv"))
  write_precise(s1,file.path(path,"S1_overlap_cmpt_P13.tsv"))
}
version_changes <- aligned[,.(version,engine,n_query,observed,log2OR,padj,
  difference_hits=observed-observed[1],difference_n=n_query-n_query[1],
  changed_sign=sign(log2OR)!=sign(log2OR[1]),changed_call=sig!=sig[1]),by=cell_keys]
write_precise(version_changes,file.path(out,"relative_to_dec19.tsv"))
cat("Saved five sets of 142 display rows in",out,"\n")
