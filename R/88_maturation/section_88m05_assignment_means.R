# 88_maturation/section_88m05_assignment_means.R
# Which windows survive the same-site rule in all three bands?
# Unit: one weighted window group per assignment, coverage rule and chromosome.
# Inputs: 88m01 weights and held pools, 88m04 common CG and CAC means.
# Outputs: tables/{cg,cac}_{levels,support}.tsv and sums.tsv.gz at full and historical precision.
# Working directory: research/R
# Rscript 88_maturation/section_88m05_assignment_means.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/reference_ranges.R")
panel <- load_mature("panel")
weights <- load_mature("weights")
ids <- read_mature("figure_ids")
parts <- weights %>% distinct(comparison,assignment,group)
data.table::setDTthreads(1L)

# 1. Inspect one assignment. A position shared in two bands is
# still insufficient for the primary comparison. Removing a window
# changes the denominator of its own group only.
cg <- load_mature("cg")
one <- filter(cg,coverage=="c1_depth5")
eligible <- filter(one,core_n>0,mid_n>0,outer_n>0)
chosen <- filter(weights,comparison=="raw_U",assignment=="w11F",group=="KR")
excluded <- anti_join(chosen,eligible,by="row")
observed <- inner_join(chosen,eligible,by="row",relationship="one-to-one")
print(excluded)
print(head(observed[c("row","w","core_n","core_T9","core_T13")]))
cat("First adult KR core change",weighted.mean(observed$core_T13-observed$core_T9,observed$w),"points\n")

# 2. Preserve the same pool choices across all external reference
# sets. Weight sites equally inside each stored window and then use
# the inherited window weights. Summed site counts can include a
# cytosine more than once when regions overlap.
all_means <- function(code,profiles) {
  levels <- support <- sums <- list()
  for (tag in unique(profiles$coverage)) {
    valid <- profiles[profiles$coverage==tag & profiles$core_n>0 &
                        profiles$mid_n>0 & profiles$outer_n>0,]
    if (code=="cac" && tag=="c12") {
      stopifnot(nrow(valid)==1L,!any(weights$row[weights$comparison=="raw_U"] %in% valid$row))
      print(valid[c("row","coverage","core_n","mid_n","outer_n")])
      write_precise(valid,file.path(mature_tables,"single_cac_window.tsv"))
      next
    }
    extra <- class_names(tag)
    if (code=="cg" && tag!="lab") extra <- c(extra,"P7","P21")
    if (endsWith(tag,"_halves")) extra <- c(extra,"g0","g1")
    for (i in seq_len(nrow(parts))) {
      group <- parts[i,]
      sub <- weights[weights$comparison==group$comparison & weights$assignment==group$assignment &
                     weights$group==group$group,]
      pos <- match(sub$row,valid$row)
      included <- !is.na(pos)
      if (!any(included)) {print(group);stop("No eligible windows for ",tag)}
      a <- valid[pos[included],]
      ch <- panel$chr_n[match(a$row,panel$row)]
      w <- sub$w[included]
      key <- data.frame(code,support=tag,panel=group$comparison,assignment=group$assignment,arm=group$group)
      support[[length(support)+1L]] <- data.frame(key,n=nrow(a),possible=nrow(sub),mass=sum(w),
            ess=sum(w)^2/sum(w^2),max_weight=max(w)/sum(w),chroms=length(unique(ch)),
            core_n=sum(a$core_n),mid_n=sum(a$mid_n),outer_n=sum(a$outer_n))

      # 3. A separate row for every autosome allows the bootstrap
      # to move both groups, every band and every profile together.
      columns <- profile_labels(ids,group$assignment,code)
      for (zone in names(bands)) {
        data <- as.matrix(a[paste0(zone,"_",c(columns,extra))])
        colnames(data) <- c(names(columns),extra)
        average <- colSums(data*w)/sum(w)
        by_chrom <- chromosome_sums(data,w,ch)
        stopifnot(max(abs(colSums(by_chrom[,-1,drop=FALSE])/sum(by_chrom[,1])-average))<1e-10)
        levels[[length(levels)+1L]] <- data.frame(key,band=zone,as.list(average))
        sums[[length(sums)+1L]] <- data.frame(key[rep(1,19),],band=zone,chrom=1:19,
                                                by_chrom,row.names=NULL)
      }
    }
    cat(code,tag,nrow(valid),"windows with all bands observed\n")
  }
  list(levels=bind_rows(levels),support=bind_rows(support),sums=bind_rows(sums))
}
for (code in c("cg","cac")) {
  result <- all_means(code,if (code=="cg") cg else load_mature("cac"))
  print(result$support %>% filter(panel=="raw_U") %>% group_by(support,arm) %>%
               summarize(fewest=min(n),least_mass=min(mass),.groups="drop"))
  write_precise(result$levels,file.path(mature_tables,paste0(code,"_levels.tsv")))
  write_precise(result$support,file.path(mature_tables,paste0(code,"_support.tsv")))
  write_precise(result$sums,file.path(mature_tables,paste0(code,"_sums.tsv.gz")))
  write_precise(result$sums,file.path(mature_tables,paste0(code,"_sums_11g.tsv.gz")),digits=11L)
}
cat("Saved assignment summaries and per-chromosome numerators in",mature_tables,"\n")
