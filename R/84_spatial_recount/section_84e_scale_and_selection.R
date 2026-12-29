# 84_spatial_recount/section_84e_scale_and_selection.R
# Are the same peaks called U or A after changing library scales?
# Unit: one peak within a date selection, measurement scale and rule.
# Inputs: 22g counts, 24v track totals, 80m selections, 81e signals,
#         82a date rotations and 84d eligible peaks.
# Outputs: 84_spatial_recount/tables/{signal,classified,screen_scores}.rds,
#          scale_screens.tsv and scale_libraries.tsv
# Working directory: research/R
# Rscript 84_spatial_recount/section_84e_scale_and_selection.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/scale_choices.R")
source("shared/decimal_input.R")
data.table::setDTthreads(1L)
temporal <- "22_ubiquitin/tables/temporal"
counts <- data.table::fread(file.path(temporal,"peak_counts.tsv.gz"),data.table=FALSE)
samples <- read.delim(file.path(temporal,"libraries.tsv"))
tracks <- read.delim("24_offsets/tables/p99_own.tsv")
marks <- band_libraries() %>% filter(main)
rotations <- read_rotations()
splits <- read.delim(file.path(discord_tables,"splits.tsv"))
peaks <- read_support()
minimum <- 60L

# 1. Trace the two full-peak assays back to the 38 libraries in 22g.
# The depth rule sums over adult controls and mutants separately for
# each mark, before using the direction of any response.
ids <- paste0(peaks$chrom,":",peaks$start,"-",peaks$end)
j <- match(samples$name,marks$name)
stopifnot(identical(ids,counts$id),identical(samples$name,names(counts)[-1]),!anyNA(j),
          all(samples$readable_total==marks$lib[j]),all(samples$genotype==marks$gt[j]),
          all(samples$date==marks$collection[j]),all(samples$age==marks$stage[j]),
          all(samples$mark==marks$mark[j]))
adult <- filter(samples,age=="adult")
ub <- rowSums(counts[adult$name[adult$mark=="ub"]])
ac <- rowSums(counts[adult$name[adult$mark=="ac"]])
eligible <- ub>=minimum & ac>=minimum
print(table(depth=eligible,covered=peaks$main))
print(data.frame(id=ids,ub,ac)[!eligible & peaks$main, ])

# 2. Multiply by the measured total of each plotted track as a
# sensitivity to unequal library factors. The midpoint observations
# and their offsets stay fixed. This does not regenerate the BigWigs.
lookup <- tracks %>% filter(set_id %in% c("adult_ac","adult_ub"),layer=="plotted") %>%
          select(track,condition,batch,T_read)
adult$track <- paste("adult",adult$mark,adult$genotype,"all",sub(".*(.)$","\\1",adult$name),sep="_")
linked <- left_join(adult,lookup,by="track",relationship="one-to-one")
bad <- filter(linked,is.na(T_read) | condition!=genotype | batch!=date)
if (nrow(bad)) { print(bad); stop("Track date or genotype differs") }
# The review consumed a shortest-decimal TSV. Recreate that file
# boundary from 24v's unrounded totals before applying each multiplier.
linked$T_read <- reparse_decimal(linked["T_read"])$T_read
multiplier <- setNames(linked$T_read,linked$name)
print(head(linked))
write_precise(linked,file.path(audit_tables,"scale_libraries.tsv"))

# 3. On the full peaks, compare log of the mean with mean of logs.
# A constant on the log scale can shift an absolute threshold, but
# the relative rank within that comparison should be unchanged.
by_zone <- lapply(c(central_bands,"full"),function(z) {
  d <- panel_marks(z)
  data <- d[match(peaks$row,d$row), ]
  stopifnot(identical(data$row,peaks$row))
  if (z=="full") stopifnot(all(as.matrix(data[samples$name])==as.matrix(counts[samples$name])))
  signal_by_date(data,marks,multiplier,z)
})
signals <- as.data.frame(do.call(c,lapply(by_zone,"[[","signal")),check.names=FALSE)
screen <- by_zone[[4]]$screen
saveRDS(signals,file.path(audit_tables,"signal.rds"))
print(head(signals[,grep("^full_ac_.*_ctrl$",names(signals))]))

# 4. Check all 24 rotations. In particular the one date shared by
# the marks cannot enter screening for one and testing for the other.
date_sets <- list()
stopifnot(nrow(rotations)==24L,nrow(splits)==36L)
for (i in seq_len(nrow(rotations))) {
  r <- rotations[i, ]
  a <- splits[splits$split==r$split, ]
  nomination <- list(ub=strsplit(a$ub_sel,"|",fixed=TRUE)[[1]],ac=a$ac_sel)
  roles <- list(unique(unlist(nomination)),unique(c(r$cal_ub,r$cal_ac)),unique(c(r$test_ub,r$test_ac)))
  if (anyDuplicated(unlist(roles))) stop("Date reused at rotation ",i-1L)
  for (mark in c("ub","ac")) {
    used <- c(nomination[[mark]],r[[paste0("cal_",mark)]],r[[paste0("test_",mark)]])
    stopifnot(setequal(used,adult$date[adult$mark==mark]))
  }
  date_sets[[as.character(r$split)]] <- nomination
}

# 5. Examine the first split at the original depth. Then compare all
# labels, including unclassified peaks, across the four alternatives.
first <- nominate(screen,"depth",date_sets[[1]],eligible)
first$group <- assign_responses(first,"group")
first$rank <- assign_responses(first,"rank")
print(head(first))
print(table(first$group,first$rank))
scores <- classes <- summary_rows <- list()
for (split in names(date_sets)) {
  for (method in screen_methods) {
    d <- nominate(screen,method,date_sets[[split]],eligible)
    scores[[paste(split,method)]] <- data.frame(split=as.integer(split),method,d)
    for (rule in c("group","rank")) {
      name <- paste(split,rule,method)
      group <- assign_responses(d,rule)
      keep <- peaks$main[d$row+1L]
      x <- data.frame(split=as.integer(split),method,rule,row=d$row[keep],group=group[keep])
      classes[[name]] <- x
      depth <- classes[[paste(split,rule,"depth")]]
      stopifnot(identical(x$row,depth$row))
      if (method=="plot_geo" && rule=="rank")
        stopifnot(identical(x$group,classes[[paste(split,rule,"geo")]]$group))
      n <- table(factor(x$group,levels=c("other","both","U","neither","A")))
      summary_rows[[name]] <- data.frame(split=as.integer(split),rule,method,total=nrow(x),
             classified=sum(x$group!="other"),changed_vs_depth=sum(x$group!=depth$group),as.list(n))
    }
  }
}
summary <- bind_rows(summary_rows)
classified <- bind_rows(classes)
print(summary %>% group_by(rule,method) %>% summarise(across(c(total,classified,changed_vs_depth),mean),
                                                        .groups="drop"))
saveRDS(bind_rows(scores),file.path(audit_tables,"screen_scores.rds"))
saveRDS(classified,file.path(audit_tables,"classified.rds"))
write_precise(summary,file.path(audit_tables,"scale_screens.tsv"))
cat(nrow(classified),"labels across",length(date_sets),"date selections in",audit_tables,"\n")
