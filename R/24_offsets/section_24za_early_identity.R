# 24_offsets/section_24za_early_identity.R
# How much do two uncertain H2A.Z antibody labels affect early offsets?
# Unit is one immutable library file under one possible label assignment.
# Inputs are 02d memberships, 24r immediate-input and plotted totals and
# the unmasked 24aa integrals. Outputs are tables/identity/assignments.tsv,
# fixed_scale.tsv, fixed_leave_one_out.tsv and downstream_offsets.tsv.
# Working directory is research/R
# Rscript 24_offsets/section_24za_early_identity.R

library(data.table)
setDTthreads(1L)
source("24_offsets/set_offsets.R")
source("24_consumers/consumer_factors.R")
root <- "24_offsets/tables"
out <- file.path(root,"identity")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
groups <- c("early_zac","early_zub")
assignment <- fread("02_chromatin_signals/identity/assignments.tsv",na.strings="NA")
reference <- fread(file.path(root,"sets.tsv"),colClasses="character")[set_id %in% groups]
heights <- rbindlist(lapply(file.path(root,"measurements",paste0(groups,".tsv")),read_panel))
mass <- fread("24_consumers/tables/track_totals.tsv",colClasses=list(character=c("batch","date","replicate")))
versions <- c("recorded","exchange","exclude")

# 24za.1  Keep the file, its measured signal and its date fixed ----
# The two mutant antibody profiles in 63p look reciprocal. This supports
# a sensitivity to the labels and cannot establish an actual exchange.
stopifnot(setequal(assignment$track,reference$track),!anyDuplicated(assignment$track))
assignment <- assignment[match(reference$track,track)]
stopifnot(all(reference$mark==assignment$recorded),all(reference$condition==assignment$condition))
print(assignment[recorded!=exchange])
write_precise(assignment,file.path(out,"assignments.tsv"))

# 24za.2  Reassign only the mark or omit the two uncertain tracks ----
# Plotted tracks were normalized before this test. Exchanging labels
# can therefore mix tracks made with different scale factors.
results <- omissions <- downstream <- list()
for (version in versions) {
  chosen <- assignment[[version]]
  altered <- copy(heights)
  altered[,mark:=chosen[match(track,assignment$track)]]
  altered <- altered[!is.na(mark)]
  for (assay in c("zac","zub")) {
    for (layer in c("plotted","base")) {
      x <- altered[mark==assay & which==layer]
      tag <- paste(version,assay,layer)
      ctrl <- x[condition=="ctrl",T_read]
      mut <- x[condition=="mut",T_read]
      results[[tag]] <- data.table(version=version,mark=assay,layer=layer,
        n_ctrl=length(ctrl),n_mut=length(mut),ctrl=mean(ctrl),mut=mean(mut),
        readable=log2(mean(mut)/mean(ctrl)),median=log2(median(mut)/median(ctrl)),
        nonN=depth_offset(x$T_nonN,x$condition),auto=depth_offset(x$T_auto,x$condition),
        no_manual_mask=depth_offset(x$T_read_nomask,x$condition))
      omissions[[tag]] <- rbindlist(lapply(seq_len(nrow(x)),function(i) {
        data.table(version=version,mark=assay,layer=layer,omitted=x$track[i],
                   readable=depth_offset(x$T_read[-i],x$condition[-i]))
      }))
    }
  }
  # Repeat the consumer review on all autosomal bins. Preserve the
  # archived grouping of early libraries as one pooled batch.
  tracks <- copy(mass)
  tracks[track %in% assignment$track,mark:=chosen[match(track,assignment$track)]]
  downstream[[version]] <- offsets_by_mark(tracks[!is.na(mark)])
}
table <- rbindlist(results)
initial <- table[version=="recorded",.(mark,layer,baseline=readable)]
table[initial,on=.(mark,layer),shift:=readable-i.baseline]
table[,sign_changed:=sign(readable)!=sign(readable-shift)]
adjusted <- rbindlist(downstream,idcol="version")
write_precise(table,file.path(out,"fixed_scale.tsv"))
write_precise(rbindlist(omissions),file.path(out,"fixed_leave_one_out.tsv"))
write_precise(adjusted,file.path(out,"downstream_offsets.tsv"))
print(table[,.(version,mark,layer,n_ctrl,n_mut,readable,median,auto,shift,sign_changed)])
cat("Saved fixed-scale comparisons in",out,"\n")

