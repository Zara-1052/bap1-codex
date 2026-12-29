# 80_discordance/section_80m_opposing_signals.R
# At which control peaks do adult H2AK119ub gain and H3K27ac loss coexist?
# Unit: an entire H3K27ac peak in an allocation of dates to selection and test.
# Inputs: 22g collection allocations, 80b intervals and 80d full peak counts.
# Outputs: 80_discordance/tables/{selections,full_peak_dates}.rds, splits.tsv,
# selection_thresholds.tsv,selection_support.tsv.gz and held_means.tsv
# Working directory: research/R
# Rscript 80_discordance/section_80m_opposing_signals.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/chromatin_profiles.R")
source("shared/precision.R")
meta <- read.delim(file.path(discord_tables,"marks.tsv")) %>% filter(mark %in% c("ub","ac"))
temporal <- "22_ubiquitin/tables/temporal"
allocations <- read.delim(file.path(temporal,"selection_dates.tsv"))
peaks <- filter(region_key(),panel=="element")
minimum_count <- 60L
strong <- .5
flat <- .15
actions <- c("both","U","A","upup","neither")
np <- reticulate::import("numpy",convert=FALSE)
log_fold <- function(x) array_from_file(np$log2(np$array(as.numeric(x))))
data.table::setDTthreads(1L)

# 1. Return to the original peak width. Each count includes all
# unique midpoints in that interval. Divide by the readable total
# after adding half a count. Here average CPM before taking log2.
get_full <- function(name) load_band_counts(name)$values[peaks$row+1L,"full"]
counts <- vapply(meta$name,get_full,integer(nrow(peaks)))
cpm <- sweep(counts+.5,2,meta$readable_total,"/")*1e6
ub <- rowSums(counts[,meta$stage=="adult" & meta$mark=="ub"])
ac <- rowSums(counts[,meta$stage=="adult" & meta$mark=="ac"])
keep <- ub>=minimum_count & ac>=minimum_count
support <- data.frame(ref=peaks$ref,id=peaks$id,ub,ac,keep)
print(table(ub>=minimum_count,ac>=minimum_count))
write_precise(support,file.path(discord_tables,"selection_support.tsv.gz"))

# 2. Each date supplies one genotype ratio and one control
# level. Preserve rows as peaks and columns as dates, even when
# just one date is used to define the direction of a change.
date_effects <- function(mark,age) {
  selected <- meta$stage==age & meta$mark==mark
  days <- sort(unique(meta$collection[selected]))
  values <- lapply(days,function(day) {
    group <- selected & meta$collection==day
    signal <- function(gt) {
      cols <- which(group & meta$gt==gt)
      stopifnot(length(cols)>0L)
      Reduce(`+`,lapply(cols,function(j) cpm[,j]))/length(cols)
    }
    ctrl <- signal("ctrl")
    mut <- signal("mut")
    data.frame(delta=log_fold(mut/ctrl),level=log_fold(ctrl))
  })
  assemble <- function(key) {
    matrix <- do.call(cbind,lapply(values,"[[",key))
    colnames(matrix) <- days
    matrix
  }
  list(delta=assemble("delta"),level=assemble("level"))
}
response <- list(adult=list(ub=date_effects("ub","adult"),ac=date_effects("ac","adult")),
                 P12=list(ub=date_effects("ub","P12"),ac=date_effects("ac","P12")))
saveRDS(response,file.path(discord_tables,"full_peak_dates.rds"))
print(head(response$adult$ub$delta))
splits <- allocations %>% transmute(ub_sel,ac_sel,split=row_number()-1L)
write_precise(splits,file.path(discord_tables,"splits.tsv"))

# 3. Average the selected dates, reserving the others for
# evaluation. The 36 assignments overlap. Control levels on test
# dates enter some adjustments and must be kept distinct from P12.
split_signals <- function(mark,selection) {
  adult <- response$adult[[mark]]
  early <- response$P12[[mark]]
  select <- colnames(adult$delta) %in% strsplit(selection,"|",fixed=TRUE)[[1]]
  stopifnot(any(select),any(!select))
  value <- data.frame(sel=rowMeans(adult$delta[,select,drop=FALSE]),
       hold=rowMeans(adult$delta[,!select,drop=FALSE]),base=rowMeans(adult$level[,!select,drop=FALSE]),
       P12=rowMeans(early$delta),early=rowMeans(early$level))
  names(value) <- paste(names(value),mark,sep="_")
  value
}
first <- split_signals("ub",splits$ub_sel[1])
print(head(cbind(support,first)))

# 4. Separate the absolute log-ratio criterion from the percentile
# version. 'U' and 'A' require the other change to be close to zero.
# 'upup' is an optional positive response in both measurements.
assign_groups <- function(i) {
  x <- cbind(split_signals("ub",splits$ub_sel[i]),split_signals("ac",splits$ac_sel[i]))
  u <- x$sel_ub
  a <- x$sel_ac
  x$group <- case_when(u>=strong & a<= -strong~"both",u>=strong & abs(a)<flat~"U",
      abs(u)<flat & a<= -strong~"A",u>=strong & a>=strong~"upup",
      abs(u)<flat & abs(a)<flat~"neither",TRUE~"other")
  qu <- quantile(u[keep],c(.3,.6,.7),names=FALSE)
  qa <- quantile(a[keep],c(.3,.4,.7),names=FALSE)
  middle_u <- u>qu[1] & u<=qu[2]
  middle_a <- a>qa[2] & a<=qa[3]
  x$rank <- case_when(u>=qu[3] & a<=qa[1]~"both",u>=qu[3] & middle_a~"U",
            middle_u & a<=qa[1]~"A",a>=qa[3] & u>=qu[3]~"upup",
            middle_u & middle_a~"neither",TRUE~"other")
  x$ref <- peaks$ref
  x$split <- splits$split[i]
  assigned <- x[keep, ]
  summary <- bind_rows(lapply(actions,function(group) {
    d <- assigned[assigned$group==group, ]
    data.frame(split=splits$split[i],group,n=nrow(d),used_in_check=nrow(d)>=20L,
      adult_ub_heldout=mean(d$hold_ub),adult_ac_heldout=mean(d$hold_ac),
      p12_ub=mean(d$P12_ub),p12_ac=mean(d$P12_ac))
  }))
  list(data=assigned,summary=summary,cutoffs=data.frame(split=splits$split[i],
       ub30=qu[1],ub60=qu[2],ub70=qu[3],ac30=qa[1],ac40=qa[2],ac70=qa[3]))
}
records <- lapply(seq_len(nrow(splits)),assign_groups)
selections <- bind_rows(lapply(records,"[[","data"))
means <- bind_rows(lapply(records,"[[","summary"))
cutoffs <- bind_rows(lapply(records,"[[","cutoffs"))
print(head(means,5))
print(table(selections$group,selections$rank))
write_precise(means,file.path(discord_tables,"held_means.tsv"))
write_precise(cutoffs,file.path(discord_tables,"selection_thresholds.tsv"))
saveRDS(selections,file.path(discord_tables,"selections.rds"))
cat(nrow(selections),"peak and split assignments in",discord_tables,"\n")
