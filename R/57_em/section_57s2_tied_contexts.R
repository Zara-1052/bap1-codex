# 57_em/section_57s2_tied_contexts.R
# Historical comparison only. What did rounding a tied preference do to the strand means?
# Unit: one sampled CpG in an adult comparison, including ties at identical contexts.
# Inputs: 53c–d biochemical rates, 57a counts, 57r weights and 57s fitted outcomes.
# Outputs: historical/orientation/balance{,_screens}.tsv.gz, direction records and
# 57_em/tables/{orientation_changes,orientation_by_screen,orientation_support}.tsv.
# Working directory: research/R
# Rscript 57_em/section_57s2_tied_contexts.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/strand_arithmetic.R")
source("57_em/strand_moments.R")
historical <- "57_em/historical/orientation"
dir.create(historical,recursive=TRUE,showWarnings=FALSE)
data <- em_panel()
panel <- data$panel
words <- read_preferences()
activity <- readRDS("53_sequence/tables/methyltransferases.rds")$denovo
matches <- readRDS(file.path(em_tables,"balance_weights.rds"))
estimates <- readRDS(file.path(em_tables,"balance_omissions.rds"))
chrom <- match(panel$chrom,autosomes)
fields <- c("unfavored_D","favored_D")

# 1. A score standardized separately in reverse order may differ at a
# self-complementary word. A nonzero sign then assigns one strand the full
# weight. Use the published activities themselves for a physical tie.
opposite <- words$complement+1L
old <- ordered_preferences()[,"A"]
new <- sign(activity$A-activity$A[opposite])
record <- data.frame(code=0:4095,word=words$words,reverse=words$words[opposite],
              activity=activity$A,opposite=activity$A[opposite],old,old_sign=sign(old),new,
              n=tabulate(panel$code+1L,4096L),common3=tabulate(panel$code[data$min_depth>=3]+1L,4096L))
different <- record$old_sign!=record$new
stopifnot(all(record$word[different]==record$reverse[different]),all(new[different]==0),
          all(abs(old[different])<1e-12))
print(head(record[different,]))
affected <- which(different[panel$code+1L])
print(head(data.frame(row=affected,panel[affected,1:5])))
write_precise(record,file.path(historical,"word_signs.tsv"))
write_precise(data.frame(row=affected,panel[affected,1:5],depth=data$min_depth[affected]),
              file.path(historical,"affected_dyads.tsv"))

# 2. Recompute the two strand amounts under both conventions. All other
# quantities use exactly the same 57s fits and 57r weights. In the original
# rule a true zero entered both columns as the mean of the two strands.
side_changes <- function(rows,batch,preference,weights) {
  p <- data$percent[rows,batch_order(batch),]
  change <- ((p[,2,]-p[,1,])+(p[,4,]-p[,3,]))/2
  side <- preference[panel$code[rows]+1L]
  preferred <- (1+side)/2
  favored_D <- change[,1]*preferred+change[,2]*(1-preferred)
  unfavored_D <- change[,2]*preferred+change[,1]*(1-preferred)
  counts <- em_sums(cbind(mass=weights,unfavored_D=weights*unfavored_D,
                          favored_D=weights*favored_D),chrom[rows])
  counts[,fields]/counts[,"mass"]
}
archive <- estimates
support <- list()
for (screen in names(matches)) {
  batch <- test_batch(screen)
  for (label in names(matches[[screen]])) {
    fit <- matches[[screen]][[label]]
    earlier <- list()
    for (arm in c("case","other")) {
      w <- fit$weight*(fit$case==(arm=="case"))
      rows <- fit$rows
      k <- paste(label,arm)
      earlier[[arm]] <- side_changes(rows,batch,sign(old),w)
      corrected <- side_changes(rows,batch,new,w)
      stopifnot(max(abs(corrected-estimates[[screen]][[k]][,fields]))<1e-8)
      hit <- different[panel$code[rows]+1L]
      support[[length(support)+1L]] <- data.frame(fit$info,arm,selected=sum(w>0),
          reoriented=sum(hit & w>0),mass=sum(w[hit]))
    }
    earlier$difference <- earlier$case-earlier$other
    for (arm in names(earlier)) archive[[screen]][[paste(label,arm)]][,fields] <- earlier[[arm]]
  }
}
write_precise(bind_rows(support),file.path(em_tables,"orientation_support.tsv"))
saveRDS(archive,file.path(historical,"balance_omissions.rds"))

# 3. Compare all weighted estimates and both interval limits. Report a
# crossing whenever either interval changes its decision about zero.
key <- c("case","other","model","arm")
previous <- read.delim(file.path(em_tables,"balance_screens.tsv.gz"))
key_names <- function(d) do.call(paste,d[key])
labels <- key_names(previous)
for (i in seq_len(nrow(previous))) {
  previous[i,fields] <- archive[[as.character(previous$screen[i])]][[labels[i]]][1,fields]
}
updated <- read.delim(file.path(em_tables,"balance_screens.tsv.gz"))
contrast <- bind_rows(lapply(fields,function(field)
     data.frame(previous[c("screen","test_batch",key)],field,old=previous[[field]],new=updated[[field]],
                change=updated[[field]]-previous[[field]])))
write_precise(previous,file.path(historical,"balance_screens.tsv.gz"))
write_precise(contrast,file.path(em_tables,"orientation_by_screen.tsv"))
current <- read.delim(file.path(em_tables,"balance.tsv.gz"))
before <- current
loc <- key_names(before)
for (k in names(archive[[1]])) {
  z <- fold_interval(lapply(archive,"[[",k))
  i <- which(loc==k)
  z <- z[match(before$endpoint[i],z$measure),]
  before[i,c("value","lo","hi","smallest","largest")] <- z[c("value","lo","hi","min_split","max_split")]
}
write_precise(before,file.path(historical,"balance.tsv.gz"))
compare <- data.frame(current[c(key,"endpoint")],old=before$value,new=current$value,
       delta=current$value-before$value,old_lo=before$lo,old_hi=before$hi,lo=current$lo,hi=current$hi,
       sign_change=sign(before$value)!=sign(current$value),
       interval_change=(before$lo>0)!=(current$lo>0) | (before$hi<0)!=(current$hi<0))
stopifnot(all(compare$delta[!compare$endpoint %in% fields]==0))
compare <- filter(compare,endpoint %in% fields)
print(compare[which.max(abs(compare$delta)),])
print(filter(compare,interval_change | sign_change))
print(table(compare$sign_change,compare$interval_change))
write_precise(compare,file.path(em_tables,"orientation_changes.tsv"))
cat(sum(different),"words,",length(affected),"panel dyads,",sum(record$common3[different]),"at depth three\n")
cat("Largest change per screen",max(abs(contrast$change)),"points. See",em_tables,"\n")
