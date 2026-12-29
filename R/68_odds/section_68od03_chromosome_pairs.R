# 68_odds/section_68od03_chromosome_pairs.R
# Is the preferred-to-partner odds multiplier the same in gains and losses?
# Unit: pairs from distinct chromosomes with one shared written sequence.
# Inputs: 68ns02 tail library counts, 53d enzyme preferences and 68od01 extended words.
# Outputs: tables/odds_omissions.tsv.gz and length_support.tsv.
# Working directory: research/R
# Rscript 68_odds/section_68od03_chromosome_pairs.R

source("68_odds/discordant_products.R")
d <- tail_sites()
outer <- readRDS(file.path(odds_tables,"outer.rds"))
classes <- word_classes(read_preferences())
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
sequences <- list("8"=d$words,"10"=outer$w10,"12"=outer$w12)
for (code in sequences) {
  stopifnot(length(code)==length(d$words),all(code[code>=0]%%4096L==d$words[code>=0]))
}

# 1. At every matched site, discordances use the two technical
# preparations in the same mouse in both possible assignments.
products <- discordant_calls(d$raw)
example <- which(d$chrom==5 & d$pos==107496686)
print(data.frame(columns,p=products$p[example,],q=products$q[example,]))

# 2. Here all autosomes enter. Match exact word only, regardless
# of chemistry. Each word's pair mean receives the smaller number of
# gain or loss observations, or zero when no distinct chromosomes remain.
screens <- expand.grid(split=age_screens,width=names(sequences),stringsAsFactors=FALSE)
calculate_odds <- function(j) {
  key <- screens$split[j]
  width <- screens$width[j]
  code <- sequences[[width]]
  gain <- d$masks[,paste0("gain_",key)]
  loss <- d$masks[,paste0("loss_",key)]
  eligible <- gain | loss
  i <- which(eligible & code>=0)
  values <- list(p=products$p[i,],q=products$q[i,])
  cells <- shared_word_totals(code[i],loss[i],d$chrom[i],values)
  rows <- lapply(0:19,function(omit) different_chromosomes(cells,omit,classes))
  support <- data.frame(length=as.integer(width),split=key,base=sum(eligible),exact=length(i),
       not_unmasked12=sum(!outer$unmasked[i]),shared_words=length(cells$word),
       gain_shared=sum(cells$ng),loss_shared=sum(cells$nl))
  print(support)
  list(support=support,effects=data.frame(length=as.integer(width),split=key,dplyr::bind_rows(rows)))
}
outputs <- parallel::mclapply(seq_len(nrow(screens)),calculate_odds,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(outputs,is.list,TRUE))
if (length(bad)) stop(screens$split[bad[1]]," ",outputs[[bad[1]]])
support <- dplyr::bind_rows(lapply(outputs,"[[","support"))
measurements <- dplyr::bind_rows(lapply(outputs,"[[","effects"))
write_precise(support,file.path(odds_tables,"length_support.tsv"))
write_precise(measurements,file.path(odds_tables,"odds_omissions.tsv.gz"))
cat("Saved",nrow(measurements),"cross-chromosome ratios in",odds_tables,"\n")
