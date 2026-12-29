# 68_orientation/section_68no08_nested_preferences.R
# Is an enzyme score informative beyond the central four or six bases?
# Unit: one partial coefficient per arm, animal, screen and chromosome omission.
# Inputs: 68ns02 observed sites, 53d scores and the 68no02 matched regression.
# Outputs: tables/nested_omissions.tsv.gz, nested.tsv and nested_designs.rds.
# Working directory: research/R
# Rscript 68_orientation/section_68no08_nested_preferences.R

suppressPackageStartupMessages(library(dplyr))
source("68_orientation/inner_sequence.R")
profile <- read_preferences()
d <- tail_sites()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
models <- flank_models(profile)
saveRDS(models,file.path(orientation_tables,"nested_designs.rds"))
screens <- expand.grid(split=age_screens,sample=mouse_ids,stringsAsFactors=FALSE)

# 1. Repeat the match on chromosomes 5–19, using the other mouse
# for both chemical bands. An omission changes the common support.
one_screen <- function(j) {
  sample <- screens$sample[j]
  key <- screens$split[j]
  gain <- d$masks[,paste0("gain_",key)]
  loss <- d$masks[,paste0("loss_",key)]
  i <- which((gain | loss) & d$chrom>=5L)
  other <- observed_strands(d$raw,i,setdiff(mouse_ids,sample))
  avg <- (other$plus[,c("T","H")]+other$minus[,c("T","H")])/2
  band <- floor(round(10*avg,10))
  band[band>=10] <- 9L
  cell <- d$words[i]+4096L*(10L*band[,1]+band[,2])
  # Supply exactly one measured mouse. An earlier attempt passed
  # both animals into a calculation expecting a single sample.
  target <- observed_strands(d$raw,i,sample)
  y <- (target$plus-target$minus)[,c("T","M","H","failed","no_call","different","deleted","valid")]
  y[,1:7] <- y[,1:7]*100
  colnames(y) <- nested_outcomes
  cells <- matching_cells(cell,loss[i],d$chrom[i],y)
  records <- lapply(c(0L,5:19),function(omit) {
    by_word <- nested_targets(cells,y,omit)
    slopes <- nested_slopes(by_word$weight,by_word$y,models)
    data.frame(sample,split=key,omit,slopes)
  })
  cat(sample,key,length(cells$key),"shared chemistry cells\n")
  bind_rows(records)
}
parts <- parallel::mclapply(seq_len(nrow(screens)),one_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(screens$sample[bad[1]]," ",parts[[bad[1]]])
raw <- bind_rows(parts)
write_precise(raw,file.path(orientation_tables,"nested_omissions.tsv.gz"))

# 2. The unadjusted-flank version is the matched regression from
# 68no02. Compare it internally before inferring changes after adjustment.
prior <- data.table::fread(file.path(orientation_tables,"balance_omissions.tsv.gz"),data.table=FALSE,
                                colClasses=c(split="character"))
prior <- filter(prior,panel=="reserved",method=="other10")
for (variable in orientation_terms) {
  p <- raw %>% filter(model=="unadjusted_flanks",arm!="gain_minus_loss",.data$variable==.env$variable) %>%
       left_join(prior,by=c("sample","split","omit","arm"),relationship="one-to-one")
  for (term in c("T","M","H","fail")) {
    stopifnot(max(abs(p[[paste("adjusted",variable,term,sep="_")]]-p[[term]]))<1e-8)
  }
}

# 3. Average screens within each mouse before estimating the interval
# on a mean of two mice with fifteen chromosome omissions.
fields <- c("retained",nested_outcomes)
by_term <- split(raw,interaction(raw[c("model","variable","arm")],drop=TRUE))
summaries <- lapply(by_term,function(rows) {
  averages <- rows %>% group_by(sample,omit) %>% summarise(across(all_of(fields),mean),.groups="drop")
  x <- as.matrix(filter(averages,sample=="CBM2")[fields])
  y <- as.matrix(filter(averages,sample=="CBM3")[fields])
  stopifnot(nrow(rows)==128L,nrow(x)==16L,nrow(y)==16L)
  mean <- (x+y)/2
  jack <- mean[-1,]
  half <- qt(.975,14)*sqrt(14/15*colSums(sweep(jack,2,colMeans(jack))^2))
  data.frame(model=rows$model[1],variable=rows$variable[1],arm=rows$arm[1],outcome=fields,
          value=mean[1,],lo=mean[1,]-half,hi=mean[1,]+half,CBM2=x[1,],CBM3=y[1,],row.names=NULL)
})
results <- bind_rows(summaries)
print(filter(results,arm=="gain_minus_loss",variable %in% c("A","TM"),outcome %in% c("T","retained")))
write_precise(results,file.path(orientation_tables,"nested.tsv"))
cat("Saved",nrow(results),"partial coefficients and retained information summaries in",orientation_tables,"\n")
