# 56_direction/section_56j_matched_intervals.R
# After matching, how large is the strand difference in each animal?
# Unit: one animal on one assay. Repeated control screens share its observations.
# Inputs: 56i gain and loss means with exact eligibility and genomic omissions.
# Outputs: 56_direction/tables/strand_<assay>.tsv.gz and strand_<assay>_flags.tsv.
# Working directory: research/R
# Rscript 56_direction/section_56j_matched_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/matched_strands.R")
stages <- strsplit(Sys.getenv("BAP1_PAIR_STAGES","pilot,nano,WGBS,TAB"),",",fixed=TRUE)[[1]]
group_fields <- c("stage","age","procedure","class_name","animal")
minimum_mass <- 40L
read_screen <- function(stage) data.table::fread(
   file.path(direction_tables,paste0("strand_",stage,"_omissions.tsv.gz")),
   data.table=FALSE,nThread=1,na.strings="NA")

# 1. Take a gain-minus-loss difference *within* a screen. Different
# screens can include the same site. They preserve the role of the
# earlier selections without increasing the number of measured animals.
first <- read_screen(stages[1])
example <- filter(first,animal==first$animal[1],class_name=="both",procedure=="raw",omit==0)
print(example[,c("animal","screen","arm","eligible","in_matched","mass","gap","n_higher","n_lower","n_equal")])

# 2. Pair each deletion by chromosome and screen before subtracting.
# An empty cell prevents the full comparison. A small positive matched
# mass is flagged but its estimates are retained, as in the pilot.
matched_interval <- function(data) {
  key <- data[1,group_fields]
  screens <- sort(unique(data$screen))
  expected <- if (key$stage=="pilot") 2L else 4L
  entries <- table(data$arm,data$screen,data$omit)
  valid <- length(screens)==expected && all(dim(entries)==c(2,expected,20)) &&
           all(entries==1L) && setequal(data$omit,0:19) && !anyNA(data$gap)
  if (!valid) return(list(flag=data.frame(key,reason="one or more empty cells")))
  scarce <- min(data$mass)<minimum_mass
  flag <- if (scarce) data.frame(key,reason="shared mass under 40") else NULL
  by_screen <- lapply(screens,function(screen) {
    selected <- data[data$screen==screen,]
    ordered <- function(arm) {
      d <- selected[selected$arm==arm,]
      as.matrix(d[order(d$omit),strand_values])
    }
    gain <- ordered("gain")
    loss <- ordered("loss")
    list(gain=gain,loss=loss,gain_minus_loss=gain-loss)
  })
  results <- bind_rows(lapply(c("gain","loss","gain_minus_loss"),function(arm) {
    values <- lapply(by_screen,"[[",arm)
    interval <- genomic_interval(Reduce("+",values)/length(screens))
    whole <- do.call(rbind,lapply(values,function(z) z[1,]))
    range <- data.frame(screen_low=apply(whole,2,min),screen_high=apply(whole,2,max),row.names=NULL)
    estimates <- data.frame(key[rep(1,nrow(interval)),],arm,metric=interval$measure,
            interval[,c("value","lo","hi")],range,scarce,row.names=NULL)
    if (arm!="gain_minus_loss") {
      whole <- data[data$arm==arm & data$omit==0,]
      for (field in support_fields) {
        estimates[[paste0(field,"_min")]] <- min(whole[[field]])
        estimates[[paste0(field,"_max")]] <- max(whole[[field]])
      }
    }
    estimates
  }))
  list(result=results,flag=flag)
}

# 3. Each mouse is still a separate result. Test the biology with
# the actual number of animals. The intervals here vary the genome.
for (stage in stages) {
  data <- if (stage==stages[1]) first else read_screen(stage)
  groups <- split(data,do.call(paste,data[group_fields]))
  reports <- lapply(groups,matched_interval)
  result <- bind_rows(lapply(reports,"[[","result"))
  flags <- bind_rows(lapply(reports,"[[","flag"))
  if (!nrow(flags)) flags <- data.frame(data[0,group_fields],reason=character())
  print(result %>% filter(class_name %in% c("both","opposed"),procedure=="other10",
         metric=="gap",arm=="gain_minus_loss") %>% select(animal,class_name,value,lo,hi,scarce))
  print(table(flags$reason))
  write_precise(flags,file.path(direction_tables,paste0("strand_",stage,"_flags.tsv")))
  write_precise(result,file.path(direction_tables,paste0("strand_",stage,".tsv.gz")))
  cat(stage,nrow(result),"summaries,",nrow(flags),"flags in",direction_tables,"\n")
}
