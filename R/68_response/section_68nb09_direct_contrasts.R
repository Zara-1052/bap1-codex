# 68_response/section_68nb09_direct_contrasts.R
# Do aligned and opposing sites in the same window differ in adult genotype response?
# Unit: an eligible window with at least one pair of opposite external strand differences.
# Inputs: 68ns02 counts and 53d preference profiles.
# Outputs: tables/response_pairs_chrom.tsv.gz, response_pair_counts.tsv, response_pairs.tsv.gz and examples.
# Working directory: research/R
# Rscript 68_response/section_68nb09_direct_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("68_response/response_pairs.R")
profile <- read_preferences()
d <- tail_sites()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Assign strong sites by their sequence and measured gap. Mean
# mouse classification uses the mean observed gap before thresholding.
# This differs from averaging the estimates for two sets of sites.
measure_pairs <- function(chr) {
  i <- which(d$chrom==match(chr,autosomes))
  rows <- list()
  for (key in age_screens) {
    data <- pair_measurements(d,i,profile,key)
    for (sample in names(data)) for (group in response_sets) {
      inside <- which(d$masks[i,paste(group,key,sep="_")])
      if (!length(inside)) next
      z <- data[[sample]][inside,,drop=FALSE]
      tile <- d$region[i[inside]]
      if (key=="11" && group=="gain_both" && sample=="mice" && chr=="chr14") {
        example <- data.frame(chrom=chr,pos=d$pos[i[inside]],start=d$start[i[inside]],z,
              aligned=z[,"dA"]>=1 & z[,"orient_T"]>10+1e-9,
              opposite=z[,"dA"]>=1 & z[,"orient_T"]< -10-1e-9)
        write_precise(example,file.path(response_tables,"pair_example.tsv"))
      }
      for (spec in c("within","T10")) {
        counts <- paired_windows(tile,z,spec)
        rows[[length(rows)+1L]] <- data.frame(chrom=chr,sample,group,split=key,spec,as.list(counts))
      }
    }
  }
  cat(chr,length(rows),"direct comparison arms\n")
  bind_rows(rows)
}
parts <- parallel::mclapply(autosomes,measure_pairs,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
rows <- bind_rows(parts)
write_precise(rows,file.path(response_tables,"response_pairs_chrom.tsv.gz"))

# 2. Retain unsupported chromosomes with zero contribution. Omit
# each chromosome from the support and summed rates together.
counts <- reports <- list()
fields <- setdiff(names(rows),c("chrom","sample","group","split","spec"))
values <- setdiff(fields,pair_support)
panels <- split(rows,interaction(rows[c("sample","spec","group")],drop=TRUE))
for (data in panels) {
  info <- data[1,c("sample","group","spec")]
  estimates <- list()
  for (key in age_screens) {
    x <- data[data$split==key,]
    y <- jack_totals(fill_autosomes(x,fields))
    counts[[length(counts)+1L]] <- data.frame(info,split=key,y[1,pair_support,drop=FALSE],row.names=NULL)
    stopifnot(min(y[,"tiles"])>0)
    estimates[[key]] <- y[,values]/y[,"tiles"]
  }
  report <- data.frame(info[rep(1,length(values)),],unit=sub("_.*","",values),metric=sub("^[^_]+_","",values),
                       summarize_screens(estimates),row.names=NULL)
  reports[[length(reports)+1L]] <- filter(report,sample!="mice" | metric!="orient_other_T")
}
support <- bind_rows(counts)
effects <- bind_rows(reports)
print(filter(effects,sample=="mice",group=="gain_both",unit=="difference",
                metric %in% c("adult","ctrl_adult","ont_T","orient_fail")))
write_precise(support,file.path(response_tables,"response_pair_counts.tsv"))
write_precise(effects,file.path(response_tables,"response_pairs.tsv.gz"))
cat("Saved",nrow(effects),"direct contrasts in",response_tables,"\n")
