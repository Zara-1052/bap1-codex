# 75_shared_regions/section_75b_shared_windows.R
# Do raw reads and fitted tracks show the same amount of 5hmCG in each window?
# Unit: a gene, valley, peak core or flank containing at least one matched dyad.
# Inputs: 75a matched counts, 01b and 70b fractions and 71b–d windows and pool labels.
# Outputs: 75_shared_regions/regions/chr*.rds and tables/{shared_windows,
# example_sites,example_region}.tsv
# Working directory: research/R
# Rscript 75_shared_regions/section_75b_shared_windows.R

suppressPackageStartupMessages(library(dplyr))
source("75_shared_regions/comparable_dyads.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
folder <- file.path(common_dir,"regions")
dir.create(folder,showWarnings=FALSE)
genes <- pc_genes()
elements <- pc_elements()
intervals <- region_windows(genes,elements,core=200L,gap=500L,radius=2000L)
by_chrom <- split(intervals,intervals$chrom)
late <- elements$source=="pc" & elements$category=="late"

# 1. In 74 each dyad contributed once to a group. Here let it
# contribute to every gene or peak overlapping it. A late center and
# a different anchor's flank may therefore share the same CpG.
# Within each region, the raw and deposited experiments use the
# identical dyads. The deposited PC values require common strands.
shared_means <- function(chr) {
  data <- measured(chr)
  reference <- profile_fractions(profile_data(chr,data),single_sum=FALSE)
  query <- by_chrom[[chr]]
  results <- coverage <- list()
  for (mode in read_policies) {
    calls <- dyad_counts(raw_policy(data,mode))
    for (control in names(raw_supports)) {
      raw <- choose_control(calls,control)
      i <- which(shared_channels(raw$n))
      pos <- data$pos[i]
      values <- cbind(reference[i, ,drop=FALSE],observed_fractions(raw,i))
      observed <- window_means(pos,values,query)
      key <- paste(mode,control)
      meta <- list(mode=mode,support=raw_supports[[control]],chrom=chr,control=control_names[[control]])
      results[[key]] <- data.frame(observed[observed$n>0, ],meta,row.names=NULL)
      coverage[[key]] <- data.frame(meta,dyads=length(i),measured=sum(observed$n>0),
                                     unobserved=sum(observed$n==0))

      # 2. Show a complete path through one late-site center. M is
      # OxBS, S is BS, and H is S minus M. The repeated mean of
      # the two WT clipped values differs from clipping a pooled WT.
      if (chr=="chr1" && mode=="r1_or_r2" && control=="both") {
        centers <- filter(observed,window=="core",n>0)
        flanks <- filter(observed,window=="flank",n>0)
        both <- intersect(centers$id,flanks$id)
        anchor <- both[which(late[both+1L])[1]]
        center <- elements$center[anchor+1L]
        distance <- abs(pos-center)
        members <- which(distance<=200 | (distance>500 & distance<=2000))
        sites <- data.frame(chrom=chr,id=anchor,center,pos=pos[members],
                window=ifelse(distance[members]<=200,"core","flank"),values[members, ,drop=FALSE])
        region <- filter(observed,id==anchor,window!="gene")
        stopifnot(nrow(sites)==sum(region$n))
        print(sites[c("id","pos","window","obsTK_h","obsWT_h","tk_h","wt_h")])
        print(region[c("id","window","n","obsTK_h","obsWT_h","tk_h","wt_h")])
        write_precise(sites,file.path(common_tables,"example_sites.tsv"))
        write_precise(region,file.path(common_tables,"example_region.tsv"))
      }
    }
  }
  # The id namespaces for genes and peaks differ. Include window,
  # assay selection, support and control in every uniqueness test.
  table <- bind_rows(results)
  stopifnot(!anyDuplicated(table[c("id","window","mode","support","control")]))
  saveRDS(table,file.path(folder,paste0(chr,".rds")))
  cat(chr,nrow(table),"measured windows over the support choices\n")
  bind_rows(coverage)
}

# 3. Save all measured windows before limiting peaks to those
# measured both centrally and in the flanks. Keep separate counts
# for each control and whether WT counts were pooled before division.
parts <- parallel::mclapply(chromosomes,shared_means,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(parts,is.data.frame,TRUE)
if (any(failed)) stop(chromosomes[which(failed)[1]]," ",parts[which(failed)[1]])
support <- bind_rows(parts)
print(support %>% group_by(control,support,mode) %>% summarise(across(dyads:unobserved,sum),.groups="drop"))
write_precise(support,file.path(common_tables,"shared_windows.tsv"))
cat(sum(support$measured),"measured windows saved under",folder,"\n")
