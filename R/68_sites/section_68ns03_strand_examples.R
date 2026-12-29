# 68_sites/section_68ns03_strand_examples.R
# How can I trace one sequence comparison to both source coordinates?
# Unit: one sampled CpG, library and mm10 strand. Sampling ignores the effect.
# Inputs: 68ns02 tail sites and 53d sequence scores.
# Outputs: tables/example_draws.tsv and example_counts.tsv.gz.
# Working directory: research/R
# Rscript 68_sites/section_68ns03_strand_examples.R

source("68_sites/linked_counts.R")
d <- tail_sites()
profile <- read_preferences()
seed <- 85917L
np <- reticulate::import("numpy",convert=FALSE)
generator <- np$random$default_rng(seed)
groups <- c("gain","loss","gain_both","gain_ac_loss","loss_ac_loss")

# 1. Orient each eligible word by its DNMT3A difference. The two
# classes require a second contrast of at least half a TET score unit.
gap <- profile$profiles["forward",,]-profile$profiles["reverse",,]
a <- gap[d$words+1L,"A"]
tm <- gap[d$words+1L,"TM"]
classes <- list(same=abs(a)>=1 & sign(a)*tm>=.5,opposed=abs(a)>=1 & sign(a)*tm<= -.5)

# 2. Draw without replacement inside each group on the reserved
# chromosomes. The historical NumPy generator supplies only positions
# in the eligible list. A site can qualify in more than one group.
draws <- list()
for (chr in 5:19) for (g in groups) for (label in names(classes)) {
  eligible <- which(d$chrom==chr & d$masks[,paste0(g,"_11")] & classes[[label]])
  k <- min(6L,length(eligible))
  offsets <- as.integer(reticulate::py_to_r(generator$choice(length(eligible),k,replace=FALSE)))+1L
  stopifnot(!anyDuplicated(offsets))
  draws[[length(draws)+1L]] <- data.frame(selected_as=g,selection="11",comparison=label,
     chrom=autosomes[chr],eligible=length(eligible),rank=offsets,site=eligible[offsets])
}
chosen <- dplyr::bind_rows(draws)
write_precise(chosen,file.path(nano_site_tables,"example_draws.tsv"))

# 3. Restore the BED record. On an inverted mapping, mm10 plus
# corresponds to mm39 minus and hence the next reference base.
row <- rep(seq_len(nrow(chosen)),each=8)
i <- chosen$site[row]
library <- rep(rep(1:4,each=2),nrow(chosen))
side <- rep(1:2,4L*nrow(chosen))
target_side <- ifelse(d$inverted[i],3-side,side)
strand <- c("+","-")
counts <- sapply(seq_along(nano_fields),function(j) d$raw[cbind(i,library,side,j)])
colnames(counts) <- nano_fields
examples <- data.frame(chosen[row,1:4],tile_start=d$start[i],cg_start10=d$pos[i],cg_start39=d$pos39[i],
   strand10=strand[side],strand39=strand[target_side],bed_start39=d$pos39[i]+target_side-1L,
   plus_context=profile$words[d$words[i]+1L],preferred=ifelse(a[i]<0,"-","+"),
   dA=a[i],dTM=tm[i],sample=nano_ids[library],valid=rowSums(counts[,1:3]),counts,row.names=NULL)
stopifnot(min(examples$valid)>=5)
print(examples[1:8,])
write_precise(examples,file.path(nano_site_tables,"example_counts.tsv.gz"))
cat(nrow(examples),"measurements from",length(unique(i)),"distinct CpGs in",nano_site_tables,"\n")
