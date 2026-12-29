# 68_orientation/section_68no01_measured_strands.R
# Which strand is predicted to carry more modified DNA at each CpG?
# Unit: one of 4,096 words, then each eligible dyad in the two normal mice.
# Inputs: 53d standardized scores and 68ns02 tail counts on the mm10 grid.
# Outputs: tables/classes.tsv, CBM{2,3}_levels.rds and example_assignment.tsv.gz.
# Working directory: research/R
# Rscript 68_orientation/section_68no01_measured_strands.R

source("68_orientation/oriented_rates.R")
dir.create(orientation_tables,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
profile <- read_preferences()
d <- tail_sites()
screens <- "11"

# 1. Evaluate the six prespecified rules without looking at the
# external H or T measurements. The classes are not mutually exclusive.
x <- sequence_matrix(profile,0:4095,"strand")[,orientation_terms]
classes <- preference_classes(x)
lookup <- data.frame(word=profile$words,code=0:4095,x,classes$use)
print(colSums(classes$use))
print(lookup[lookup$word=="TCTCGTGT",])
write_precise(lookup,file.path(orientation_tables,"classes.tsv"))

# 2. The response uses both runs of one mouse. The primary matching
# covariates use only the other animal. Keep rates on the two sides
# separate until the oriented contrast is defined.
counts <- mouse_counts(d$raw)
rates <- lapply(1:2,function(i) list(plus=orientation_rates(counts[,i,1,]),
                                      minus=orientation_rates(counts[,i,2,])))
for (j in 1:2) {
  other <- rates[[3-j]]
  target <- rates[[j]]
  avg <- (other$plus[,c("T","H")]+other$minus[,c("T","H")])/2
  y <- cbind(target$plus,target$minus,avg)
  colnames(y) <- c(paste0("plus_",orientation_measures),paste0("minus_",orientation_measures),
                  "other_T","other_H")
  stopifnot(all(is.finite(y)),all(y[,"other_H"]<=y[,"other_T"]))
  saveRDS(y,response_file(mouse_ids[j]))
}

# 3. Trace one screen before generalizing to the omissions. Reserve
# chromosomes 5–19 after the 1–4 pilot. A cell containing only gain
# sites or only loss sites cannot supply a comparison.
y <- readRDS(response_file("CBM2"))
gain <- d$masks[,paste0("gain_",screens)]
loss <- d$masks[,paste0("loss_",screens)]
take <- which((gain | loss) & d$chrom>=5)
cell <- chemistry_key(d$words[take],y[take,],"other10")
n <- tabulate(cell[gain[take]]+1L,409600L)
m <- tabulate(cell[loss[take]]+1L,409600L)
j <- cell+1L
weights <- pmin(n[j],m[j])/ifelse(gain[take],n[j],m[j])
example <- data.frame(chr=d$chrom[take],pos=d$pos[take],tile=d$start[take],word=profile$words[d$words[take]+1L],
     arm=ifelse(gain[take],"gain","loss"),cell,other_T=y[take,"other_T"],other_H=y[take,"other_H"],
     n_gain=n[j],n_loss=m[j],weight=weights)
print(table(example$arm,example$weight>0))
print(head(example[example$word=="TCTCGTGT" & example$weight>0,]))
write_precise(example,file.path(orientation_tables,"example_assignment.tsv.gz"))
cat("Saved CBM2 assignments and both sets of strand measurements in",orientation_tables,"\n")
