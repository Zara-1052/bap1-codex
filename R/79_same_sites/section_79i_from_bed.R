# 79_same_sites/section_79i_from_bed.R
# Can a reader recover the displayed change from the exported coordinates alone
# once the two count archives, their keys and the window measurements are supplied?
# Unit: a CpG listed inside one exported 500 bp window and one library pair.
# Inputs: 79b regions, 79a values, paired ZIP files and metadata from laptop_data.R.
# Outputs: 79_same_sites/tables/bed_{support,estimates}.tsv and bed_profiles.rds
# Working directory: research/R
# Rscript 79_same_sites/section_79i_from_bed.R

source("79_same_sites/laptop_data.R")
source("79_same_sites/laptop_estimates.R")
folder <- "79_same_sites/regions"
windows <- read.delim(file.path(folder,"windows.tsv.gz"))
sites <- read.delim(file.path(folder,"CpGs.tsv.gz"))
assignment <- read.delim(file.path(folder,"assignments.tsv"))
dna <- readRDS(local_inputs[["dna"]])
data <- read_paired_dna()
scores <- read_scores(data$panel)
fields <- c("A","B","TM","D1","A21","TM21")

# 1. Each 1 bp interval identifies the forward C. Its paired measurement
# includes the complementary C one base later on the reference. The index
# is zero-based as in the original input ZIP.
ref <- data$panel[sites$panel_index+1L, ]
stopifnot(!anyDuplicated(windows$window),!anyDuplicated(sites$panel_index),
  nrow(sites)==sum(windows$strand_CpGs),all(ref$pos0==sites$pos0),all(ref$chrom==sites$chrom),
  all(sites$pos0+1L==sites$end0),all(data$common[sites$panel_index+1L]),
  all(ref$tail),max(abs(as.matrix(sites[fields])-scores[sites$panel_index+1L, ]))<1e-12)
at <- match(sites$window,windows$window)
stopifnot(!anyNA(at),all(ref$start==windows$start[at]),all(sites$site==windows$site[at]),
          all(tabulate(at,nrow(windows))==windows$strand_CpGs))
original <- dna[windows$site+1L, ]
stopifnot(all(original$chrom==windows$chrom),all(original$start==windows$start),
          all(original$n==windows$n),all(windows$end==windows$start+500L))
print(head(sites))

# 2. Match by the full exported BED key before transferring each
# column's mass over its own observed CpGs. The BED file alone cannot
# identify the measured pools. Use the companion assignment table.
profiles <- support <- estimates <- list()
for (arm in c("KR","Ac")) {
  member <- windows$group==arm
  bed <- read.delim(file.path(folder,paste0(arm,".bed")),header=FALSE,
         col.names=c("chrom","start","end","window"))
  for (field in names(bed)) stopifnot(identical(bed[[field]],windows[member,field]))
  cat(arm,sum(member),"distinct windows,",sum(member[at]),"common CpGs,",
       sum(member & windows$strand_CpGs>0),"represented windows\n")
  for (j in seq_len(nrow(assignment))) {
    a <- assignment[j, ]
    held <- match(unlist(a[c("P12_control","P12_mutant","adult_control","adult_mutant")]),
                  data$pools$sample_id)
    stopifnot(!anyNA(held),all(data$pools$condition[held]==rep(c("control","mutant"),2L)))
    mass <- windows[[a$column]]*member
    stopifnot(abs(sum(mass)-1)<1e-9)
    change <- original[[paste0("total",held[4]-1L)]]-original[[paste0("total",held[3]-1L)]]
    present <- mass>0 & windows$strand_CpGs>0
    i <- which(present[at])
    index <- sites$panel_index[i]+1L
    weight <- mass[at[i]]/windows$strand_CpGs[at[i]]
    stopifnot(abs(sum(weight)-sum(mass[present]))<1e-9)
    delta <- adult_difference(data,held)
    profiles[[arm]][[a$column]] <- partial_slope(as.matrix(sites[i,fields]),delta[index, , ],
                                                 data$chrom[index],weight)
    support[[paste(arm,j)]] <- data.frame(arm,column=a$column,windows=sum(present),sites=length(i),
                                          mass=sum(weight),full_change=sum(mass*change))
  }
  y <- Reduce("+",profiles[[arm]])/nrow(assignment)
  estimates[[arm]] <- data.frame(arm,genomic_interval(y))
}
totals <- do.call(rbind,support)
result <- do.call(rbind,estimates)
print(aggregate(full_change~arm,totals,mean))
print(result)
saveRDS(profiles,file.path(local_tables,"bed_profiles.rds"))
write_precise(totals,file.path(local_tables,"bed_support.tsv"))
write_precise(result,file.path(local_tables,"bed_estimates.tsv"))
cat(nrow(result),"transfer estimates from",folder,"\n")
