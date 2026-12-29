# 92_provenance/section_92n2_heldout_effects.R
# Are H2AK119ub changes larger or smaller after holding out the selection date?
# Unit  log2 mutant-minus-control share difference within one collection date
# Inputs  92n1 library and chromosome counts, including unreadable bins
# Outputs  92_provenance/tables/heldout/{library_counts,shares,vote_effects,
#          union_effects,selection_bias}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92n2_heldout_effects.R

source("92_provenance/consensus.R")
out <- "92_provenance/tables/heldout"
x <- fread(file.path(out,"counts_by_chrom.tsv.gz"),colClasses=list(character="date"))
labels <- c(class_names[1:7],"quiet")
changes <- c("quiet","ub_other","flank","me3_only_minus_quiet")

# 92n2.1  Normalize within library before the shared-date comparisons ------
# Recalculate the denominator rather than assuming that the readable
# mask remains fixed. Pool the two quiet counts before taking logarithms.
counts <- dcast(x,public_name+date+genotype+rule~class,value.var="n",fun.aggregate=sum)
counts[,readable:=rowSums(.SD),.SDcols=class_names[1:7]]
counts[,quiet:=quiet_inter+quiet_genic]
stopifnot(all(counts[,uniqueN(readable),by=public_name]$V1==1L))
shares <- copy(counts)
for (label in labels) set(shares,j=label,value=counts[[label]]/counts$readable)
effects <- shares[,lapply(.SD,function(s) mean(log2(s[genotype=="mut"]))-mean(log2(s[genotype=="ctrl"]))),
             by=.(date,rule),.SDcols=labels]
effects[,me3_only_minus_quiet:=me3_only-quiet]
write_precise(counts,file.path(out,"library_counts.tsv"))
write_precise(shares,file.path(out,"shares.tsv"))

# 92n2.2  Restrict each held-out reference to its own omitted date --------
votes <- effects[rule %in% c("orig","all") | rule==paste0("ho_",date)]
votes[,labels:=sub("^ho_.*","ho",rule)]
votes[,rule:=NULL]
pooled <- votes[,lapply(.SD,mean),by=labels,.SDcols=c(labels,"me3_only_minus_quiet")]
pooled[,date:="mean_over_dates"]
print(pooled)
write_precise(rbind(votes,pooled,use.names=TRUE),file.path(out,"vote_effects.tsv"))

# 92n2.3  Compare unions at equal numbers of starting libraries ------------
# A and B exchange roles with date. C is a second held-out option only
# for the two 2024 dates. Average alternatives within date, then dates.
unions <- effects[rule %in% c("orig","U_A","U_B","U_C")]
unions[,july_or_january:=date %in% c("2024-01-03","2024-07-25")]
unions[,role:=fcase(rule=="orig","archived",
       july_or_january & rule=="U_A" | !july_or_january & rule=="U_B","in_sample",
       july_or_january & rule %in% c("U_B","U_C") | !july_or_january & rule=="U_A","held_out",
       default="other")]
setnames(unions,"rule","labels")
bias <- unions[role %in% c("in_sample","held_out"),
       lapply(.SD,function(z) z[role=="in_sample"]-mean(z[role=="held_out"])),by=date,.SDcols=changes]
print(bias)
print(bias[,lapply(.SD,mean),.SDcols=changes])
write_precise(unions,file.path(out,"union_effects.tsv"))
write_precise(bias,file.path(out,"selection_bias.tsv"))
cat("Saved both omitted-date designs under",out,"\n")
