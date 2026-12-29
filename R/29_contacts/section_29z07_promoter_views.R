# 29_contacts/section_29z07_promoter_views.R
# Does the contrast between the two distal Zic partners depend on the promoter bin?
# Unit    an age-specific CAGE library or within-library log contact contrast
# Inputs  29z02 strand-specific tags, 29z03 Zic bins and 29z05 joint and single-TSS contacts
# Outputs 29_contacts/tables/ zic_cage_top.tsv, zic_contact_sides.tsv and zic_contact_choices.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z07_promoter_views.R

library(data.table)
setDTthreads(1L)
source("29_contacts/contact_contrasts.R")
sources <- fread(file.path(p7_tables,"cage_sources.tsv"))
tags <- fread(file.path(p7_tables,"cage_tags.tsv.gz"))
regions <- readRDS(file.path(p7_tables,"zic_bins.rds"))$sets
both <- fread(file.path(p7_tables,"zic_contact_libraries.tsv.gz"))[anchor=="Zic_TSS"]
one <- fread(file.path(p7_tables,"zic_single_tss.tsv.gz"))
reference <- "P7_91957"
partners <- c("P7_90698","P7_91130","P7_90827","P7_91548","Gm29478_TSS","summits")
measures <- c("log_oe","log_preference","log_fixed_bait")
alternative_start <- 91368366L

# 29z07.1  Find the most supported 100 bp interval on each strand ----
# The highest plus-strand interval at P6 and P9 is distinct from
# the annotated Zic4 gene start but shares a 5 kb bin with Zic1.
at_promoters <- tags[start>=91362000L & start<=91390000L]
at_promoters[,bin:=start%/%100L*100L]
coverage <- at_promoters[,.(n=sum(reads)),by=.(Tag,strand,bin)]
top <- coverage[order(-n,bin),.(top_100bp=bin[1],reads=n[1],ties=sum(n==max(n))),by=.(Tag,strand)]
if (any(top$ties!=1L)) print(top[ties>1L])
top[,gene:=ifelse(strand=="+","Zic4","Zic1")]
top[,sample_order:=match(Tag,sources$Tag)]
top[,days:=sources$age[sample_order]]
top[,tpm:=reads/sources$total[sample_order]*1e6]
strongest <- top[order(sample_order,strand),.(sample=Tag,days,gene,top_100bp,reads,tpm)]
print(strongest)
stopifnot(alternative_start%/%map_res==regions$Zic1)
write_precise(strongest,file.path(p7_tables,"zic_cage_top.tsv"))
fwrite(coverage,file.path(p7_tables,"zic_cage_bins.tsv.gz"),sep="\t")

# 29z07.2  Compare two partners *inside* each Hi-C library ----
# These two partners were selected after examining responses.
# Keep this exploratory test separate from the wider P7 study.
observed <- both[scheme=="ice" & flank==1L]
stopifnot(!anyDuplicated(observed,by=c("age","sample","partner")))
choices <- dcast(observed,age+sample~partner,value.var="oe")
choices[,preference:=log2(P7_90698/P7_91957)]
print(choices[,.(age,sample,P7_90698,P7_91957,preference)])
write_precise(choices,file.path(p7_tables,"zic_contact_choices.tsv"))
ordered <- as.vector(outer(contact_samples,age_levels,paste))
y <- choices[match(ordered,paste(sample,age)),preference]
main <- contact_ages(matrix(y,nrow=2L,byrow=TRUE))
print(main)

# 29z07.3  Repeat for the annotated Zic4 or Zic1 bin alone ----
# The single Zic1 bin also tests the alternative Zic4 start. None of
# these Hi-C contrasts can assign a shared contact to one transcript.
both[,view:="both"]
one[,view:=anchor]
views <- rbind(both,one)
compare_regions <- function(x) {
  candidates <- if (x$view[1]=="both") partners else partners[1:2]
  results <- list()
  ref <- x[partner==reference]
  ref <- ref[match(ordered,paste(sample,age))]
  for (candidate in candidates) {
    measured <- x[partner==candidate]
    measured <- measured[match(ordered,paste(sample,age))]
    stopifnot(identical(measured$sample,ref$sample),identical(measured$age,ref$age))
    for (metric in measures) {
      paired <- measured[[metric]]-ref[[metric]]
      result <- contact_ages(matrix(paired,nrow=2L,byrow=TRUE))
      results[[paste(candidate,metric)]] <- cbind(data.table(measure=metric,a=candidate,b=reference),
                                                as.data.table(as.list(result)))
    }
  }
  rbindlist(results)
}
sides <- views[,compare_regions(cbind(view=view[1],.SD)),by=.(scheme,flank,view)]
print(sides[scheme=="ice" & flank==1L & measure=="log_oe",
             .(view,a,b,early_effect,adult_effect,adult_low,adult_high,difference,difference_low,difference_high)])
primary <- sides[view=="both" & scheme=="ice" & flank==1L & measure=="log_oe" & a=="P7_90698"]
stopifnot(nrow(primary)==1L,abs(primary$difference-main["difference"])<1e-12)
write_precise(sides,file.path(p7_tables,"zic_contact_sides.tsv"))
cat("Saved CAGE peaks, paired contact estimates and preferences in",p7_tables,"\n")
