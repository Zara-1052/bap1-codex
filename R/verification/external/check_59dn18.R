# Rscript verification/external/check_59dn18.R
# Synthetic branch check only. Test the filter-to-contrast path on
# artificial positions, including multi-call dyads, sites lost under
# stricter filters and known changes. No data populate the chapter.
source("59_cerebellar_dnmt/filter_effects.R")
source("verification/core/compare.R")
scores <- dnmt_scores()
# Use synthetic labels to keep artificial counts out of the four
# real sample records even in diagnostic failures.
dnmt_names <- paste0("simulation",1:5)
set.seed(91305)
sim <- evidence <- list()
for (j in 1:4) {
  sim[[j]] <- list()
  for (chr in autosomes) {
    n <- 400L
    pos <- seq(4L,by=500L,length.out=n)
    # Every fifth measurement is stable. Generate distinct explicit
    # group flags and two independent word indices.
    tags <- matrix(rep(c(19L,35L,9L,67L,5L),length.out=n*4),n,4,
               dimnames=list(NULL,age_screens))
    data <- list(pos=pos,code=sample(0:4095,n,TRUE),near=sample(0:4095,n,TRUE),tags=tags)
    calls <- data.frame(pos=rep(pos,each=3),strand=rep(c(0L,1L,0L),n),
             m=rbinom(3*n,1,.2+j*.1),filter=sample(0:3,3*n,TRUE))
    base <- filter_array(calls,pos)
    published <- array(1L,c(n,2,2),dimnames=list(NULL,NULL,c("m","n")))
    he <- matrix(runif(n*2,10,80),n,2)
    for (label in names(cutoffs)) {
      raw <- filtered_positions(base$counts,cutoffs[label])
      removed <- filter_support(tags,dnmt_names[j],label,raw)
      matched <- release_overlap(dnmt_names[j],label,raw,published,base$row)
      summaries <- raw_sums(data,raw,scores,he)
      sim[[j]][[chr]][[label]] <- list(removed=removed,overlap=matched,summaries=summaries)
      # Directly average measured sides at simulated gain positions.
      selected <- subset(calls,filter<cutoffs[label])
      stopifnot(sum(raw$depth)==nrow(selected),sum(raw$m)==sum(selected$m),
                sum(raw$removed)==nrow(calls)-nrow(selected))
      means <- aggregate(m~pos+strand,selected,mean)
      dyads <- aggregate(m~pos,means,mean)
      gain <- dnmt_member(tags,"gain","11")[match(dyads$pos,pos)]
      evidence[[length(evidence)+1L]] <- data.frame(j,chr,label,n=sum(gain),total=sum(dyads$m[gain]))
    }
  }
}
actual <- raw_report(sim)
impact <- filter_totals(sim)
stopifnot(nrow(impact$impact)==320L,nrow(impact$overlap)==16L,nrow(actual$support)==576L)
direct <- do.call(rbind,evidence)
contrasts <- list()
for (label in names(cutoffs)) {
  z <- direct[direct$label==label,]
  values <- vapply(0:19,function(k) {
    retained <- if (k==0) z else z[z$chr!=autosomes[k],]
    m <- vapply(1:4,function(j) {
      subset <- retained[retained$j==j,]
      100*sum(subset$total)/sum(subset$n)
    },0.)
    mean(m[3:4])-mean(m[1:2])
  },0.)
  if (label=="none") none <- values
  tests <- list(values)
  names(tests) <- label
  if (label!="none") tests[[paste0(label,"_minus_none")]] <- values-none
  for (name in names(tests)) {
    independent <- genomic_interval(matrix(tests[[name]],ncol=1,dimnames=list(NULL,"T")))
    observed <- subset(actual$effects,filter==name & mode=="observed" & group=="gain" &
                         metric=="T" & sample=="difference")
    stopifnot(nrow(observed)==1L)
    contrasts[[name]] <- compare_tables(observed[c("value","lo","hi")],independent[-1],
                   paste("simulation only",name),numeric_fields=c("value","lo","hi"),atol=1e-9)
  }
}
save_comparison(do.call(rbind,contrasts),"verification/external/59dn18_fixture.tsv")
