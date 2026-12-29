# 69_strand_index/quality_controls.R
# Locate an R1 control at the modal offset, then group the labelled
# C and T observations by block of the original sequencing run.
# 'spot' starts at one. Block and template coordinates start at zero.
modal_control <- function(spot,sequence,quality,templates,total) {
  j <- match(chartr("C","T",substr(sequence,16L,45L)),templates$converted)
  k <- which(!is.na(j))
  stopifnot(all(startsWith(templates$converted,"T")))
  data.frame(sequence=templates$sequence[j[k]],strand=templates$strand[j[k]],
       spot=spot[k],block=as.integer(floor((spot[k]-1)*16/total)),
       prefix=spot[k]<=7000000L,bases=substr(sequence[k],1L,60L),quality=substr(quality[k],1L,60L))
}

# Preserve zero count positions as well as observed bases. The first
# six cycles can be tabulated but do not enter the Q20 estimate.
control_blocks <- function(matches,labels,run,blocks=0:15) {
  records <- merge(matches,labels,by=c("sequence","strand"),sort=FALSE)
  k <- records$offset+1L
  b <- substring(records$bases,k,k)
  q <- utf8ToInt(paste0(substring(records$quality,k,k),collapse=""))-33L
  stopifnot(all(q>=0L & q<=93L))
  records$called <- b %in% c("C","T")
  records$modified <- b=="C"
  records$pass <- q>=20L & records$offset>=6L
  tally <- records %>% group_by(sequence,strand,offset,block) %>%
      summarise(n=sum(called),C=sum(modified),n_high=sum(called & pass),
                C_high=sum(modified & pass),.groups="drop")
  expand <- merge(labels,data.frame(block=blocks),by=NULL)
  result <- left_join(expand,tally,by=c("sequence","strand","offset","block"),relationship="one-to-one")
  fields <- c("n","C","n_high","C_high")
  for (field in fields) result[[field]][is.na(result[[field]])] <- 0L
  result %>% transmute(run=run,control=sequence,strand,pos=offset,state,cg,block,n,C,n_high,C_high)
}

# Quantify which alleles pass among all paired observations, before
# choosing the first one at any endpoint. Treat the mates separately.
retention_blocks <- function(x) {
  tally <- filter(x,paired) %>% group_by(run,block,mate,allele) %>%
    summarise(total=base::sum(size),accepted=base::sum(.data$sum),.groups="drop")
  c_counts <- filter(tally,allele==1L) %>% select(-allele)
  t_counts <- filter(tally,allele==0L) %>% select(-allele)
  stopifnot(nrow(c_counts)==nrow(t_counts))
  full_join(c_counts,t_counts,by=c("run","block","mate"),relationship="one-to-one",
            suffix=c("_C","_T")) %>%
    transmute(block,mate,n=total_C+total_T,n20=accepted_C+accepted_T,
              retainC=accepted_C/total_C,retainT=accepted_T/total_T,
              all=total_C/n,q20=accepted_C/n20,shift_pp=100*(q20-all),run)
}
