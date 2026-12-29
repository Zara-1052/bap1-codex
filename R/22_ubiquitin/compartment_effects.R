# 22_ubiquitin/compartment_effects.R
# Quantify library shares conditional on broad compartment and proximity
# to acetylation. The matrix index combines class, quintile and distance.
distance_names <- c("in_peak","0-5kb","5-20kb","20-100kb","100-500kb",">500kb")

# Expand nonzero cells, as in the source. Excluded PC1 is explicitly −1.
expand_counts <- function(meta,count_dir,historical) {
  path <- if (historical && meta$input=="lab_bam") file.path(count_dir,"historical") else count_dir
  measurements <- readRDS(file.path(path,paste0(meta$library,".rds")))
  rbindlist(lapply(c("adult","P13"),function(age) {
    total <- measurements[[age]]
    active <- which(total>0L)
    cell <- active-1L
    data.table(name=meta$name,mark=meta$mark,age=meta$stage,unit=meta$unit,genotype=meta$genotype,
               pc_ref=paste0(age,"PC1"),cls=class_names[cell%/%36L + 1L],
               pcq=(cell%/%6L)%%6L - 1L,dist=distance_names[cell%%6L + 1L],n=total[active])
  }))
}

# Average log share among libraries with the same collection or RING1B
# pairing. For a fair contrast both genotypes must occur in that cell.
unit_changes <- function(data,groups,label) {
  keys <- c("name","mark","age","unit","genotype",groups)
  grouped <- data[,.(n=sum(n),total=total[1]),by=keys]
  grouped[, signal:=log2(pmax(n/total,1e-12))]
  model <- c("mark","age","unit",groups)
  contrasts <- grouped[,.(ctrl=mean(signal[genotype=="ctrl"]),mut=mean(signal[genotype=="mut"])),
                       by=model]
  contrasts <- contrasts[is.finite(ctrl) & is.finite(mut)]
  contrasts[, eff:=mut-ctrl]
  contrasts[, c("ctrl","mut"):=NULL]
  summary <- contrasts[,.(mean=mean(eff),min=min(eff),max=max(eff),n_units=.N,n_neg=sum(eff<0)),
                       by=c("mark","age",groups)]
  contrasts[,table:=label]
  summary[,table:=label]
  list(units=contrasts,summary=summary)
}

# The matched calculation restricts the denominator to bins with PC1
# and offsets each observed cell by half a fragment. Estimate the same
# genotype contrast for both focal and quiet bins, then subtract within
# each PC1 × distance stratum before weighting by focal territory.
match_compartment <- function(adult,territory) {
  data <- copy(adult[pcq>=0L])
  data[, total:=sum(n),by=name]
  data[, group:=ifelse(cls %in% c("quiet_inter","quiet_genic"),"quiet",cls)]
  by_library <- data[,.(n=sum(n),total=total[1L]),by=.(name,mark,age,unit,genotype,group,pcq,dist)]
  by_library[, l:=log2((n+.5)/total)]
  by_group <- by_library[,.(mut=mean(l[genotype=="mut"]),ctrl=mean(l[genotype=="ctrl"])),
                        by=.(mark,age,unit,group,pcq,dist)]
  by_group <- by_group[is.finite(mut) & is.finite(ctrl)]
  by_group[, shift:=mut-ctrl]
  wide <- dcast(by_group,mark+age+unit+pcq+dist~group,value.var="shift")
  results <- observed <- list()
  for (label in c("me3_only","active","ub_other","flank")) {
    paired <- wide[is.finite(get(label)) & is.finite(quiet)]
    paired[, difference:=get(label)-quiet]
    area <- territory[cls==label,.(pcq,dist,w=bins)]
    compared <- merge(paired,area,by=c("pcq","dist"))[w>0]
    observed[[label]] <- compared[,.(focal=label,mark,age,unit,pcq,dist,w,difference)]
    groups <- list(all=0:4,"B(q0-1)"=0:1,"mid(q2)"=2L,"A(q3-4)"=3:4)
    for (name in names(groups)) {
      z <- compared[pcq %in% groups[[name]]]
      if (!nrow(z)) next
      support <- sum(unique(z,by=c("pcq","dist"))$w)*50/1e6
      date <- z[,.(delta=weighted.mean(difference,w)),by=.(mark,age,unit)]
      results[[paste(label,name)]] <- date[,.(focal=label,pc=name,mean=mean(delta),min=min(delta),max=max(delta),
                                         n_units=.N,n_neg=sum(delta<0),territory_Mb=support),by=.(mark,age)]
    }
  }
  list(matches=rbindlist(observed),summary=rbindlist(results))
}
