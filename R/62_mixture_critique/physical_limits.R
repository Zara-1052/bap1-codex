# 62_mixture_critique/physical_limits.R
# Changes are in percentage points. Total variation and replacement
# are presented in percent of DNA, except in the occupancy calculation.

# Minimum fraction f of an initial population with value c that must
# be replaced by a donor between 0 and 100 to produce change d.
minimum_replacement <- function(c,d) {
  stopifnot(all(c>0 & c<100))
  pmax(-d/c,d/(100-c))
}
physical_limits <- function(a,b) {
  x <- a[,"mut"]-a[,"ctrl"]
  y <- b[,"mut"]-b[,"ctrl"]
  result <- list(delta_A=x,delta_B=y,contrast=y-x,TV=pmax(abs(x),abs(y)),TV_allow_offset=abs(y-x)/2)
  reference <- c(a[,1:2],b[,1:2])
  if (min(reference)>0 && max(reference)<100) {
    result$replace_control <- 100*pmax(minimum_replacement(a[,"ctrl"],x),minimum_replacement(b[,"ctrl"],y))
    result$needed_A_at_half <- a[,"ctrl"]+2*x
    result$needed_B_at_half <- b[,"ctrl"]+2*y
  }
  for (field in colnames(a)) {
    result[[paste0(field,"_A")]] <- a[,field]
    result[[paste0(field,"_B")]] <- b[,field]
    result[[paste0(field,"_D")]] <- a[,field]-b[,field]
  }
  if ("early" %in% colnames(a)) {
    result$delta_early_A <- a[,"early_mut"]-a[,"early"]
    result$delta_early_B <- b[,"early_mut"]-b[,"early"]
    result$delay_contrast <- (b[,"early"]-a[,"early"])-(b[,"ctrl"]-a[,"ctrl"])
  }
  if ("Granule" %in% colnames(a)) {
    d <- a[,seven]-b[,seven]
    result$span <- do.call(pmax,as.data.frame(d))-do.call(pmin,as.data.frame(d))
    result$gap <- y-x-result$span
    result$replace_granule <- 100*pmax(minimum_replacement(a[,"Granule"],x),
                                      minimum_replacement(b[,"Granule"],y))
  }
  result
}

# P12, both genotypes and both sexes have equal roles in the laboratory
# comparisons. Only male samples have a matching pilot measurement.
test_panels <- function(libraries,code,lab,common,pilot) {
  batch <- 3L-as.integer(substr(code,2,2))
  columns <- list(ctrl=screen_pools(libraries,code,"adult","control"),
                  mut=screen_pools(libraries,code,"adult","mutant"),
                  early=screen_pools(libraries,code,"P12","control"),
                  early_mut=screen_pools(libraries,code,"P12","mutant"))
  panels <- list(all=lab,shared7=common,pilot=pilot[[batch]])
  result <- list()
  for (name in names(panels)) {
    grid <- panels[[name]]
    for (unit in if (name=="pilot") "male" else c("mean","female","male")) {
      tag <- data.frame(spec=name,assay=if (name=="pilot") "evoC_pilot_sites" else "evoC",
                        batch=batch,unit=unit,screen=code)
      k <- if (unit=="mean") 1:2 else match(unit,sexes)
      values <- vapply(columns,function(i) rowMeans(grid$means[,i[k],drop=FALSE]),numeric(length(grid$n)))
      if (name=="shared7") values <- cbind(values,grid$means[,seven])
      result[[length(result)+1L]] <- list(meta=tag,n=grid$n,values=values)
      if (name=="pilot") {
        tag$assay <- "WGBS"
        subset <- grid$means[,17:18]
        colnames(subset) <- c("ctrl","mut")
        result[[length(result)+1L]] <- list(meta=tag,n=grid$n,values=subset)
      }
    }
  }
  result
}
