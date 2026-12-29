# From research/R in mariner_env run   Rscript verification/rna/check_60rs.R
source("verification/rna/check_table.R")
source("60_composition/mixture_inputs.R")
out <- "60_composition/tables"
reference <- "../investigations/composition/results"
spatial <- reticulate::import("scipy.spatial",convert = FALSE)
checks <- list()
for (kind in c("sum","mod")) {
  old <- function(key) read.delim(file.path(reference,paste0(key,"_",kind,".tsv")))
  new <- function(key) read.delim(file.path(out,paste0(key,"_",kind,".tsv")))
  add <- function(key,data,fields) {
    current <- new(key)
    label <- paste(kind,key)
    checks[[label]] <<- compare_sheet(current[names(data)],data,label,fields,atol = 1e-9,rtol = 1e-9,
                                     signed = c("lo","hi","delta","flank","center"))
  }
  add("granule_fit",old("granule_fit"),"spec")
  d <- subset(old("reference_targets"),half == "pooled")
  ref <- sapply(atac_targets,function(key) {
    x <- d[d$panel == key, ]
    x$calibrated[match(cell_types,x$type)]
  })
  space <- ref[,1:2]-ref[,3:4]
  add("plot_classes",data.frame(cell = cell_types,low = ref[,1],high = ref[,3],center = space[,1],
      flank = space[,2]),"cell")
  changes <- do.call(rbind,lapply(1:12,function(i) {
    data.frame(from = cell_types[i],to = cell_types,center = space[,1]-space[i,1],flank = space[,2]-space[i,2])
  }))
  add("plot_vertices",changes,c("from","to"))
  hull <- spatial$ConvexHull(as.matrix(changes[c("center","flank")]))
  indices <- array_from_file(hull$vertices)+1L
  # Compare hull vertices without assigning meaning to the starting
  # vertex or orientation of each polygon.
  for (scale in c(1,.5,.1)) {
    observed <- new("plot_outline")
    observed <- observed[observed$exchange == scale,c("center","flank")]
    expected <- changes[indices,c("center","flank")]*scale
    sort_xy <- function(z) z[order(z$center,z$flank), ]
    tag <- paste(kind,"hull",scale)
    checks[[tag]] <- compare_sheet(sort_xy(observed),sort_xy(expected),tag)
  }
  lab <- old("lab_targets")
  actual <- lab[match(atac_targets,lab$panel), ]
  x <- as.matrix(actual[pool_labels])
  contrast <- t(x[1:2, ]-x[3:4, ])
  pairs <- contrast[5:8, ]-contrast[1:4, ]
  add("plot_pairs",data.frame(pair = 1:4,center = pairs[,1],flank = pairs[,2]),"pair")
  masses <- old("granule_fit")
  labels <- c("all_tiles","primary")
  mass <- do.call(rbind,lapply(1:2,function(i) {
    d <- masses[masses$spec == labels[i], ]
    data.frame(spec = labels[i],pool = pool_labels,value = as.numeric(d[pool_labels]),
      pair = rep(1:4,2),condition = rep(c("Control","Mutant"),each = 4),x = rep(0:1,each = 4)+3*(i-1),
      mean = rep(c(d$control,d$mutant),each = 4),delta = d$delta)
  }))
  add("plot_mass",mass,c("pool","spec"))
  predicted <- old("mixture_predictions")
  responses <- do.call(rbind,lapply(c("observed",labels),function(name) {
    d <- if (name == "observed") actual else predicted[predicted$spec == name, ]
    x <- d[match(atac_targets,d$panel),c("panel","delta","lo","hi")]
    data.frame(x,spec = name,x = 0:3+.22*(match(name,c("observed",labels))-2))
  }))
  add("plot_responses",responses,c("panel","spec"))
}
write_checks(do.call(rbind,checks),"verification/rna/60rs.tsv")
