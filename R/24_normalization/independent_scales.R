# 24_normalization/independent_scales.R
# Date or submission-pair contrasts from the independent sorted recount.
source("24_normalization/anchors_for_scaling.R")
by_unit <- function(lib,values) {
  units <- sort(unique(lib$unit),method="radix")
  setNames(vapply(units,function(u) {
    i <- lib$unit==u
    mean(values[i & lib$genotype=="mut"])-mean(values[i & lib$genotype=="ctrl"])
  },numeric(1L)),units)
}

recount_matrix <- function(root,lib,field) {
  values <- lapply(lib$run,function(id) {
    input <- readRDS(file.path(root,"independent/counts",paste0(id,".rds")))
    unlist(lapply(input$counts,"[[",field),use.names=FALSE)
  })
  do.call(cbind,setNames(values,lib$name))
}

# Reproduce a float32 multiplication of independently counted readable
# fractions. The other route averages the saved decimal 1 kb fractions.
direct_background <- function(matrix,grid,coverage=NULL) {
  rf <- grid$kb100$rf
  weights <- list(territory=float32(rf*100000))
  if (!is.null(coverage)) weights$IgG1 <- coverage$IgG1_area
  result <- list()
  for (key in names(weights)) {
    shape <- weights[[key]]
    if (key=="territory") {
      # The independent reviewer multiplied and normalized an array
      # of single-precision fractions. Preserve the float32 percentile,
      # reduction tree and division on this denominator only.
      np <- reticulate::import("numpy",convert=FALSE)
      single <- function(x) np$asarray(x,dtype="float32")
      floor <- as.numeric(reticulate::py_to_r(np$quantile(single(shape[rf>=.5]),.05)))
      keep <- rf>=.5 & shape>floor
      reference <- single(shape[keep])
      expected <- array_from_file(np$divide(reference,np$sum(reference)))
    } else {
      keep <- rf>=.5 & shape>quantile(shape[rf>=.5],.05)
      expected <- shape[keep]/sum(shape[keep])
    }
    rates <- sweep(matrix[keep,,drop=FALSE],2L,colSums(matrix),"/")
    ratio <- rates/expected
    for (q in c(.005,.01,.05))
      result[[paste0("M8_",key,"_q",q)]] <- -log2(apply(ratio,2L,quantile,probs=q,names=FALSE))
  }
  result
}

# The two source tables store the implied per-library scaling factor
# either with or without the input adjustment for the fly-to-mouse ratio.
calibrated <- function(lib,reference) {
  samples <- reference[match(lib$name,title)]
  inputs <- reference[mark=="input"]
  paired_input <- inputs[match(samples$cell,cell)]
  stopifnot(all(samples$input_gsm==paired_input$gsm),all(lib$N>0))
  list(truth_rx_with_input=log2(lib$N*1e6*paired_input$fly_only/(as.numeric(samples$fly_only)*paired_input$mouse_only)),
       truth_fly_only=log2(lib$N*1e6/samples$fly_only),
       truth_rx_table_factor=log2(lib$N*samples$rx_factor))
}

