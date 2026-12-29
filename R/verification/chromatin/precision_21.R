# verification/chromatin/precision_21.R
# Additional storage check for 21c and 21h. Apply the same biological
# calculations with the two arithmetic choices of the earlier programs.
# This file only defines functions. Start at check_21_serialization.R.

# A short-row reduction in IEEE double, in sample order, versus the
# default R rowMeans() which can use an extended-precision accumulator.
sequential_mean <- function(x) {
  total <- x[,1L]
  if (ncol(x)>1L) for (column in 2:ncol(x)) total <- total + x[,column]
  total/ncol(x)
}

# Retain the exact R expressions from the primary sections. In a local
# copy only, use sequential means and optionally the original elementary
# log2 primitive. NumPy makes no assignments or reductions here.
ordered_arithmetic <- function(use_numpy) {
  scope <- new.env(parent=globalenv())
  source("21_variant/arm_effects.R",local=scope)
  source("21_variant/grid_windows.R",local=scope)
  scope$rowMeans <- sequential_mean
  if (use_numpy) {
    numpy <- reticulate::import("numpy",convert=FALSE)
    scope$log2 <- function(x) {
      y <- reticulate::py_to_r(numpy$log2(as.array(x)))
      if (is.null(dim(x))) as.numeric(y) else y
    }
  } else {
    scope$log2 <- base::log2
  }
  scope
}

# Retain every assay at full precision until the response is stored.
# Only acetylated and ubiquitinated H2A.Z differ between the two split
# definitions. 21c carries the second version in the number_ fields.
calculate_responses <- function(arithmetic,left,right,layout,grid) {
  fields <- arithmetic$arm_effects(left,right,layout$pools,layout$run,
                                  layout$early,layout$number)
  if (grid) fields <- c(fields,arithmetic$adult_share(left,right,layout$pools))
  as.data.table(lapply(fields,single_precision))
}

# Compare with the native R result. Retain both endpoints and the
# intermediate estimate after changing addition order alone. For this
# decomposition only, recalculate affected rows and a second row if
# necessary so each two-column sample group retains matrix dimensions.
compare_arithmetic <- function(ordinary,ordered,left,right,layout,grid) {
  key <- if (grid) c("chrom","start","arm_kb") else c("chrom","reference","center","id","band")
  changed <- list()
  for (field in names(ordered)) {
    native <- ordinary[[field]]
    other <- ordered[[field]]
    stopifnot(length(native)==length(other),identical(is.na(native),is.na(other)))
    different <- which(native!=other)
    if (length(different)) {
      records <- ordinary[different,..key]
      records[,row_id:=different]
      records[,quantity:=field]
      records[,R_native:=native[different]]
      records[,ordered_numpy:=other[different]]
      changed[[field]] <- records
    }
  }
  if (!length(changed)) return(NULL)
  differences <- rbindlist(changed)
  indices <- unique(c(differences$row_id,1:2))
  alternative <- calculate_responses(order_only,left[indices],right[indices],layout,grid)
  differences[,ordered_R:=alternative[[quantity[1L]]][match(row_id,indices)],by=quantity]
  differences[,change:=ordered_numpy-R_native]
  differences[,sign_changed:=sign(ordered_numpy)!=sign(R_native)]
  differences[,operation:=fcase(ordered_R==ordered_numpy,"sum order",
                 ordered_R==R_native,"log2",default="both")]
  differences[,row_id:=NULL]
  differences[]
}

# The 21c release was written by chromosome, then band, then reference
# set. Preserve the actual order and explicitly compare all five keys.
anchored <- function(chr,folder,layout) {
  blocks <- unlist(lapply(0:5,function(band) {
    lapply(c("lineage","atac","ub"),function(kind) readRDS(arm_file(folder,chr,kind,band)))
  }),recursive=FALSE)
  native <- rbindlist(blocks)
  rm(blocks)
  arms <- as.data.table(read_parquet(file.path(folder,paste0(chr,".parquet"))))
  keys <- c("chrom","reference","center","id","band")
  a <- which(arms$side=="L")
  b <- which(arms$side=="R")
  stopifnot(identical(arms[a,..keys],arms[b,..keys]))
  keep <- arms$ncg[a]>=3L & arms$ncg[b]>=3L & arms$ns[a]+arms$ns[b]==0L
  left <- arms[a[keep]]
  right <- arms[b[keep]]
  rm(arms)
  # The Parquet reader carries a table-level pandas index attribute.
  # rbindlist() reassembles split RDS blocks without that attribute.
  # Compare all key vectors in order, including the type of each column.
  stopifnot(nrow(native)==nrow(left))
  for (k in keys) {
    if (!identical(native[[k]],left[[k]])) {
      print(list(chr=chr,key_field=k,difference=all.equal(native[[k]],left[[k]])))
      stop("Different anchored key vector")
    }
  }
  fresh <- calculate_responses(order_and_log,left,right,layout,FALSE)
  changes <- compare_arithmetic(native,fresh,left,right,layout,FALSE)
  stopifnot(identical(names(native),c(keys,names(fresh))))
  list(frame=cbind(left[,..keys],fresh),changes=changes)
}

# Weight each DNA tile by its number of common dyads, retaining all
# zero counts in the denominator. All new counts and signals come
# from chapter 03b. Sum tiles from left to right in double precision.
load_tiles_21 <- function(chr,layout) {
  input <- readRDS(file.path("03_regions/tiles",paste0(chr,".rds")))
  dna_names <- as.vector(t(outer(layout$pools$sample_id,c("mc","hmc"),paste,sep="_")))
  histone_names <- c(layout$run$track,layout$early$track)
  stopifnot(all(input$chrom==chr),all(input$start==1000L*(seq_len(nrow(input))-1L)))
  dna <- as.matrix(input[,dna_names,drop=FALSE])
  dna[input$ncg==0L,] <- 0
  list(dna=dna*input$ncg,signal=as.matrix(input[,histone_names,drop=FALSE]),
       counts=as.matrix(input[,c("nref","ncg"),drop=FALSE]))
}
ordered_tiles <- function(matrix,index,width) {
  total <- matrix[index,,drop=FALSE]
  if (width>1L) for (j in seq_len(width-1L)) total <- total + matrix[index+j,,drop=FALSE]
  total
}
one_grid_arm <- function(tiles,index,width,frame,side) {
  count <- ordered_tiles(tiles$counts,index,width)
  for (name in c("nref","ncg")) stopifnot(all(count[,name]==frame[[paste0(name,"_",side)]]))
  dna <- ordered_tiles(tiles$dna,index,width)*100/count[,"ncg"]
  signal <- ordered_tiles(tiles$signal,index,width)/width
  x <- as.data.table(cbind(count,dna,signal))
  x[,gc:=frame[[paste0("gc_",side)]]]
  x[]
}

# 21h already established exact eligibility, sequence, PC1 and RNA
# fields. Reuse those R fields. Re-evaluate DNA and chromatin for every
# included pair at all ten widths. No original grid value is loaded.
fixed_width <- function(chr,folder,layout) {
  tiles <- load_tiles_21(chr,layout)
  pieces <- changes <- list()
  for (w in grid_widths) {
    key <- as.character(w)
    x <- readRDS(grid_file(folder,chr,w))
    setDT(x)
    stopifnot(all(x$chrom==chr),all(x$arm_kb==w),all(x$start%%(2000L*w)==0L),
              all(x$end-x$start==2000L*w),!anyDuplicated(x$start))
    index <- x$start%/%1000L+1L
    left <- one_grid_arm(tiles,index,w,x,"L")
    right <- one_grid_arm(tiles,index+w,w,x,"R")
    fresh <- calculate_responses(order_and_log,left,right,layout,TRUE)
    changes[[key]] <- compare_arithmetic(x,fresh,left,right,layout,TRUE)
    for (field in names(fresh)) set(x,j=field,value=fresh[[field]])
    pieces[[key]] <- x
  }
  list(frame=rbindlist(pieces,fill=TRUE),changes=rbindlist(changes))
}

# Use the original pandas/Arrow writer to reproduce file metadata.
# Text and key types are explicit. All response fields are float32.
# Replace the R NA bit pattern with an ordinary NaN solely in the writer
# copy to avoid a signaling-NaN warning during narrowing to float32.
encode_panel <- function(frame,grid,numbered,writer) {
  x <- select_split(copy(frame),numbered)
  text <- if (grid) "chrom" else c("chrom","reference")
  integer <- if (grid) c("arm_kb","start","end") else c("center","id","band")
  columns <- lapply(x,function(v) {
    if (!is.numeric(v)) return(v)
    if (anyNA(v)) v[is.na(v)] <- NaN
    as.array(v)
  })
  disk <- writer$encode(columns,as.list(text),as.list(integer))
  as.data.table(reticulate::py_to_r(disk))
}
