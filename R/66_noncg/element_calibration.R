# Zone and genotype order used throughout the GST calibration.
# A row of the flattened matrix is one element, one zone and one genotype.
source("shared/formats.R")
calibration_main <- c("dmCG","dCAC")
calibration_depth <- c("ncg","nref","nCAC","nCTC","nCC","nCA")
calibration_DNA <- c(calibration_main,calibration_depth,"mCG","hCG","dhCG","CAC","CA","dCA","CTC","dCTC","dCC","CC")
calibration_histone <- c("ub","ac","me3","k36me2","k36me3","ring")
calibration_marks <- c("gst","ac","atac","ub","me3","k36me2","k36me3","ring")
calibration_zones <- c("core","flank")
calibration_groups <- c("ctrl","mut")
ordering <- c("core_ctrl","core_mut","flank_ctrl","flank_mut")
as_feature_matrix <- function(d,names) {
    column <- function(name) {
        values <- as.matrix(d[,paste(ordering,name,sep = "_"),with = FALSE])
        as.vector(t(values))
    }
    x <- do.call(cbind,lapply(names,column))
    colnames(x) <- names
    storage.mode(x) <- "double"
    x
}
by_element <- function(x) matrix(x,ncol = 4L,byrow = TRUE,dimnames = list(NULL,ordering))
# Log2 mutant/control within each region, then subtract flank from core.
density_contrast <- function(x) {
    if (is.null(dim(x))) return(log2(x[2]/x[1]) - log2(x[4]/x[3]))
    log2(x[,2]/x[,1]) - log2(x[,4]/x[,3])
}
