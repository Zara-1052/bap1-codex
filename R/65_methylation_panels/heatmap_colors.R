# 65_methylation_panels/heatmap_colors.R
# The 100-color palette uses a straight line on either side of white.
# Write both weights to avoid platform-dependent green truncation
# for the color at position 78.
heatmap_colors <- function() {
  rgb_values <- t(col2rgb(c("#4575B4","white","#D73027")))/255
  position <- 2*seq.int(0,1,length.out=100L)
  segment <- 1L+(position>=1)
  weight <- position-segment+1
  colors <- rgb_values[segment,]*(1-weight)+rgb_values[segment+1L,]*weight
  rgb(colors*255,maxColorValue=255)
}
state_colors <- setNames(c("#E41A1C","#756BB1","#984EA3","#4DAF4A","#377EB8","#FF7F00","#999999"),state_order)
direction_colors <- c("MeCP2 Up"="#D73027","MeCP2 Down"="#4575B4")
