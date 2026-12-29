# 63_chromatin_identity/locus_windows.R
# Coordinates are zero-based half-open on mm10. The Bap1 core spans
# exons 6–12 of ENSMUST00000022458. The shared Phf7 promoter is part
# of flank A and omitted from flank B. The marker backgrounds keep
# both sides separate until counts have been accumulated.
locus_windows <- data.frame(
  region=c("core","Ldist","prom","R","atoh1_in","atoh1_bg","atoh1_bg","ins_in","ins_bg","ins_bg"),
  chrom=rep(c("chr14","chr6","chr8"),c(4L,3L,3L)),
  start=c(31254032L,31243400L,31249000L,31257400L,64725000L,63725000L,64735000L,
          49660000L,47660000L,49835000L),
  end=c(31256791L,31249000L,31253400L,31267400L,64735000L,64725000L,65735000L,
        49835000L,49660000L,51835000L))
locus_order <- unique(locus_windows$region)
locus_sums <- function(x) setNames(vapply(locus_order,function(name)
  sum(x[locus_windows$region==name]),0),locus_order)
