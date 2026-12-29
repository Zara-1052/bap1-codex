# 34_regional/gene_interaction.R
# A common direction for every extreme-group comparison. The first
# letter indicates the H3K36 group, the second the H2AK119ub change.
gene_corners <- function(k,u,nq) {
    list(HH = k == nq & u == nq,HL = k == nq & u == 1L,LH = k == 1L & u == nq,LL = k == 1L & u == 1L)
}
# Collect a high-minus-low H2AK119ub comparison within each level of
# H3K36, then fit the difference across the biological libraries.
gene_effect <- function(x,labels,corners) {
    stopifnot(all(is.finite(x)),all(vapply(corners,sum,0) > 0),
              ncol(x) == nrow(labels))
    means <- lapply(corners,function(use) colMeans(x[use, ,drop = FALSE]))
    high <- means$HH - means$HL
    low <- means$LH - means$LL
    interaction <- high - low
    ctrl <- labels$condition == "ctrl"
    stopifnot(sum(ctrl) == sum(!ctrl))
    change <- function(y) mean(y[!ctrl]) - mean(y[ctrl])
    fit <- regional_model(interaction,labels)
    stopifnot(abs(change(interaction) - fit$contrast) < 1e-7)
    setnames(fit,"contrast","interaction")
    list(test = data.table(U_shift_high_K = change(high),U_shift_low_K = change(low),fit),
         libraries = data.table(sample = labels$track,group = labels$condition,sex = labels$sex,high,low,interaction))
}
