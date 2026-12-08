lorenzCurve_mod <- function (samples, list) 
{
  lorenz <- data.frame()
  i <- 1
  for (i in 1:length(samples)) {
    sample <- samples[i]
    file <- list[[sample]]
    lc <- ineq::Lc(file$frequencyCount)
    lcdf <- data.frame(L = lc$L, p = lc$p)
    lcdf$sample <- rep(sample, nrow(lcdf))
    lorenz <- rbind(lcdf, lorenz)
  }
  getPalette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, 
                                                                     "Set1"))
  plot <- ggplot2::ggplot(lorenz, aes_string(x = "p", y = "L", 
                                             color = "sample")) + geom_line(size = 1) + 
    theme_classic() + theme(text = element_text(size = 30)) + 
    scale_color_manual(values = getPalette(length(samples) + 
                                             1)) + 
    scale_y_continuous(expand = c(0, 0)) + 
    scale_x_continuous(expand = c(0, 0)) + 
    geom_abline(intercept = 0, slope = 1, color = "grey",
                linetype = 2) + 
    coord_fixed() + labs(x = "Cumulative percentage of unique sequences",
                         y = "Cumulative percentage of reads", color = "") + theme(axis.text.x = element_text(colour = "black"),
                                                                                   axis.text.y = element_text(colour = "black"))
  return(plot)
}
