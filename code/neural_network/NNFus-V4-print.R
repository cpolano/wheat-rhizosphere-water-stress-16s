# script to plot the results of previous analisys arranging into figures
library(gridExtra)
library(ggplot2)
#superplot <- readRDS("superplot.rData")
superplot <- readRDS("superplot_ord.rData")
# select the plots to be displayed as page number of either of the two above files
# selection is manual after evaluation of all plots

plotlist <- c(58,93,77,42,43,53,40,56,67)

# display the plots

png("figureNN_plots.png")
do.call(grid.arrange,superplot[plotlist])
dev.off()

