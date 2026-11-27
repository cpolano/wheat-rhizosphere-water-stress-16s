
# This R script installs and loads the necessary packages for the analysis of the data
newpack <- function(px) {

  load_package <- function(p) {
    if (!requireNamespace(p, quietly = TRUE)) {
      ifelse(p %in% px, 
             install.packages(p, repos = "http://cran.us.r-project.org/"), 
             BiocManager::install(p))
    }
    library(p, character.only = TRUE, quietly = TRUE)
  }
  invisible(lapply(c(px), load_package))
}

  p1 <- c("tidyverse", "vegan", "BiocManager")
  p2 <- c("phyloseq", "ANCOMBC", "DESeq2", "ComplexHeatmap")
  p3 <- c("ggpubr")

newpack(p3)

# Load necessary libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(vegan)
library(phyloseq)
library(stringr)
library(ggpubr)


soils <- c("A", "B", "C")
taxa <- c("order", "class")
# open file for print

plotList1 <- list()
plotList2 <- list()

addSmallLegend <- function(myPlot, pointSize = 0.5, textSize = 3, spaceLegend = 0.1) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.title = element_text(size = textSize), 
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}


for (taxon in taxa) {
  allotutable <- data.frame()
  for( i in 1:3) {
    soil = soils[i]
    #rm(list=setdiff(ls(), c("soil", "taxon", "taxa", "soils", "sub_plot", "allotutable")))
    the_file <- paste0(taxon, "_", soil, "_table.csv")
    myotu <- read.table(the_file, header = FALSE, sep = "\t", row.names = 1)
    otu <- na.omit(myotu)
    allotutable <- rbind(allotutable, otu)
    OTU = otu_table(as.matrix(otu), taxa_are_rows = TRUE)
    NUMBERS = c(1:31)
    lab=c(1:31)
    lab[1]="00"
    for(i in 3:32) {
      lab[i-1] = paste(LETTERS[(as.integer(i/3))], (i +1 - as.integer(i/3)*3), sep="")
      
    }
    metadata = sample_data(data.frame(
      Head = paste("A", NUMBERS),
      Stress = lab,
      Colors = str_sub(lab,1,1),
      stringsAsFactors=FALSE,
      row.names = colnames(otu)
    ))
    
    SAMPLE <- sample_data(metadata)
    
    # Create phyloseq object
    ps <- phyloseq(OTU, sample_data(metadata))
    ps.rarefied = rarefy_even_depth(ps, rngseed=11, sample.size=110, replace=F)
    dist = phyloseq::distance(ps.rarefied, method="bray", na.rm=T)
    
    ordination = ordinate(ps.rarefied, method="PCoA", distance=dist)
    #
    # add plot_ordination to list
    plotting1 <- plot_ordination(ps.rarefied, ordination, color="Colors", label = "Stress") + 
      theme_classic() +
      theme(strip.background = element_blank()) +
      ggtitle(paste("taxon: ", taxon, " _ soil: ", soil) )
    plotting2 <- plot_ordination(ps.rarefied, ordination, color="Colors", label = "Stress") + 
      theme_classic() +
      theme(strip.background = element_blank()) +
      geom_line(aes(group=Colors), color="tomato", linetype="dotted") +
      ggtitle(paste("taxon: ", taxon, " _ soil: ", soil) )
    
    plotting1 <- addSmallLegend(plotting1)
    
    # store plotting in plotList
    plotList1[[paste(taxon, soil)]] <- plotting1
    plotList2[[paste(taxon, soil)]] <- plotting2
  }
}


# print all plots in plotList using ggarrange
pdf_file <- "outv.png"
png(pdf_file)

print(ggarrange(plotList1[[1]], plotList1[[2]], plotList1[[3]], plotList1[[4]], plotList1[[5]], plotList1[[6]], ncol=2, nrow=3))
#print(ggarrange(plotList2[[1]], plotList2[[2]], plotList2[[3]], plotList2[[4]], plotList2[[5]], plotList2[[6]], ncol=2, nrow=3))

dev.off()
 
