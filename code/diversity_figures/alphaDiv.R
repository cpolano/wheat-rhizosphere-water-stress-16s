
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



addSmallLegend <- function(myPlot, pointSize = 0.5, textSize = 3, spaceLegend = 0.1) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.title = element_text(size = textSize), 
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

rxlist <- data.frame()

for (taxon in taxa) {
  for( i in 1:3) {
    soil = soils[i]
    #rm(list=setdiff(ls(), c("soil", "taxon", "taxa", "soils", "sub_plot", "allotutable")))
    the_file <- paste0(taxon, "_", soil, "_table.csv")
    myotu <- read.table(the_file, header = FALSE, sep = "\t", row.names = 1)
    otu <- na.omit(myotu)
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
    rx <- estimate_richness(ps.rarefied, split = TRUE)
    labsoil <- rep(paste(soil,taxon, sep="_"), nrow(rx))
    rx1 <- rx$Shannon
    rx1 <- cbind(as.numeric(rx1), labsoil)
    rxlist <- rbind(rxlist, rx1 )
  } 
  
}
png("alphaDiv.png", width = 800, height = 400)
par(mfrow=c(1,2))
boxplot(as.numeric((rxlist[rxlist$labsoil=="A_order",1])), as.numeric((rxlist[rxlist$labsoil=="B_order",1])), as.numeric((rxlist[rxlist$labsoil=="C_order",1])), col = c("red", "blue", "green"), xlab = "Soil_order", names=c("A", "B", "C"))
boxplot(as.numeric((rxlist[rxlist$labsoil=="A_class",1])), as.numeric((rxlist[rxlist$labsoil=="B_class",1])), as.numeric((rxlist[rxlist$labsoil=="C_class",1])), col = c("red", "blue", "green"), xlab = "Soil_class" , names=c("A", "B", "C"))       
dev.off()
