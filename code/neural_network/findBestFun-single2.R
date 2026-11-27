# Load necessary libraries
library(ggplot2)
library(dplyr)
library(tidyr)

# First program in the series
# Optimizes parameters p1, p2, and p3 for each OTU, these will be used to calculate the stress value for each plot
# Saves the results to a CSV file

# Enter the name of the OTU file you wish to analyze
soils <- c("A", "B", "C")
taxa <- c("order", "class")
#soils <- "A"
#taxa <- "order"
for (soil in soils) {
  for(taxon in taxa) {
    rm(list=setdiff(ls(), c("soil", "taxon", "taxa", "soils")))
    the_file <- paste0(taxon, "_", soil, "_table.csv")
    
    otu_data <- read.table(the_file, header = FALSE, sep = "\t", row.names = 1)
    watering_data <- read.table("watering.tsv", header = TRUE, sep = "\t", row.names = 1)
    
    # define the name of the resulting optimized param file using the name of the OTU file as a base
    param_file <- paste0("param_", the_file)
    
    otu_data <- na.omit(otu_data)

    # Transpose the datasets to have pots as rows and merge
    watering_data <- as.data.frame(t(watering_data))
    # lines of watering_data are pot_id
    watering_data$pot_id <- rownames(watering_data)
    otu_data <- as.data.frame(t(otu_data))
    # Combine the datasets based 
    combined_data <- cbind(watering_data, otu_data)  # Exclude pot_id from otu_data if it's the first column
    # Initialize a list to hold the OTU models
    otu_models <- list()
    
    otu_start_column <- ncol(watering_data) +1
    # Get the names of the OTU columns
    otu_columns <- colnames(combined_data)[otu_start_column:ncol(combined_data)]  
    watering_program <- watering_data
    # normalize otu_data
    otu_data_norm <- otu_data
    #otu_data_norm[, 1:ncol(otu_data_norm)] <- otu_data_norm[, 1:ncol(otu_data_norm)] / rowSums(otu_data_norm[, 1:ncol(otu_data_norm)])
    #otu_data_norm[1,1]
    
    otu_data_norm <- otu_data_norm / colSums(otu_data_norm)
    
    water_stress2 <- function(p3,p2, p1) {
      #initialize the stress value vector
      base_stress <- p3
      bstress <- p2 / 30
      correction_factor <- p1 / 4
      s_value <- numeric(nrow(watering_program))
      for (i in 1:nrow(watering_program)) {
        # for each non-watering day, calculate a stress value
        new_stress_value <- 0
        actual_stress <- 0
        previous_stress <- 0
        for (j in 1:ncol(watering_program)) {
          if (watering_program[i, j] == 0) {
            # this is a non-watering day; stress value is to be increased
            if(previous_stress <= 0){
              previous_stress <- 0
            }
            actual_stress <- base_stress + (previous_stress * correction_factor) - ((ncol(watering_program) - j)*bstress)
            previous_stress <- actual_stress
            new_stress_value <- new_stress_value + actual_stress
          } else {
            # this is a watering day; stress ends
            previous_stress <- 0
            actual_stress <-  - (ncol(watering_program) - j)*bstress
            new_stress_value <- new_stress_value + actual_stress
          }
        }
        s_value[i] <-  new_stress_value
      }
      return(s_value)
    }
    
    # subroutine to calculate OTU models scores
    evaluate_correlation <- function(sval) {
      watering_program$stress_value <-  sval
      # define correlation array
      corr_v <- numeric()
      for (otu_column in otu_columns) {
        # create a new dataframe with the stress_value and the OTU abundance
        eval_data <- data.frame(stress_value = sval, otu_abundance = otu_data_norm[, otu_column])
        # calculate correlation between stress_value and otu_abundance
        corr_v[otu_column] <- cor(eval_data$stress_value, eval_data$otu_abundance)
      }
      #return the correlation array
      return(corr_v)
    }
    
    
# calculation loop: Evaluate the correlation between stress_value and OTU abundance for each random value

    param1<-10
    param2<-45
    param3<-10
    # create matrix to store the arrays of correlation values    
    correlation_values = matrix(0, nrow = 10+((param1+1) * (param2+1) * (param3+1)), ncol = (length(otu_columns) +4))
    count=0
    for (z in 0:param3) {
      for (y in 0:param1) {
        for (x in 0:param2) {
          count <- count +1
          valx <- (x + (y *param2) + z*param2*param1)
          
          px1 = y*3
          px2 = (x-15)*2 # -30 to 60
          px3 = z*20+1
          s_value2 <- water_stress2(px3, px2, px1)
          
          stress <- abs(evaluate_correlation(s_value2))
          # sum stress values
          sum_stress <- sum(stress)
          #store the array of correlation values for each random value from evaluate_correlation function
          correlation_values[count,] <- c(px1, px2, px3, valx, stress)
          
        }
      }
    }
    
    # Part 5: Print correlation values for each otu column
    resmat <- tibble()
    
    # loop for each otu column
    for (i in 5:ncol(correlation_values)) {
      # get the max value comparing all rows for the given otu column
      max_value <- which.max(correlation_values[,i])
      max_value2 <- correlation_values[max_value,i]
      namex <- otu_columns[(i-4)]
      p1 <- correlation_values[max_value,1]
      p2 <- correlation_values[max_value,2]
      p3 <- correlation_values[max_value,3]
      valx <- correlation_values[max_value,4]
      print(paste(i, p1,p2,p3,valx, max_value2, namex))
      # store the results in a tibble
      resmat <- rbind(resmat, tibble(otu = namex, p1 = p1, p2 = p2, p3 = p3, valx = valx, corr = max_value2))
    }
    # save resmat in a csv file
    write.csv(resmat, file = param_file, row.names = FALSE)
    rec <- read.csv("rec.csv")
    rec <- rbind(rec, paste(soil, param1, param2, param3, sum(resmat$corr), sep=","))
    write.csv(rec, file = "rec.csv", row.names = FALSE)
  }

}


