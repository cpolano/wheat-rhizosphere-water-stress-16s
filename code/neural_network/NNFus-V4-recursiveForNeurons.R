# Version 4a
# recursive search of best neurons for the neural network


# Load required library
library(neuralnet)
library(ggplot2)

#neurons =15
#neurons2 =15
# Set neuron configurations to test
hidden_neurons <- c(4, 5, 6, 7, 8, 9, 10, 15)
wFile = "watering.tsv"
train_prop <- 0.95  # Define the proportion of data to be used for training

par3 = 1
par2 = 1
par1 = 1

# Load the watering data
watering <- read.table(wFile, header = TRUE, row.names = 1, sep = "\t")
watering <- watering[,-1]  # Remove the first column, A00

# A) Add the letter "D" to the row names of watering.tsv
rownames(watering) <- paste0("D", rownames(watering))
# Load the climate data
climate <- read.table("climate.tsv", header = TRUE, sep = "\t")

# Function to calculate stress with climate data
calculate_stress <- function(watering_row, climate_row) {
  stress <- 0
  stress_values <- numeric(length(watering_row))
  
  for (i in seq_along(watering_row)) {
    # Calculate stress based on watering and climate data
    if (watering_row[i] == 1) {
      stress <- 0  # Restoration
    } else {
      # Calculate stress based on temperature and relative humidity
      #stress <- stress + 1 + climate_row[i, "TEMP"] * 0.1 - climate_row[i, "RH"] * 0.05  # Increase stress
      stress <- stress +1
          }
    stress_values[i] <- stress
  }
  
  # Normalize stress values between 0 and 1
  stress_values <- stress_values / max(stress_values)
  
  return(stress_values)
}
#funcion to set neural network
calculate_nn <- function(data_matrix, neu1, neu2, n_otus, n_predictors, i) {
  # prepare the predictors and the response from the data matrix
  # the predictors are the first 36 columns, either watering or stress
  dpredictors <- data_matrix[,1:n_predictors]
  dresponse <- (data_matrix[,(n_predictors + 1):(n_otus + n_predictors)])
  formula_base <- paste(colnames(dresponse), collapse = " + ")
  formula_nn <- as.formula(paste(formula_base, "~."))
  ndata_matrix= cbind(dresponse, dpredictors)
  ndmatrix = as.data.frame(ndata_matrix)
  
  m2 <- neuralnet(formula_nn, data = ndata_matrix, hidden = c(neu1,neu2), linear.output = FALSE)
  return(m2)
}
#function to calculate scores
calculate_scores <- function(m2, data_matrix, hidden_neurons, n_otus, n_predictors, i) {
  # prepare the predictors and the response from the data matrix
  # the predictors are the first 36 columns, either watering or stress
  dpredictors <- data_matrix[,1:n_predictors]
  dresponse <- (data_matrix[,(n_predictors + 1):(n_otus + n_predictors)])
  formula_base <- paste(colnames(dresponse), collapse = " + ")
  formula_nn <- as.formula(paste(formula_base, "~."))
  ndata_matrix= cbind(dresponse, dpredictors)
  ndmatrix = as.data.frame(ndata_matrix)
  
  predictions = try(predict(m2, ndata_matrix))
  if(length(class(predictions)) == 1) {
    if(class(predictions) == "try-error") {
      print("here skipped for error ------------------------!!")
      return(c(NA, NA, NA, NA))
    }
  }
  
  #calculate mse
  mse <- mean((dresponse - predictions)^2)/n_otus  # da controllare
  
  #calculate sd for each column of dresponse
  sd_dresponse = apply(dresponse, 2, sd)
  #calculate the mean of the sd of the dresponse
  mean_sd_dresponse = mean(sd_dresponse)
  #calculate sd for each column of predictions
  sd_predictions = apply(predictions, 2, sd)
  #calculate the mean of the sd of the predictions
  mean_sd_predictions = mean(sd_predictions)
  # return predictions
  # prepare list to return, including predictions, sd of dresponse, mean of sd of dresponse, sd of predictions, mean of sd of predictions
  return(c(predictions, mse, mean_sd_dresponse, mean_sd_predictions))
}
plotPredictions2 <- function(mypredictions1, mydresponse1, titolo) {
  plottings <- list()
  #regression_models <- list()
  for(xx in 1:ncol(mypredictions1)) {
    plot_data <- data.frame(predictions = mydresponse1[,xx], responses = mypredictions1[,xx])
    regression_model <- lm(predictions ~ responses, data = plot_data)
    if(is.na(regression_model$coefficients[2])) {
      next
    }
    xcorr <- round(cor(plot_data$responses, plot_data$predictions),3)
    xpVal = round(summary(regression_model)$coefficients[2, 4], 5)
    mae <- round(mean(abs(plot_data$predictions - plot_data$responses)),5)
    
    if(xpVal > 0.1 || xpVal == "NaN") {
      next
    }
    p <- ggplot(plot_data, aes(x = predictions, y = responses)) + 
      geom_point(color="gray") +
      geom_smooth(method = "lm", se = FALSE, color = "red") +
      labs(title = paste(titolo, colnames(mydresponse1)[xx],"\n corr:", xcorr, " regr pVal:", xpVal, " mae: ", mae)) +
      geom_text(aes(label=rownames(mydresponse1), )) +
      scale_y_continuous(labels = scales::scientific) +
      theme_minimal() + theme(text = element_text(size = 10))
    #plottings <- append(plottings, list(p))
    plot_name = paste("soil ", letter, " " , colnames(mydresponse1)[xx], " pVal ", xpVal, sep="")
    plottings[[plot_name]] <- p
  }
  return(plottings)
}
calculate_stress2 <- function(watering_row, climate_row) {
  stress <- 0
  previous_stress <- 0
  base_stress <- 1 #p3
  bstress <- 1 # p2 / 30
  correction_factor <- 1 #p1 / 4
  actual_stress <- 0
  stress_values <- numeric(length(watering_row))
  
  for (i in seq_along(watering_row)) {
    if (watering_row[i] == 0)  {
      # this is a non-watering day; stress value is to be increased
      if(previous_stress <= 0){
        previous_stress <- 0
      }
      actual_stress <- base_stress + (previous_stress * correction_factor) - ((length(watering_row) - i)*bstress)
      #actual_stress <- actual_stress + climate_row[i, "TEMP"] * 0.1
      previous_stress <- actual_stress
    } else {
      # this is a watering day; stress ends
      previous_stress <- 0
      actual_stress <-  - (length(watering_row) - i)*bstress
    }
    stress_values[i] <- actual_stress
  }
  
  # Normalize stress values between 0 and 1
  #stress_values <- stress_values / max(stress_values)
  
  return(stress_values)
}

# settings da rivedere
# Set neuron configurations to test and the number of predictors
hidden_neurons <- c(4, 5, 6, 7, 8, 9, 10, 15)
n_predictors = dim(watering)[1]
#search_neuron_num_res <- matrix(NA, 1, 8)
search_neuron_num_res <- data.frame(matrix( vector(), 0, 10, dimnames=list(c(), c("soil", "taxon", "watering_stress", "train_test", "neurons1", "neurons2", "n_otus", "mse", "mean_sd_dresponse", "mean_sd_predictions"))), stringsAsFactors=F)
colnames(search_neuron_num_res)=c("soil", "taxon", "watering_stress", "train_test", "neurons1", "neurons2", "n_otus", "mse", "mean_sd_dresponse", "mean_sd_predictions")


for (neurons in hidden_neurons) {
  for (neurons2 in hidden_neurons) {
    for (taxon in c("order", "class")) {
      for (letter in c("A", "B", "C")) {
        print (paste("Processing", neurons, neurons2, taxon, letter))
    
        inFile <- paste(taxon, "_", letter, "_table", ".csv", sep="")
        # Load the OTU data
        otu_orig <- read.table(inFile, header = TRUE, row.names = 1, sep = "\t")
        otu <- na.omit(otu_orig)
        
        otu <- otu[,-1]  # Remove the first column, A00
        rownames(otu) <- make.names(rownames(otu))
        colnames(otu) <- colnames(watering)
     
        # divide each element of otu by the sum of all elements in the same column
        otu <- otu / colSums(otu)
        
        train_size <- round(ncol(watering) * train_prop)  # Determine the number of rows for training
        
        # Transpose the data
        watering_transposed <- t(watering)
        otu_transposed <- t(otu)
        n_otus=dim(otu_transposed)[2]
        # Randomly shuffle the data indices
        indices <- sample(nrow(watering_transposed), nrow(watering_transposed))
        
        # Calculate stress values with climate data
        #waterstress <- t(apply(watering_transposed, 1, calculate_stress, climate_row = climate))
        
        waterstress <- t(apply(watering_transposed, 1, calculate_stress2, climate_row = climate))
        colnames(waterstress) <- colnames(watering_transposed)
        
        # Split the data into training and test sets
        waterstress_train <- waterstress[indices[1:train_size], ]
        waterstress_test <- waterstress[indices[(train_size + 1):nrow(watering_transposed)], ]
        
        # Split the data into training and test sets
        watering_train <- watering_transposed[indices[1:train_size], ]
        otu_train <- otu_transposed[indices[1:train_size], ]
        #watering_test <- watering_transposed[indices[(train_size + 1):nrow(watering_transposed)], ]
        #otu_test <- otu_transposed[indices[(train_size + 1):nrow(otu_transposed)], ]
        
        #watering_train <- watering_transposed
        #otu_train <- otu_transposed
        
     
        for (i in c(2,1)) {
          # Prepare data matrix
          if(i ==1) {
            data_matrix_train <- cbind(watering_train, otu_train)
            #data_matrix_test <- cbind(watering_test, otu_test)
          lx="watering"
          } else {
            data_matrix_train <- cbind(waterstress_train, otu_train)
            #data_matrix_test <- cbind(waterstress_test, otu_test)
            lx="stress"
          }
          data_matrix = data_matrix_train
          m1 <- calculate_nn(data_matrix, neurons, neurons2, n_otus, n_predictors, i)
          #call the function to calculate the neural network for training
          train_list = calculate_scores(m1,data_matrix, neurons, n_otus, n_predictors, i)
          # 
          # put all value in a single summary table
          res_iter = c(letter, taxon, lx, "train", neurons, neurons2, n_otus, train_list[[2]], train_list[[3]], train_list[[4]])
          xlab <- colnames(search_neuron_num_res)
          search_neuron_num_res <- rbind(search_neuron_num_res, res_iter)
          colnames(search_neuron_num_res) <- xlab
          #print (search_neuron_num_res)
          
        }
      }
    } 
  }
}
write.table(search_neuron_num_res, file = "NN_search_neuron_num_res.tsv", sep = "\t", quote = FALSE, row.names = TRUE)
