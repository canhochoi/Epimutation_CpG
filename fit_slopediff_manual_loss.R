# Load necessary libraries
library(stats)

# Step 2: Define the custom loss function
custom_loss <- function(para, met_tab) {
  # Extract parameters
  
  slope1 <- para[1]
 
  slope2 <- para[2]
  clusters <- para[3:length(para)]
  # Calculate predictions for each cluster
  y_pred1 <- slope1 * met_tab$meth[clusters == 1]
  y_pred2 <- slope2 * met_tab$meth[clusters == 1]
  
  # Calculate residuals for each cluster
  residuals1 <- met_tab$unmeth[clusters == 1] - y_pred1
  residuals2 <- met_tab$unmeth[clusters == 1] - y_pred2
  
  # Calculate the sum of squared residuals
  ssr <- sum(residuals1^2) + sum(residuals2^2)
  
  # Add a large penalty if the slope difference is >= 1
  slope_difference <- abs(slope1 - slope2)
  penalty <- ifelse(slope_difference >= 1, 1e3 * (slope_difference - 1)^2, 0)
  
  return(ssr + penalty)
}


create_custom_loss <- function(met_tab, clusters) {
  function(para){
  # Extract parameters
  
  slope1 <- para[1]
  
  slope2 <- para[2]
  # Calculate predictions for each cluster
  y_pred1 <- slope1 * met_tab$meth[clusters == 1]
  y_pred2 <- slope2 * met_tab$meth[clusters == 2]
  
  # Calculate residuals for each cluster
  residuals1 <- met_tab$unmeth[clusters == 1] - y_pred1
  residuals2 <- met_tab$unmeth[clusters == 2] - y_pred2
  
  # Calculate the sum of squared residuals
  ssr <- sum(residuals1^2) + sum(residuals2^2)
  
  # Add a large penalty if the slope difference is >= 1
  slope_difference <- abs(slope1 - slope2)
  penalty <- ifelse(slope_difference >= 1, 1e3 * (slope_difference - 1)^2, 0)
  
  return(ssr + penalty)
  }
}


create_custom_loss_2 <- function(met_tab) {
  function(para){
    # Extract parameters
    
    slope1 <- para[1]
    
    slope2 <- para[2]
    clusters <- para[3:length(para)]
    # Calculate predictions for each cluster
    y_pred1 <- slope1 * met_tab$meth[abs(clusters - 1) <= 0.1]
    y_pred2 <- slope2 * met_tab$meth[abs(clusters - 2) <= 0.1]
    
    # Calculate residuals for each cluster
    residuals1 <- met_tab$unmeth[abs(clusters - 1) <= 0.1] - y_pred1
    residuals2 <- met_tab$unmeth[abs(clusters - 2) <= 0.1] - y_pred2
    
    # Calculate the sum of squared residuals
    ssr <- sum(residuals1^2) + sum(residuals2^2)
    
    # Add a large penalty if the slope difference is >= 1
    slope_difference <- abs(slope1 - slope2)
    penalty <- ifelse(slope_difference >= 1, 1e6 * (slope_difference - 1)^2, 0)
    
    return(ssr + penalty)
  }
}




# Step 3: Optimize the models using the custom loss function
#initial_params <- list(slope, cluster)  # Initial guesses for intercepts and slopes

initial_params <- slope
custom_loss <- create_custom_loss(met_tab, clusters)

initial_params <- c(slope, cluster)
custom_loss <- create_custom_loss_2(met_tab)



#opt_result <- optim(par = initial_params, fn = custom_loss, data = met_tab)
opt_result <- optim(par = initial_params, fn = custom_loss)

# Extract the optimized parameters
slope1 <- opt_result$par[1]
slope2 <- opt_result$par[2]
clusters_new <- opt_result$par[3:length(initial_params)]

# Step 4: Check the results
print(paste("Intercept 1: ", intercept1))
print(paste("Slope 1: ", slope1))
print(paste("Intercept 2: ", intercept2))
print(paste("Slope 2: ", slope2))
print(paste("Difference in slopes: ", abs(slope1 - slope2)))

# Plot the data and the fitted lines
library(ggplot2)
ggplot(met_tab, aes(x = meth, y = unmeth)) +
  geom_point() +
  geom_abline(intercept = 0, slope = slope1, color = "red", linetype = "dashed") +
  geom_abline(intercept = 0, slope = slope2, color = "blue", linetype = "dashed") +
  labs(title = "Constrained Linear Regression Fits for Two Clusters",
       x = "X",
       y = "Y")
